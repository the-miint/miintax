from rich import print
import polars as pl
from ._external import GTDB, SILVA, LTP
from ._placement import Placements
from ._tree import cache_nearest_tip
from ._ncbi import NcbiTaxonomy
from ._constants import (
    Lineage,
    GENUS,
    SPECIES,
    IS_POLY,
    RANK,
    TAXON,
    Accession,
    LINEAGE_ORDERED,
    POLY_ORDERED,
    POLY_INDEX_MAP,
    DOMAIN,
    MESSAGES,
)
from ._expr import add_message, get_polyphyletic_labels, scrub_below_rank
from ._logger import logger


def binomial(lin):
    # fmt: off
    return pl.concat_str([pl.col(lin.struct)
                            .struct
                            .field(GENUS),
                          pl.lit(' '),
                          pl.col(lin.struct)
                            .struct
                            .field(SPECIES)
                            .str
                            .split(by=' ')
                            .list
                            .first()])
    # fmt: on


def monomial(lin, rank):
    return pl.col(lin.struct).struct.field(rank)


def taxon_value(lin, rank):
    if rank == SPECIES:
        return binomial(lin)
    else:
        return monomial(lin, rank)


def ltp_into_gtdb_exact(ltp, gtdb):
    if Lineage.greengenes2.struct in ltp.df.collect_schema():
        raise ValueError("Assumes a greengenes2 schema has not been set")

    gtdb_df = gtdb.df.lazy()
    ltp_df = ltp.df.lazy()

    tmp_name = "tmp"

    # get the set of labels at the species level which are polyphyletic
    poly = get_polyphyletic_labels(gtdb.df, Lineage.gtdb).lazy()

    # support variable for defining an empty lineage struct
    lineage_struct = {rank: pl.lit(None).cast(pl.String) for rank in LINEAGE_ORDERED}
    lineage_struct.update({rank: pl.lit(None).cast(pl.String) for rank in POLY_ORDERED})

    # fmt: off
    # constructing null entry for a struct currently is awkward, or I can't find
    # the proper way to do it
    update_df = (ltp_df.select([Accession.greengenes2,
                                Lineage.ltp.struct,
                                pl.struct(**lineage_struct)
                                  .alias(Lineage.greengenes2.struct)])
    )

    for rank in LINEAGE_ORDERED[::-1]:
        gtdb_taxon = taxon_value(Lineage.gtdb, rank)
        ltp_taxon = taxon_value(Lineage.ltp, rank)

        # constrain our poly assessment to the given rank
        rank_poly = poly.filter(pl.col(RANK) == rank, pl.col(IS_POLY))

        # pull the set of gtdb records, which DO NOT match on join, and therefore
        # are not poly. And we don't care about accession as matching struct
        # would be by definition singular in the taxonomy
        monophyletic_exact = (gtdb_df.with_columns(gtdb_taxon.alias(tmp_name))
                                     .select([tmp_name, Lineage.gtdb.struct])
                                     .join(rank_poly,
                                           left_on=tmp_name,
                                           right_on=TAXON,
                                           how='anti')
                                     .unique(pl.col(tmp_name)))

        # pull the set of taxa from ltp. if the update record does not
        # have a domain specified, then we infer the record has not been mapped
        ltp_base = (update_df.filter(pl.col(Lineage.greengenes2.struct)
                                       .struct
                                       .field(DOMAIN)
                                       .is_null())
                             .with_columns(ltp_taxon.alias(tmp_name))
                             .drop([Lineage.greengenes2.struct,
                                    Lineage.ltp.struct,
                                    MESSAGES], strict=False))

        # join to identify exact matches
        ltp_exact = (
            ltp_base.join(monophyletic_exact, on=tmp_name, how="inner")
            .drop(tmp_name)
            .rename({Lineage.gtdb.struct: Lineage.greengenes2.struct})
        )

        # obtain the set of accessions which were not exactly matched
        not_set = (ltp_base.join(ltp_exact,
                                 on=Accession.greengenes2,
                                 how='anti')
                           .select([Accession.greengenes2, tmp_name]))

        # gather other names (e.g., synonyms) associated with the same tax ID
        # first, we get the set of IDs which were unset
        # next, we get all other "name_txt" entries associated with their tax IDs
        # then, we match any of those against the monophyletic set
        n_df = NcbiTaxonomy.df.filter(pl.col(RANK) == rank)
        not_set_taxids = (n_df.join(not_set,
                                    left_on='name_txt',
                                    right_on=tmp_name,
                                    how='inner')
                              .select([Accession.greengenes2, 'taxid']))
        not_set_other_names = (n_df.join(not_set_taxids,
                                         on='taxid')
                                   .select([Accession.greengenes2,
                                            pl.col('name_txt')
                                              .alias(tmp_name)]))
        ltp_other = (
            not_set_other_names.join(monophyletic_exact,
                                     on=tmp_name,
                                     how='inner')
                               .drop(tmp_name)
                               .rename({Lineage.gtdb.struct: Lineage.greengenes2.struct})
                               .group_by(Accession.greengenes2)
                               .agg(Lineage.greengenes2.struct)
                               .with_columns(pl.col(Lineage.greengenes2.struct)
                                               .list
                                               .first()))

        # get the set of accessions updated, and report them in the dataframe
        # but do so with respect to exact or alternative name match
        ltp_exact_accessions = (ltp_exact.select(pl.col(Accession.greengenes2))
                                         .collect())
        ltp_other_accessions = (ltp_other.select(pl.col(Accession.greengenes2))
                                         .collect())

        condition_exact = pl.col(Accession.greengenes2).is_in(ltp_exact_accessions)
        condition_other = pl.col(Accession.greengenes2).is_in(ltp_other_accessions)

        update_df = add_message(
            update_df,
            condition_exact,
            f"Exact {rank} match to GTDB",
        )
        update_df = add_message(
            update_df,
            condition_other,
            f"Exact {rank} match to GTDB using the same NCBI tax ID",
        )

        # merge the combination
        ltp_exact = pl.concat([ltp_exact, ltp_other])

        # unset values _below_ the join as those cannot be asserted and
        # may contain e.g. polyphyletic entries
        ltp_exact = scrub_below_rank(ltp_exact, rank, Lineage.greengenes2)


        # keep structural information from ltp_exact
        # otherwise keep what's in update_df
        struct_right = Lineage.greengenes2.struct + '_right'
        struct_left = Lineage.greengenes2.struct
        update_df = (update_df.join(ltp_exact,
                                    on=Accession.greengenes2,
                                    how="left",
                                    validate="1:1")
                              .with_columns(pl.when(pl.col(struct_right)
                                                      .is_not_null())
                                              .then(pl.col(struct_right))
                                              .otherwise(pl.col(struct_left))
                                              .alias(struct_left))
                              .drop(struct_right)
                              .collect()
        ).lazy()  # force materialization out of caution

        # log a general message
        n_updates = ltp_exact.select(pl.len()).collect().item()
        logger.info(f"{rank}: mapped {n_updates} LTP accessions exactly to GTDB")

    # merge the updated structs back into the input object
    # merge message lists in doing so
    msgs_left = MESSAGES
    msgs_right = MESSAGES + '_right'
    ltp.df = (ltp_df.join(update_df,
                          on=Accession.greengenes2,
                          validate="1:1")
                    .with_columns(pl.concat_list([pl.col(msgs_left),
                                                  pl.col(msgs_right)])
                                    .alias(msgs_left))
                    .drop(msgs_right)
                    .collect()
    )
    # fmt: on


def find_nearest(tree, from_, to_, from_ids, to_ids):
    tree = tree.copy()
    in_tree = {n.name for n in tree.tips()}
    cache_nearest_tip(tree, to_ids)

    # find nearest "to" record
    linked = []
    for from_acc in set(from_ids) & in_tree:
        tip = tree.find(from_acc)

        to_acc = None
        to_dist = tip.length
        for anc in tip.ancestors():
            if anc.id_and_distance[0] is not None:
                to_acc = anc.id_and_distance[0]
                to_dist = anc.id_and_distance[1] + to_dist
                break
            else:
                to_dist += anc.length

        if to_acc is None:
            logger.warn(f"find_nearest :: No match found: {from_acc}")
            continue

        linked.append((to_dist, from_acc, to_acc))

    # set a frame which joins them
    links = pl.DataFrame(
        linked,
        orient="row",
        schema=[
            ("dist", float),
            (from_, str),
            (to_, str),
        ],
    )
    return links.lazy()


def ltp_into_gtdb_polyphyletic(ltp, gtdb, placements):
    if Lineage.greengenes2.struct not in ltp.df.collect_schema():
        raise ValueError("expect a partially set greengenes2 taxonomy")

    gtdb_df = gtdb.df.lazy()
    ltp_df = ltp.df.lazy()

    gtdb_accs = set(
        gtdb_df.select(Accession.greengenes2).collect()[Accession.greengenes2].to_list()
    )
    gtdb_ids_in_tree = {n.name for n in placements.tree.tips()} & gtdb_accs

    poly = get_polyphyletic_labels(gtdb.df, Lineage.gtdb).lazy()

    tmp_name = "tmp"
    resolved = set()

    # fmt: off
    updates = []
    for rank in LINEAGE_ORDERED[::-1]:
        gtdb_taxon = taxon_value(Lineage.gtdb, rank)
        ltp_taxon = taxon_value(Lineage.ltp, rank)

        # do not consider records which already have an exact match
        has_exact_match = (ltp_df.filter(pl.col(Lineage.greengenes2.struct)
                                           .struct.field(rank)
                                           .is_not_null())
                                 .select(Accession.greengenes2)
                                 .collect())[Accession.greengenes2].to_list()
        resolved.update(set(has_exact_match))

        # get the set of labels at the rank which are polyphyletic
        rank_poly = poly.filter(pl.col(RANK) == rank, pl.col(IS_POLY))

        # pull the set of taxon from ltp
        # NOTE: we _cannot_ select the greengenes2 accession here as we use it
        # below for gtdb interaction with the tree
        # NOTE: we pull the set of accessions which have _not_ been resolved
        ltp_base = (ltp_df.with_columns(ltp_taxon.alias(tmp_name))
                          .filter(~pl.col(Accession.ltp).is_in(resolved))
                          .select([Accession.ltp,
                                   tmp_name,
                                   Lineage.ltp.struct,
                                   Lineage.greengenes2.struct]))

        # pull gtdb names and accessions
        # note we need to use the "greengenes2" accession for gtdb as those
        # are what exist in the tree
        gtdb_base = (gtdb_df.with_columns(gtdb_taxon.alias(tmp_name))
                            .filter(pl.col(Accession.greengenes2).is_in(gtdb_ids_in_tree))
                            .select([tmp_name,
                                     Lineage.gtdb.struct,
                                     pl.col(Accession.greengenes2),
                                     pl.col(Accession.gtdb)]))

        # limit the gtdb taxa to polyphyletic names
        gtdb_base = gtdb_base.join(rank_poly,
                                   left_on=tmp_name,
                                   right_on=TAXON,
                                   how='inner')

        # get the ltp taxa which are polyphyletic
        poly_accessions = ltp_base.join(gtdb_base, on=tmp_name, how='inner')

        # gather the set of IDs for ltp and gtdb
        gtdb_ids = set(poly_accessions.select(Accession.greengenes2)
                                      .unique()
                                      .collect()[Accession.greengenes2]
                                      .to_list()) & gtdb_ids_in_tree
        ltp_ids = set(poly_accessions.select(Accession.ltp)
                                     .unique()
                                     .collect()[Accession.ltp]
                                     .to_list())

        from_ids = (poly_accessions.select(Accession.ltp)
                                   .filter(pl.col(Accession.ltp).is_in(ltp_ids))
                                   .unique()
                                   .collect())[Accession.ltp].to_list()

        logger.info(f"Resolve polyphyletic, {rank} :: caching {len(gtdb_ids)} tips")
        logger.info(f"Resolve polyphyletic, {rank} :: considering {len(from_ids)} accessions")

        linked_df = find_nearest(placements.tree,
                                 Accession.ltp,
                                 Accession.greengenes2,  # NOTE: gtdb in tree is relative to gg2 accs
                                 from_ids,
                                 gtdb_ids)


        # NOTE: Accession.greengenes2 refers to _GTDB_ here as those represent
        # the GTDB namespace of the tree
        linked_df = (linked_df.join(ltp_base,
                                    on=Accession.ltp,
                                    how='inner')
                              .select([Accession.ltp,
                                       Accession.greengenes2,
                                       Lineage.ltp.struct]))
        linked_df = (linked_df.join(gtdb_base,
                                    on=Accession.greengenes2,
                                    how='left')  # account for possible multiple matches
                              .select([Accession.ltp,
                                       Accession.greengenes2,
                                       Lineage.ltp.struct,
                                       Lineage.gtdb.struct]))

        updated_df = (linked_df.with_columns(ltp_taxon.alias('ltp_tmp'),
                                             gtdb_taxon.alias('gtdb_tmp'))
                               .rename({Lineage.gtdb.struct: Lineage.greengenes2.struct}))
        updated_df = updated_df.filter(pl.col('ltp_tmp') == pl.col('gtdb_tmp'))

        updated_df = (updated_df.rename({Accession.greengenes2: 'matched_' + Accession.gtdb})
                                .drop('ltp_tmp', 'gtdb_tmp', Lineage.ltp.struct))


        # reflect the accessions updated
        updated_accessions = (updated_df.select(Accession.ltp)
                                        .collect()[Accession.ltp].to_list())
        resolved.update(set(updated_accessions))

        # TODO: we can construct messages containing the exact record linkage
        condition = pl.col(Accession.ltp).is_in(updated_accessions)
        updated_df = add_message(
            updated_df,
            condition,
            f"Phylogenetic polyphyletic {rank} match to GTDB",
        )

        updates.append(scrub_below_rank(updated_df,
                                        rank,
                                        Lineage.greengenes2))

        logger.info(f"{rank}: mapped {len(updated_accessions)} polyletic LTP accessions to GTDB")

    update_df = pl.concat(updates)
    # merge the updated structs back into the input object
    # merge message lists in doing so
    msgs_left = MESSAGES
    msgs_right = MESSAGES + "_right"
    lin_left = Lineage.greengenes2.struct
    lin_right = lin_left + '_right'
    ltp.df = (ltp_df.join(update_df,
                          on=Accession.ltp,
                          how='left')
                    .with_columns(pl.when(pl.col(msgs_right).is_null())
                                    .then(pl.col(msgs_left))
                                    .otherwise(pl.concat_list([pl.col(msgs_left),
                                                               pl.col(msgs_right)]))
                                    .alias(msgs_left),
                                  pl.when(pl.col(lin_right).is_null())
                                    .then(pl.col(lin_left))
                                    .otherwise(pl.col(lin_right))
                                    .alias(lin_left))
                    .drop(msgs_right, lin_right)
                    .collect()
    )
    # fmt: on


def driver(
    ltp_version="08_2023",
    gtdb_version="220",
    silva_version="138.2",
    placement_path="placement.rt.jplace",
):
    ltp = LTP(ltp_version)
    gtdb = GTDB(gtdb_version)
    silva = SILVA(silva_version)
    placements = Placements(placement_path)

    gtdb.add_16S_from_tree(placements)
    ltp_into_gtdb_exact(ltp, gtdb)
    ltp_into_gtdb_polyphyletic(ltp, gtdb, placements)

    return ltp, gtdb, silva, placements
