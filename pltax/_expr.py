import polars as pl

from ._ncbi import Genbank, NcbiTaxonomy
from ._constants import (
    LINEAGE_INDEX_MAP,
    LINEAGE_ORDERED,
    SPECIES,
    GENUS,
    POLYLABEL,
    STRUCT,
    TAG_INDEX_MAP,
    NORANK,
    RANKED,
    POLY_INDEX_MAP,
    Accession,
    TAXID,
    TAXID_DTYPE,
    NCBI_NAME,
    NCBI_TAXID_NOMATCH,
    NCBI_TAXID_AMBIGUOUS,
    MESSAGES,
    MSG_ERR_TAXID,
    RANK,
    TAXON,
    IS_POLY,
)

_POLY_CHAR_SET = "A-Z0-9_"
_NAME_CHAR_SET = "a-zA-Z0-9-"
_SPECIES_CHAR_SET = _NAME_CHAR_SET + " ."  # allow .subsp and binomial

_GENERAL_NAME_GROUP = f"([{_NAME_CHAR_SET}]+)(_[{_POLY_CHAR_SET}]+)?"
_SPECIES_NAME_GROUP = (
    f"{_GENERAL_NAME_GROUP} ([{_SPECIES_CHAR_SET}]+)(_[{_POLY_CHAR_SET}]+)?"
)

RE_GENERAL = f"^{_GENERAL_NAME_GROUP}$"
RE_SPECIES = f"^{_SPECIES_NAME_GROUP}$"


RE_TAG_TRIM = {rank: f"^{tag}(.*)$" for rank, tag in TAG_INDEX_MAP.items()}

RE_WOL_FROM_GTDB = "_([0-9]{9})\."


def _make_col(*args):
    return "_".join(args)


def scrub_below_rank(df, rank, lin_base):
    # set to null any rank and poly label which exists at a higher specificity
    for drop_rank in LINEAGE_ORDERED[::-1]:
        if drop_rank == rank:
            break

        key_col = pl.col(lin_base.struct)
        drop_poly = POLY_INDEX_MAP[drop_rank]

        df = df.with_columns(
            key_col.struct.with_fields(
                pl.lit(None).alias(drop_rank), pl.lit(None).alias(drop_poly)
            )
        )
    return df


def struct_to_lineage(col):
    """Convert a struct representation of a lineage to a serialized string"""

    def field(key):
        return pl.col(col).struct.field(key)

    sep = "; "
    poly_sep = pl.lit("_")
    binom_sep = " "

    parts = []
    for rank_name in LINEAGE_ORDERED:
        tag = pl.lit(TAG_INDEX_MAP[rank_name])
        if rank_name == SPECIES:
            species_poly = field(POLY_INDEX_MAP[SPECIES])
            genus_poly = field(POLY_INDEX_MAP[GENUS])

            # drop out subsp. etc
            species_rank = field(SPECIES).str.split(by=" ").list.first()
            genus_rank = field(GENUS)

            # first, we construct an expression for the genus portion of a
            # species binomial
            # fmt: off
            genus_expr = (pl.when(genus_poly.is_null())
                            .then(pl.concat_str([tag,
                                                 genus_rank],
                                                 ignore_nulls=True))
                            .otherwise(pl.concat_str([tag,
                                                      genus_rank,
                                                      poly_sep,
                                                      genus_poly],
                                                     ignore_nulls=True)))

            # next, we construct an expression for the species portion of
            # a binomial
            # NOTE: we _do not_ ignore_nulls. If species_expr evaluates
            # as null, then binom_expr will evaluate null
            species_expr = (pl.when(species_poly.is_null())
                              .then(species_rank)
                              .otherwise(pl.concat_str([species_rank,
                                                        poly_sep,
                                                        species_poly])))

            # then we stitch them together
            binom_expr = pl.concat_str([genus_expr, species_expr],
                                       separator=binom_sep)

            # we only use the binomial though if it is not null
            expr = (pl.when(binom_expr.is_null())
                      .then(tag)
                      .otherwise(binom_expr))
        else:
            poly = field(POLY_INDEX_MAP[rank_name])
            rank = field(rank_name)

            # smash the pieces together: {tag}{rank}{poly_sep}{poly}
            # fmt: off
            expr = (pl.when(poly.is_null())
                      .then(pl.concat_str([tag,
                                           rank],
                                          ignore_nulls=True))
                      .otherwise(pl.concat_str([tag,
                                                rank,
                                                poly_sep,
                                                poly],
                                               ignore_nulls=True)))

            # fmt: on
        parts.append(expr)

    return pl.concat_str(parts, separator=sep, ignore_nulls=True).alias(
        col + "_serialized"
    )


def split_extract_lineage(col, rank):
    """Split and extract a label from a lineage string.

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    # TODO: a lookup to get the correct alias name, rather than construct
    # would be better

    idx = LINEAGE_INDEX_MAP[rank]
    new_col = _make_col(col, rank)

    # fmt: off
    expr = (pl.col(col)
              .str
              .split(by=';')
              .list
              .get(idx, null_on_oob=True)
              .str
              .strip_chars()
              .alias(new_col))
    # fmt: on
    return expr


def extract_label(col, rank):
    """Extract a label independent of a polyphyletic tag.

    Note
    ----
    If a label has a tag prefix (e.g., g__), that prefix
    _is not_ validated by this expression.

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """

    # NOTE: group index is 1-based
    if rank == SPECIES:
        group_index = 3
        regex = RE_SPECIES
    else:
        group_index = 1
        regex = RE_GENERAL

    re_and_group = (regex, group_index)

    # fmt: off
    removed = remove_tag(col, rank)

    return (removed
              .str
              .extract(*re_and_group)
              .alias(rank))
    # fmt: on


def extract_poly(col, rank):
    """Extract a polyphyletic tag.

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    new_col = _make_col(rank, POLYLABEL)

    # NOTE: group index is 1-based
    if rank == SPECIES:
        group_index = 4
        regex = RE_SPECIES
    else:
        group_index = 2
        regex = RE_GENERAL

    re_and_group = (regex, group_index)

    # fmt: off
    removed = remove_tag(col, rank)
    return (removed
              .str
              .extract(*re_and_group)
              .str
              .slice(1)
              .alias(new_col))
    # fmt: on


def lineage_to_struct(col):
    """Construct a lineage struct

    The schema of a lineage struct is as follows. Note: (1) using the string
    literals (2) the species is in its monomial form.

        {DOMAIN: str or null,
         PHYLUM: str or null,
         CLASS: str or null,
         ORDER: str or null,
         FAMILY: str or null,
         GENUS: str or null,
         SPECIES: str or null,
         DOMAIN_POLYLABEL: str or null,
         PHYLUM_POLYLABEL: str or null,
         CLASS_POLYLABEL: str or null,
         ORDER_POLYLABEL: str or null,
         FAMILY_POLYLABEL: str or null,
         GENUS_POLYLABEL: str or null,
         SPECIES_POLYLABEL:  or null}

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    new_col = _make_col(col, STRUCT)
    rank_cols = [extract_label(col, rank) for rank in LINEAGE_ORDERED]
    poly_cols = [extract_poly(col, rank) for rank in LINEAGE_ORDERED]
    return pl.struct(rank_cols + poly_cols).alias(new_col)


def remove_tag(col, rank):
    """Remove a tag (e.g., g__) from a label

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    query_col = _make_col(col, rank)
    new_col = _make_col(col, rank, NORANK)

    tag = TAG_INDEX_MAP[rank]
    re_tag = RE_TAG_TRIM[rank]

    # fmt: off
    expr = (pl.when(~pl.col(query_col)
                       .str
                       .starts_with(tag))
              .then(pl.col(query_col))
              .when(pl.col(query_col)
                      .fill_null("")
                      .str
                      .len_chars() > len(tag))
              .then(pl.col(query_col)
                      .str
                      .extract(re_tag, 1))
              .when(pl.col(query_col)
                      .str
                      .starts_with(tag),
                    pl.col(query_col)
                      .fill_null("")
                      .str
                      .len_chars() == len(tag))
              .then(None)
              .otherwise(pl.col(query_col))
              .alias(new_col))
    # fmt: on
    return expr


def add_tag(col, rank):
    """Add a tag (e.g., g__) to a label.

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    ### TODO: should assume struct interaction?
    ### Should construct binomial if genus?
    query_col = _make_col(col, rank)
    new_col = _make_col(col, rank, RANKED)

    # fmt: off
    return (pl.concat_str([pl.lit(TAG_INDEX_MAP[rank]),
                           pl.col(query_col)])
              .alias(new_col))
    # fmt: on


def add_poly(col, rank):
    """Add a polyphyletic tag to a label (e.g., foo -> foo_A).

    Note
    ----
    Assumes operating on a lineage struct.

    Parameters
    ----------
    col : str
        The column to operate on
    rank : str
        The rank (e.g., genus) to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    # NOTE: assumes struct
    new_col = _make_col(rank, POLYLABEL)

    polyfield = POLY_INDEX_MAP[rank]

    # fmt: off
    return (pl.when(pl.col(col)
                      .struct
                      .field(polyfield)
                      .is_null())
              .then(pl.col(col)
                      .struct
                      .field(rank))
              .otherwise(pl.concat_str([pl.col(col)
                                          .struct
                                          .field(rank),
                                        pl.col(col)
                                          .struct
                                          .field(POLY_INDEX_MAP[rank])],
                                       separator='_'))
              .alias(new_col))

    # fmt: on


def niceify_gtdb(col):
    # fmt: off
    starts_with_rs = pl.col(col).str.starts_with("RS_GCF")
    starts_with_gb = pl.col(col).str.starts_with("GB_GCA")
    replacer = pl.col(col).str.replace_all('_', '-')
    return (pl.when(starts_with_rs | starts_with_gb)
              .then(replacer)
              .otherwise(pl.col(col)))
    # fmt: on


def accession_gtdb(col):
    """Form a WoL-like accession from a GTDB accession.

    Parameters
    ----------
    col : str
        The column to operate on

    Returns
    -------
    pl.Expr
        The formed expression to apply to a dataframe
    """
    # fmt: off
    return (pl.col(col)
              .str
              .extract(RE_WOL_FROM_GTDB)
              .str
              .pad_start(10, 'G')
              .alias(Accession.greengenes2))
    # fmt: on


# TODO: consider placing operations which return frames into another module
def get_ncbi_taxid(df, accession, name, taxid_key=TAXID):
    """Obtain the NCBI taxonomy ID from a name.

    Note
    ----
    A `NCBI_TAXID_AMBIGUOUS` indicates the name associated with multiple IDs and is ambiguous.
    A `NCBI_TAXID_NOMATCH` indicates a name did not match and an ID could not be determined.

    Parameters
    ----------
    df : LazyFrame
        The frame to operate against
    accession : str
        The accession column to operate on
    name : str
        The column of names to obtain tax IDs for
    taxid_key : str
        The column place the tax ID into

    Returns
    -------
    pl.LazyFrame
        A two column frame composed of [`accession`, `TAXID`]
    """
    taxid_list = taxid_key + "_list"
    taxid_tmp = taxid_key + "_tmp"
    ncbi_tax_df = NcbiTaxonomy.name_to_ids.lazy()

    df = df.lazy()

    # attempt to join the taxon name to the NCBI taxonomy
    # when nomatch, or ambiguous, record error state
    # otherwise, retain the observed tax ID
    # fmt: off
    r_df = (df.select([accession,
                       pl.col(name)
                         .str
                         .to_lowercase()])
              .join(ncbi_tax_df,
                    left_on=name,
                    right_on=NCBI_NAME,
                    how="left")
              .select([accession, TAXID])
              .rename({TAXID: taxid_list})
              .with_columns(pl.when(pl.col(taxid_list)
                                      .is_null())
                              .then(NCBI_TAXID_NOMATCH)
                              .when(pl.col(taxid_list)
                                      .list
                                      .unique()
                                      .list
                                      .len() > 1)
                              .then(NCBI_TAXID_AMBIGUOUS)  # ambiguous
                              .otherwise(pl.col(taxid_list)
                                           .list
                                           .get(0))
                              .alias(taxid_tmp))
              .join(df, on=accession)
              .drop(taxid_list))

    # if an existing tax ID column exists, only overwrite on null
    if taxid_key in df.collect_schema():
        r_df = (r_df.with_columns(pl.when(pl.col(taxid_key).is_null())
                                    .then(pl.col(taxid_tmp))
                                    .otherwise(pl.col(taxid_key))
                                 .alias(taxid_key))
                    .drop(taxid_tmp))
    else:
        r_df = r_df.rename({taxid_tmp: taxid_key})

    # fmt: on
    return r_df


def add_message(df, condition, msg):
    """Add a message into a frame

    Parameters
    ----------
    df : DataFrame or LazyFrame
        The frame to add a message into
    condition: pl.expr
        The condition to provide to pl.when, which if evaluates true, adds
        the message
    msg: str
        The message to add into the frame

    Returns
    -------
    LazyFrame
    """
    df = df.lazy()

    if MESSAGES not in df.collect_schema():
        df = df.with_columns(pl.lit([]).alias(MESSAGES))

    msg_col = pl.col(MESSAGES)

    # fmt: off
    return (df.lazy().with_columns(pl.when(condition)
                                     .then(pl.concat_list(msg_col,
                                                          [msg, ]))
                                     .otherwise(msg_col)
                                     .alias(MESSAGES)))
    # fmt: on


def get_genbank_organism_and_taxid(df, accession_key, species_key, taxid_key=TAXID):
    """Query Genbank using accessions to obtain the organism and tax ID

    Parameters
    ----------
    df : DataFrame or LazyFrame
        The frame to obtain detail for
    accession_key : str
        The column to use for gathering accessions
    species_key : str
        The target species key to use
    taxid_key : str
        The target tax ID key to use

    Returns
    -------
    LazyFrame
        A frame of the `accession_key`, `species_key`, and `taxid_key`
    """
    species_key_tmp = species_key + "_tmp"
    taxid_key_tmp = taxid_key + "_tmp"

    # fmt: off
    bad_taxid = (pl.col(taxid_key).is_in([NCBI_TAXID_AMBIGUOUS,
                                         NCBI_TAXID_NOMATCH]) |
                 pl.col(taxid_key).is_null())

    df = df.lazy()
    schema = df.collect_schema()

    if taxid_key in schema:
        # determine the set of accessions which do not have a valid tax ID
        # fmt: off
        missing = (
            df.filter(bad_taxid)
              .select(accession_key)
              .collect()[accession_key]
              .to_list()
        )
        # fmt: on

        if len(missing) == 0:
            return df

        # add a message of a bad key
        df = add_message(
            df,
            bad_taxid,
            MSG_ERR_TAXID,
        )
    else:
        missing = df.select(accession_key).collect()[accession_key].to_list()

    # query Genbank by accession to obtain the species and tax ID
    payload = [(acc, *Genbank.organism(acc)) for acc in missing]
    org_taxid = pl.DataFrame(payload,
        orient="row",
        schema=[
            (accession_key, str),
            (species_key_tmp, str),
            (taxid_key_tmp, TAXID_DTYPE),
        ],
    ).lazy()

    df = df.join(org_taxid, on=accession_key, how="left")

    # fmt: off
    if taxid_key in schema:
        df = (df.with_columns(pl.when(pl.col(accession_key)
                                        .is_in(missing))
                                .then(pl.col(taxid_key_tmp))
                                .otherwise(pl.col(taxid_key))
                                .alias(taxid_key))
                .drop(taxid_key_tmp))
    else:
        df = df.rename({taxid_key_tmp: taxid_key})

    if species_key in schema:
        df = (df.with_columns(pl.when(pl.col(accession_key)
                                        .is_in(missing))
                                .then(pl.col(species_key_tmp))
                                .otherwise(pl.col(species_key))
                                .alias(species_key))
                .drop(species_key_tmp))
    else:
        df = df.rename({species_key_tmp: species_key})
    # fmt: on
    return df


def get_polyphyletic_labels(df, lineage_base):
    """Report per taxon whether the label is polyphyletic"""
    df = df.lazy()

    struct_col = pl.col(getattr(lineage_base, STRUCT))
    poly_per_rank = []

    for rank in LINEAGE_ORDERED:
        key_poly = POLY_INDEX_MAP[rank]
        col_key_poly = pl.col(key_poly)

        if rank == SPECIES:
            # form the binomial
            struct_key = pl.concat_str(
                [
                    struct_col.struct.field(GENUS),
                    pl.lit(" "),
                    struct_col.struct.field(SPECIES),
                ]
            )
        else:
            struct_key = struct_col.struct.field(rank)

        struct_key_poly = struct_col.struct.field(key_poly)

        # extract the rank and information on poly
        # aggregate observed poly information per taxon
        # remove any nulls
        # anything left implies a poly label
        # fmt: off
        cur_df = (df.select(struct_col)
                    .with_columns(pl.lit(rank).alias(RANK),
                                  struct_key.alias(TAXON),
                                  struct_key_poly)
                    .group_by([RANK, TAXON])
                    .agg(key_poly)
                    .with_columns(col_key_poly.list.drop_nulls())
                    .with_columns(pl.when(col_key_poly.list.len() > 0)
                                    .then(True)
                                    .otherwise(False)
                                    .alias(IS_POLY))
                    .drop(key_poly))
        # fmt: on
        poly_per_rank.append(cur_df)
    return pl.concat(poly_per_rank, rechunk=True)
