from abc import ABC, abstractmethod
import pathlib
import os

import polars as pl
from ._logger import Logable
from ._cache import Cache
import pltax._logger as pathcheck
from ._expr import (
    split_extract_lineage,
    remove_tag,
    accession_gtdb,
    lineage_to_struct,
    get_ncbi_taxid,
    get_genbank_organism_and_taxid,
    struct_to_lineage,
    niceify_gtdb,
)
from ._constants import (
    Accession,
    Datasource,
    Lineage,
    TAXID,
    TAXID_DTYPE,
    LINEAGE_ORDERED,
    SPECIES,
    NCBI,
    MESSAGES,
    POLY_ORDERED,
)


# ### 1. unfuck, and do minor replication of case normalization to allow
# gtdb to integrate
# ###2. test the lineage expansion code
# ### 3. lineage -> struct with polyphyletic
# ### 4. constrain and map column names to something usable
# ### 5. parse and cache ncbi taxonomy
# 6. implement def decorate(df, tree, use_polyphyletic_labels) -> skTreeNode
# such that we don't care about column names
# 7. implement def taxonomy_tree(df, use_polyphyletic_labels) -> skTreeNode
# such that we dont care about column names
# 8. implement sanity checks for taxonomy tree
class _Fetch(Logable, ABC):
    _data = pathlib.Path(os.path.dirname(pathcheck.__file__)) / "data"
    _columns = None
    resource = None

    def __init__(self, version, bypass=None, defer=False):
        self.version = version

        self.log_info(f"Loading ({version})...")

        # fmt: off
        self.df = (self._load()
                       ._define_messages()
                       ._constrain_columns()
                       ._normalize_columns()
                       ._error_correction_manual()
                       ._error_correction_automated()
                       ._partition_lineages()
                       ._ncbi_tax_ids()
                       ._collect())
        # fmt: on

        self._error_check()

    def _error_check(self):
        n_self = len(self.df)
        n_uniq = len(self.df[Accession.greengenes2].unique())
        if n_self != n_uniq:
            self.log_critical("Duplicate accessions, n_self={n_self}, n_uniq={n_uniq}")

    @abstractmethod
    def _load(self):
        pass

    def _define_messages(self):
        self.df = self.df.with_columns(pl.lit([]).alias(MESSAGES))
        return self

    def _constrain_columns(self):
        if self._columns is not None:
            names = self.df.collect_schema().names()
            acc_columns = {c for c in names if Accession.name in c}
            columns = set(self._columns) | acc_columns
            self.df = self.df.select(columns)
        return self

    def _normalize_case_characters(self, df):
        # NOTE: this is not performed as a pipe as it needs to be applied
        # out of order for GTDB to appropriate join failed / arcbac
        schema = df.collect_schema()
        return df.rename({c: c.lower().replace(" ", "_") for c in schema.names()})

    @abstractmethod
    def _normalize_columns(self):
        pass

    @abstractmethod
    def _error_correction_manual(self):
        pass

    @abstractmethod
    def _error_correction_automated(self):
        pass

    def _partition_lineages(self):
        schema = self.df.collect_schema()
        possible_lineages = [
            Lineage.gtdb.name,
            Lineage.ltp.name,
            Lineage.silva.name,
            Lineage.ncbi.name,
            Lineage.greengenes2.name,
        ]
        lineage_columns = [col for col in schema.names() if col in possible_lineages]

        if len(lineage_columns) == 0:
            self.log_warning(f"No columns prefixed with {str(Lineage.name)} found")

        # TODO: make this a single method
        for col in lineage_columns:
            self.df = self.df.with_columns(
                *[split_extract_lineage(col, rank) for rank in LINEAGE_ORDERED]
            )
            self.df = self.df.with_columns(lineage_to_struct(col))

        return self

    def _ncbi_tax_ids(self):
        # raise ValueError("get IDs at all levels")

        # self.df = self.df.join(NcbiTaxonomy.id_to_sciname.lazy(), on=TAXID, how="left")
        # TODO: this step may not be necessary
        return self

    def _collect(self):
        return self.df.collect()

    def _prep_primary_taxonomy(self):
        return self.df

    def primary_taxonomy(self):
        acc_gg2 = Accession.greengenes2
        struct = Lineage.greengenes2.struct
        struct_serialized = struct + "_serialized"

        # fmt: off
        return (
            self._prep_primary_taxonomy()
                .lazy()
                .select(acc_gg2, struct)
                .with_columns(struct_to_lineage(struct))
                .select(acc_gg2, struct_serialized)
                .rename({struct_serialized: Lineage.greengenes2.name}))
        # fmt: on


class SILVA(_Fetch):
    resource = "silva"
    _columns = ("strain", "tax_xref_ncbi", "acc", "start", "stop")

    def _load(self):
        self.df = Cache.fetch(self._make_url())
        return self

    def _error_correction_manual(self):
        return self

    def _error_correction_automated(self):
        return self

    def _normalize_columns(self):
        # fmt: off
        self.df = (self._normalize_case_characters(
                        self.df.rename({'acc': Accession.silva,
                                        'tax_xref_ncbi': TAXID})
                            .with_columns(pl.col(TAXID).cast(TAXID_DTYPE),
                                          pl.concat_str([pl.col(Accession.silva),
                                                         pl.col('start'),
                                                         pl.col('stop')],
                                                        separator='.')
                                            .alias(Accession.greengenes2))))
        # fmt: on
        return self

    def _make_url(self):
        v_ = self.version.replace(".", "_")
        return (
            "https://www.arb-silva.de/fileadmin/silva_databases/release_%s/Exports/full_metadata/SILVA_%s_SSURef.full_metadata.gz"
            % (v_, self.version)
        )


class LTP(_Fetch):
    resource = "ltp"
    _columns = (Lineage.ltp.name, Lineage.ltp.species)

    def _load(self):
        kwargs = {
            "separator": "\t",
            "infer_schema_length": 0,
            "has_header": False,
            "encoding": 'windows-1252',
            "new_columns": [
                Accession.ltp,
                Lineage.ltp.species,
                Lineage.ltp.name,
                "_unused1",
                "_unused2",
                #"_unused3",
                #"_unused4",
            ],
        }
        self.df = Cache.fetch(self._make_url(), **kwargs)
        return self

    def _error_correction_manual(self):
        #### TODO: the ndjson data use a diff accession key
        # raise ValueError()
        # corrections = pl.read_ndjson(self._data / "ltp-corrections.ndjson")
        # self.df = self.df.join(corrections, how="left", on=Accession.ltp)
        # when the name differs, use new
        # retain ncbi tax id

        # fmt: off
        # TODO: "SDSD01000000" didn't match against ncbi by species name
        # so it needed to be looked up by accession. howevr, the accession
        # is a master record and efetch does not allow for obtaining
        # genbank records from it. Its one record, so shift to manual curation
        # and defer moving to a more stable solution
        mappings = [("SDSD01000000", "Onishia niordana", 2508711), ]
        org_name = Lineage.ltp.species
        tid_name = TAXID
        acc_col = pl.col(Accession.ltp)
        org_col = pl.col(org_name)
        tid_col = pl.col(tid_name)

        for acc, org, tid in mappings:
            self.df = (self.df.with_columns(pl.when(acc_col == acc)
                                              .then(pl.lit(org))
                                              .otherwise(org_col)
                                              .alias(org_name),
                                            pl.when(acc_col == acc)
                                              .then(pl.lit(tid))
                                              .otherwise(tid_col)
                                              .alias(tid_name)))

        lineage_errors = [
            # AJ288899
            ("Bdellovibrionota;Bdellovibrionota", "Bdellovibrionota"),
            # HQ223108
            ("Actinomycetota;;Thermoleophilia", "Actinomycetota;Thermoleophilia")]

        lin_col = pl.col(Lineage.ltp.name)
        for error, corrected in lineage_errors:
            self.df = (self.df.with_columns(pl.when(lin_col.str.contains(error))
                                              .then(lin_col.str.replace(error,
                                                                        corrected))
                                              .otherwise(lin_col)
                                              .name
                                              .keep()))

        specific_corrections = [
             # lineage lacked the genus
             ('KF303137', 'Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae;Aestuariibaculum'),
        ]
        acc_col = pl.col(Accession.ltp)
        for acc, lin in specific_corrections:
            self.df = (self.df.with_columns(pl.when(acc_col == acc)
                                              .then(pl.lit(lin))
                                              .otherwise(lin_col)
                                              .alias(Lineage.ltp.name)))
        # fmt: on
        return self

    def _error_correction_automated(self):
        # TODO: centralize, have objs specify a source specific Accession key
        # fmt: off

        acc_key = Accession.ltp
        species_key = Lineage.ltp.species
        self.df = get_genbank_organism_and_taxid(self.df, acc_key, species_key)

        # fmt: on
        return self

    def _normalize_columns(self):
        # TODO: define normalize column expectations, which include at least
        #    accession items, the presence of the most specific tax ID
        # TODO: join norank_species with ltp_taxonomy
        # fmt: off
        self.df = self._normalize_case_characters(
            self.df.with_columns(
                      # some lineages are prefixed with a space
                      pl.col(Lineage.ltp.name).str.replace(" Bacteria", "Bacteria")
                        .alias(Lineage.ltp.name))
                   .with_columns(
                      pl.lit(Datasource.ltp)
                        .alias(Datasource.name),
                      pl.col(Accession.ltp)
                        .alias(Accession.greengenes2),
                      pl.concat_str([pl.col(Lineage.ltp.name),
                                     pl.col(Lineage.ltp.species)],
                                    separator=";")))

        self.df = get_ncbi_taxid(self.df,
                                 Accession.greengenes2,
                                 Lineage.ltp.species)

        # fmt: on
        return self

    def _make_url(self):
        return (
            "https://imedea.uib-csic.es/mmg/ltp/wp-content/uploads/ltp/LTP_%s.csv"
            % self.version
        )

    def secondary_taxonomy(self):
        acc_gg2 = Accession.greengenes2
        lin_gg2 = Lineage.greengenes2.struct
        lin_ltp = Lineage.ltp.struct
        lin_gg2_sec = lin_gg2 + "_secondary_struct"
        # fmt: off
        criteria = [pl.col(r).is_null()
                    for r in LINEAGE_ORDERED]


        mapping = [pl.when(pl.col(lin_gg2 + '_' + r).is_null())
                     .then(pl.col(lin_ltp + '_' + r))
                     .otherwise(pl.col(lin_gg2 + '_' + r))
                     .alias(lin_gg2 + '_' + r)
                   for r in LINEAGE_ORDERED]

        gg2 = (self.df
                   .lazy()
                   .select(acc_gg2, lin_gg2)
                   .unnest(lin_gg2)
                   .filter(pl.Expr.or_(*criteria))
                   .rename({r: lin_gg2 + '_' + r for r in LINEAGE_ORDERED})
                   .rename({r: lin_gg2 + '_' + r for r in POLY_ORDERED}))

        ltp = (self.df
                   .lazy()
                   .select(acc_gg2, lin_ltp)
                   .unnest(lin_ltp)
                   .rename({r: lin_ltp + '_' + r for r in LINEAGE_ORDERED})
                   .rename({r: lin_ltp + '_' + r for r in POLY_ORDERED}))

        keep = [pl.col(f"{lin_gg2}_{r}").is_not_null() for r in LINEAGE_ORDERED]
        return (gg2.join(ltp, on=acc_gg2)
                   .with_columns(*mapping)
                   .select(acc_gg2, pl.col(f"^{lin_gg2}_.*$"))
                   .filter(keep)
                   .rename({lin_gg2 + '_' + r: r for r in LINEAGE_ORDERED})
                   .rename({lin_gg2 + '_' + r: r for r in POLY_ORDERED})
                   .with_columns(pl.struct(pl.col("*")
                                             .exclude(acc_gg2))
                                   .alias(lin_gg2_sec))
                   .with_columns(struct_to_lineage(lin_gg2_sec).alias(Lineage.greengenes2.name))
                   .sort(by=Lineage.greengenes2.name)
                   .select(acc_gg2, Lineage.greengenes2.name)
                   .collect())

        # fmt: on


class GTDB(_Fetch):
    resource = "gtdb"
    _columns = (
        "ncbi_taxid",
        "gtdb_taxonomy",
        "gtdb_genome_representative",
        "gtdb_representative",
        "ncbi_species",
    )

    def _load(self):
        failed_df = self._load_failed()
        arcbac_df = self._load_arcbac()
        self.df = pl.concat(
            [failed_df, arcbac_df], rechunk=True, how="diagonal_relaxed"
        )
        return self

    def _normalize_columns(self):
        # NOTE: we do not normalize case/characters here, as used in _load
        # as we have two schemas within GTDB to integrate. It might be worth
        # revisiting this in the future but the deviation in application is
        # minor

        # NOTE: niceify_gtdb must happen _after_ accession_gtdb
        # fmt: off
        niceify = niceify_gtdb(Accession.gtdb).alias(Accession.gtdb)
        self.df = (self.df
                        .rename({Accession.name: Accession.gtdb,
                                 'ncbi_taxid': TAXID,
                                 'gtdb_taxonomy': Lineage.gtdb.name})
                        .with_columns(pl.lit(Datasource.gtdb.name)
                                        .alias(Datasource.name),
                                      pl.col(TAXID)
                                        .cast(TAXID_DTYPE),
                                      accession_gtdb(Accession.gtdb))
                        .with_columns(niceify))
        # fmt: on
        return self

    def _error_correction_manual(self):
        ### TODO: ndjson data use a different accession key currently
        # raise ValueError()
        #### WE NEED TO BE CAREFUL HERE AND LTP THAT THE ACCESSIONS HAVEN"T UPDATED
        # corrections = pl.read_ndjson(self._data / "gtdb-corrections.ndjson")
        # self.df = self.df.join(corrections, how="left", on=Accession.greengenes2)
        return self

    def _error_correction_automated(self):
        return self

    def _make_url(self, path):
        base = "https://data.gtdb.ecogenomic.org/releases/release%s/%s.0/" % (
            self.version,
            self.version,
        )

        return base + path

    # def _load_genbank_genomes(self):
    #   # https://ftp.ncbi.nlm.nih.gov/genomes/genbank/assembly_summary_genbank.txt
    #   # https://ftp.ncbi.nlm.nih.gov/genomes/genbank/assembly_summary_genbank_historical.txt
    #   pass
    # def _load_refseq_genomes(self):
    #   # https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt
    #   # https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq_historical.txt
    #   pass
    ### are these actually nested? i think we can just use genbank

    def _load_failed(self):
        a = "auxillary_files/qc_failed_r%s.tsv" % self.version
        failed_df = self._normalize_case_characters(Cache.fetch(self._make_url(a)))
        return self._normalize_failed(failed_df)

    def _normalize_failed(self, df):
        # TODO:
        # get ncbi_taxid from ncbi_species
        # the GTDB taxonomy in QC failed is not consistent with the GTDB taxonomy
        # in bac120...
        # fmt: off
        return (df
                  .with_columns(pl.lit(Datasource.gtdb.failed)
                                  .alias(Datasource.subset),
                                remove_tag(NCBI, SPECIES)
                                  .alias('ncbi_species'),
                                pl.col('gtdb_taxonomy').str.replace('Actinomycetia',
                                                                    'Actinomycetes')))
        ####### gtdb uses c__Actinomycetesy
        # fmt: on

    def _normalize_arc(self, df):
        return df.with_columns(pl.lit(Datasource.gtdb.archaea).alias(Datasource.subset))

    def _normalize_bac(self, df):
        return self._normalize_case_characters(
            df.with_columns(pl.lit(Datasource.gtdb.bacteria).alias(Datasource.subset))
        )

    def _load_arcbac(self):
        arc_df = Cache.fetch(self._make_url("ar53_metadata_r%s.tsv.gz" % self.version))
        bac_df = Cache.fetch(
            self._make_url("bac120_metadata_r%s.tsv.gz" % self.version)
        )

        return self._normalize_case_characters(
            pl.concat([self._normalize_arc(arc_df), self._normalize_bac(bac_df)])
        )

        ### NOTE synonym files in GTDB may be valuable for reconciliation
        ### https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/synonyms.ar53_r220.tsv

    def _prep_primary_taxonomy(self):
        return self.df.rename({Lineage.gtdb.struct: Lineage.greengenes2.struct})

    def add_16S_from_tree(self, placements):
        # These records include a lot of fragments it seems, and phylogenetic
        # coordinates exhibit a disruiption in the decorated taxonomy.

        if True:
            self.log_info("Not including GTDB SSU fragments for base taxonomy")
            return

        # 16S from GTDB, which is not part of the main metadata, are in the tree.
        # We can expand the taxonomy for the corresponding genome records
        # and map over them
        names = pl.DataFrame(
            [n.name for n in placements.tree.tips()],
            orient="row",
            schema=[(Accession.greengenes2, str)],
        ).lazy()

        starts_with_rs = pl.col(Accession.greengenes2).str.starts_with("RS-GCF")
        starts_with_gb = pl.col(Accession.greengenes2).str.starts_with("GB-GCA")
        names = (
            names.filter(starts_with_rs | starts_with_gb)
            .with_columns(
                pl.col(Accession.greengenes2)
                .str.replace_all("-", "_")
                .alias("tree_name_under")
            )
            .with_columns(
                accession_gtdb("tree_name_under").alias(Accession.gtdb),
                pl.lit(Datasource.gtdb.name + "_16S").alias(Datasource.name),
            )
        )

        names = names.join(
            self.df.lazy()
            .select(Accession.gtdb, Accession.greengenes2, Lineage.gtdb.struct)
            .rename({Accession.greengenes2: "tmp"}),
            left_on=Accession.gtdb,
            right_on="tmp",
            how="inner",
        ).select(
            Accession.gtdb,
            Accession.greengenes2,
            Lineage.gtdb.struct,
            Datasource.name,
        )

        self.df = pl.concat([self.df.lazy(), names], how="diagonal").collect()
