import polars as pl

from ._constant_manager import Constant


# resources
GREENGENES2 = "greengenes2"
GTDB = "gtdb"
SILVA = "silva"
LTP = "ltp"
NCBI = "ncbi"

# general strings
COMMON = "common"
FRAGMENT = "fragment"
SUBSET = "subset"
FAILED = "failed"
BACTERIA = "bacteria"
ARCHAEA = "archaea"
LINEAGE = "lineage"
NORANK = "norank"
RANKED = "ranked"
TAXID = "taxid"
TAXID_DTYPE = pl.Int64
TAXONOMY = "taxonomy"
POLYLABEL = "polylabel"
STRUCT = "struct"
NCBI_SCIENTIFIC_NAME = "ncbi_scientific_name"
NCBI_NAME = "name"
NCBI_TAXID_NOMATCH = -2
NCBI_TAXID_AMBIGUOUS = -1
NCBI_GENBANK_NO_ORGANISM = "No obtained organism field"
TAXON = "taxon"
TAXON_DTYPE = str
RANK = "rank"
RANK_DTYPE = str
IS_POLY = "is_poly"
IS_POLY_DTYPE = bool

# levels
DOMAIN = "domain"
PHYLUM = "phylum"
CLASS = "class"
ORDER = "order"
FAMILY = "family"
GENUS = "genus"
SPECIES = "species"

LINEAGE_ORDERED = (DOMAIN, PHYLUM, CLASS, ORDER, FAMILY, GENUS, SPECIES)
TAG_ORDERED = tuple([f"{v[0]}__" for v in LINEAGE_ORDERED])
TAXID_ORDERED = tuple([f"{v}_taxid" for v in LINEAGE_ORDERED])
POLY_ORDERED = tuple([f"{v}_{POLYLABEL}" for v in LINEAGE_ORDERED])

TAG_INDEX_MAP = {k: TAG_ORDERED[idx] for idx, k in enumerate(LINEAGE_ORDERED)}
LINEAGE_INDEX_MAP = {k: idx for idx, k in enumerate(LINEAGE_ORDERED)}
POLY_INDEX_MAP = {k: POLY_ORDERED[idx] for idx, k in enumerate(LINEAGE_ORDERED)}

# errors and messages
MESSAGES = "processing_messages"
MESSAGES_DTYPE = pl.List
MSG_ERR_TAXID = "Unable to determine NCBI tax ID"


class _Accession(Constant):
    pass


class _Datasource(Constant):
    pass


class _Datasource_gtdb(Constant):
    pass


class _Lineage(Constant):
    pass


class _Lineage_ltp(Constant):
    pass


class _Lineage_gtdb(Constant):
    pass


class _Lineage_ncbi(Constant):
    pass


class _Lineage_silva(Constant):
    pass


class _Lineage_greengenes2(Constant):
    pass


_ds_gtdb = _Datasource_gtdb((FAILED, BACTERIA, ARCHAEA))
_ncbi_ids = ({k: int for k in TAXID_ORDERED},)
_lin_other = (STRUCT,)
_lin_gtdb = _Lineage_gtdb(LINEAGE_ORDERED + _ncbi_ids + _lin_other)
_lin_ltp = _Lineage_ltp(LINEAGE_ORDERED + _ncbi_ids + _lin_other)
_lin_silva = _Lineage_silva(LINEAGE_ORDERED + _ncbi_ids + _lin_other)
_lin_ncbi = _Lineage_ncbi(LINEAGE_ORDERED + _ncbi_ids + _lin_other)
_lin_gg2 = _Lineage_greengenes2(LINEAGE_ORDERED + _ncbi_ids + _lin_other)

Accession = _Accession((COMMON, GREENGENES2, GTDB, LTP, SILVA))
Datasource = _Datasource((SUBSET, LTP, SILVA, GTDB, _ds_gtdb))
Lineage = _Lineage((_lin_gtdb, _lin_ltp, _lin_silva, _lin_ncbi, _lin_gg2))
