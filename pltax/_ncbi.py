import polars as pl
import re
from ncbi_acc_download.errors import InvalidIdError
from ._cache import Cache
from ._constants import (
    TAXID,
    NCBI_SCIENTIFIC_NAME,
    NCBI_NAME,
    NCBI_GENBANK_NO_ORGANISM,
    NCBI_TAXID_NOMATCH,
)


class Genbank:
    @staticmethod
    def organism(genbank_accession):
        try:
            rec = Cache.fetch_accession(genbank_accession)
        except InvalidIdError as e:
            return NCBI_GENBANK_NO_ORGANISM, NCBI_TAXID_NOMATCH
        except ValueError:
            return NCBI_GENBANK_NO_ORGANISM, NCBI_TAXID_NOMATCH
        except StopIteration:
            return NCBI_GENBANK_NO_ORGANISM, NCBI_TAXID_NOMATCH

        organism = rec.metadata["SOURCE"]["ORGANISM"]
        taxid = NcbiTaxonomy.id(organism)

        if taxid is None:
            rx = re.compile(r"taxon:(\d+)")
            for interval in rec.interval_metadata._intervals:
                if "db_xref" in interval.metadata:
                    val = interval.metadata['db_xref']
                    if isinstance(val, (list, tuple)):
                        val = ' '.join(val)

                    match = rx.search(val)
                    if match is not None and len(match.groups()) > 0:
                        taxid = int(match.groups()[0])
                        break

        return (organism, taxid)


class Ncbi_:
    _url = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
    id_to_sciname = None
    name_to_ids = None

    def __init__(self):
        self.df, self.merged = Cache.fetch(self._url)
        self.df = self.df.lazy().rename({"tax_id": TAXID})
        self.merged = self.merged.lazy().rename(
            {"old_tax_id": "old_" + TAXID, "new_tax_id": "new_" + TAXID}
        )
        self._load()

    def _load(self):
        # TODO: centralize the various strings used
        # fmt: off
        self.id_to_sciname = (self.df.filter(pl.col('name_class') == 'scientific name')
                                     .select([TAXID, 'name_txt'])
                                     .rename({"name_txt": NCBI_SCIENTIFIC_NAME})
                                     .collect())
        name_txt = (self.df.with_columns(pl.col('name_txt')
                                           .str
                                           .to_lowercase()
                                           .alias(NCBI_NAME)))
        unique = (self.df.with_columns(pl.col('unique_name')
                                         .str
                                         .to_lowercase()
                                         .alias(NCBI_NAME)))
        self.name_to_ids = (pl.concat([name_txt, unique])
                              .select([NCBI_NAME, TAXID])
                              .group_by(NCBI_NAME)
                              .agg(TAXID)
                              .collect())
        # fmt: on

    def id(self, name):
        hit = self.name_to_ids.filter(pl.col(NCBI_NAME) == name.lower())
        if len(hit) == 0:
            return None
        if len(hit) > 1:
            raise ValueError(f"Unexpected multiple hits on: {name}")
        else:
            return hit[TAXID][0].to_list()[0]

    def name(self, id):
        hit = self.id_to_sciname.filter(pl.col(TAXID) == id)
        if len(hit) == 0:
            return None
        elif len(hit) > 1:
            raise ValueError(f"Unexpected multiple hits on: {id}")
        else:
            return hit[NCBI_SCIENTIFIC_NAME][0]

    def to_treenode(self):
        pass


NcbiTaxonomy = Ncbi_()
