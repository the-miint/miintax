import urllib
import os
import pathlib
import tarfile
from typing import Union
import urllib.request as urllib2
import io

from ncbi_acc_download.core import Config, get_url_by_format, build_params, get_stream
import skbio
import bp
import pandas as pd  # skbio taxdump needs this
import polars as pl

from ._logger import Logable


class _Cache(Logable):
    """Cache files locally"""

    FILEEXT_PARQUET = ".parquet"
    FILEEXT_NEWICK = ".newick"
    FILEEXT_GENBANK = ".genbank"
    FILETYPE_PARQUET = "parquet"
    FILETYPE_NEWICK = "newick"
    FILETYPE_GENBANK = "genbank"

    def __init__(self, base):
        self._base = pathlib.Path(base)

    def _exists(self, url: pathlib.Path, filetype: str):
        return os.path.exists(self._make_cache_filename(url, filetype=filetype))

    def _make_cache_filename(self, url: pathlib.Path, filetype: str):
        match filetype:
            case self.FILETYPE_PARQUET:
                fileext = self.FILEEXT_PARQUET
            case self.FILETYPE_NEWICK:
                fileext = self.FILEEXT_NEWICK
            case self.FILETYPE_GENBANK:
                fileext = self.FILEEXT_GENBANK
            case _:
                raise ValueError(f"Unknown filetype: {filetype}")

        name = pathlib.Path(os.path.basename(url))
        return self._base / name.with_suffix(fileext)

    def fetch_accession(self, genbank_accession):
        if self._exists(genbank_accession, filetype=self.FILETYPE_GENBANK):
            content = self.read(genbank_accession, filetype=self.FILETYPE_GENBANK)
        else:
            self.log_info(f"Read from remote: {genbank_accession}")
            self.log_info("IGNORING, NCBI is being weird, always giving 400 errors.")
            raise ValueError('boring')
            #config = Config()
            #url = get_url_by_format(config)
            #params = build_params(genbank_accession, config)
            #content = get_stream(url, params).content
            #self.write(genbank_accession, content, filetype=self.FILETYPE_GENBANK)

        return next(skbio.read(io.BytesIO(content), format="genbank"))

    def fetch(self, url: pathlib.Path, **kwargs):
        match url:
            case u if str(u).endswith("taxdump.tar.gz"):
                return self.fetch_taxdump(url, **kwargs)
            case u if str(u).endswith(".tsv"):
                return self.fetch_csvlike(url, **kwargs)
            case u if str(u).endswith(".tsv.gz"):
                return self.fetch_csvlike(url, **kwargs)
            case u if str(u).endswith(".csv"):
                return self.fetch_csvlike(url, **kwargs)
            case u if str(u).endswith(".csv.gz"):
                return self.fetch_csvlike(url, **kwargs)
            case u if str(u).endswith(".jplace"):
                return self.fetch_jplace(url, **kwargs)
            case u if os.path.isdir(str(u)):
                return self.fetch_jplace(url, **kwargs)
            case _:
                # I guess we try csvlike
                return self.fetch_csvlike(url, **kwargs)

    def fetch_taxdump(self, url: pathlib.Path, **kwargs):
        if self._exists(url, filetype=self.FILETYPE_PARQUET):
            try:
                df = self.read(url, filetype=self.FILETYPE_PARQUET)
                plmerged = self.read(url + ".merged", filetype=self.FILETYPE_PARQUET)
            except:  # noqa
                raise IOError("Cache appears bad")
        else:
            self.log_info(f"Read from remote: {url}")

            # this voodoo derived from
            # https://stackoverflow.com/a/68384927
            remote = urllib2.urlopen(str(url))
            tgz = tarfile.open(fileobj=io.BytesIO(remote.read()), mode="r:gz")
            nodes_data = io.BytesIO(tgz.extractfile("nodes.dmp").read())
            names_data = io.BytesIO(tgz.extractfile("names.dmp").read())
            merged_data = tgz.extractfile("merged.dmp").read()

            nodes = skbio.read(
                nodes_data, into=pd.DataFrame, format="taxdump", scheme="nodes_slim"
            )

            names = skbio.read(
                names_data, format="taxdump", scheme="names", into=pd.DataFrame
            )

            # skbio doesn't presently define a schema, and polars expects
            # separators to be a single byte
            merged_data = merged_data.replace(b"\t|\n", b"\n")
            merged_data = merged_data.replace(b"\t|\t", b"\t")

            plnodes = pl.from_pandas(nodes, include_index=True)
            plnames = pl.from_pandas(names, include_index=True)
            plmerged = pl.read_csv(
                merged_data,
                separator="\t",
                schema={"old_tax_id": pl.Int64, "new_tax_id": pl.Int64},
            )

            df = plnames.join(plnodes, on="tax_id", how="inner")
            #
            # In [61]: data = open('merged.dmp', 'rb').read()

            # In [62]: dumb = io.BytesIO(data.replace(b'\t|\n', b'\n').replace(b'\t|\t', b'\t'))

            # In [63]: pl.read_csv(dumb, separator='\t', schema={'old_taxid': pl.Int64, 'new_taxid': pl.Int64})
            self.write(url, df, filetype=self.FILETYPE_PARQUET)
            self.write(url + ".merged", plmerged, filetype=self.FILETYPE_PARQUET)

        return df.lazy(), plmerged.lazy()

    def fetch_jplace(self, url: pathlib.Path, **kwargs):
        if os.path.isdir(str(url)):
            files = os.listdir(str(url))
            if len(files) > 2:
                raise IOError("too many files")
            treefp = None
            placementfp = None
            for f in files:
                if f.endswith('nwk'):
                    if treefp is not None:
                        raise IOError("cannot determine tree file")
                    treefp = str(url) + '/' + f
                if f.endswith('parquet'):
                    if placementfp is not None:
                        raise IOError("cannot determine placement file")
                    placementfp = str(url) + '/' + f
            placements = pl.scan_parquet(placementfp)
            tree = bp.to_skbio_treenode(bp.parse_newick(open(treefp).read()))

        elif self._exists(url, filetype=self.FILETYPE_PARQUET):
            try:
                placements = self.read(url, filetype=self.FILETYPE_PARQUET)
                tree = self.read(url, filetype=self.FILETYPE_NEWICK)
            except:  # noqa
                raise IOError("Cache appears bad")
        else:
            self.log_info(f"Read from remote: {url}")

            # TODO: consider actually supporting URLs...
            with open(url) as fp:
                placements_pd, tree_bp = bp.parse_jplace(fp.read())

            placements = pl.from_pandas(placements_pd)
            tree = bp.to_skbio_treenode(tree_bp)

            self.write(url, placements, filetype=self.FILETYPE_PARQUET)
            self.write(url, tree, filetype=self.FILETYPE_NEWICK)

        return placements.lazy(), tree

    def fetch_csvlike(self, url: pathlib.Path, **kwargs):
        if not kwargs:
            kwargs = {"separator": "\t", "infer_schema_length": 1000000}

        if self._exists(url, filetype=self.FILETYPE_PARQUET):
            try:
                df = self.read(url, filetype=self.FILETYPE_PARQUET)
            except:  # noqa
                raise IOError("Cache appears bad")
        else:
            try:
                self.log_info(f"Read from remote: {url}")
                # we read rather than scan as we will be caching locally
                df = pl.read_csv(url, **kwargs)
            except urllib.error.URLError:
                raise IOError(f"Malformed domain? {url}")
            except urllib.error.HTTPError:
                raise ValueError(f"URL not found, bad version spec? {url}")

            self.write(url, df, filetype=self.FILETYPE_PARQUET)

        return df.lazy()

    def read(self, url: pathlib.Path, filetype: str):
        cache_filename = str(self._make_cache_filename(url, filetype=filetype))
        self.log_info(f"Read from cache: {cache_filename}")

        match filetype:
            case self.FILETYPE_PARQUET:
                return pl.scan_parquet(cache_filename)
            case self.FILETYPE_NEWICK:
                with open(cache_filename) as fp:
                    return bp.to_skbio_treenode(
                        bp.parse_newick(fp.read()),
                    )
            case self.FILETYPE_GENBANK:
                with open(cache_filename, "rb") as fp:
                    return fp.read()
            case _:
                raise ValueError(f"Unrecognized filetype {filetype}")

    def write(
        self,
        url: pathlib.Path,
        obj: Union[pl.DataFrame, skbio.TreeNode],
        filetype: str,
    ):
        self._base.mkdir(parents=True, exist_ok=True)
        cache_filename = str(self._make_cache_filename(url, filetype=filetype))

        match filetype:
            case self.FILETYPE_PARQUET:
                obj.write_parquet(cache_filename)
            case self.FILETYPE_NEWICK:
                obj = bp.from_skbio_treenode(obj)
                with open(cache_filename, "w") as fp:
                    bp.write_newick(obj, fp, include_edge=True)
            case self.FILETYPE_GENBANK:
                with open(cache_filename, "wb") as fp:
                    fp.write(obj)
            case _:
                raise ValueError(f"Unrecognized filetype {filetype}")


Cache = _Cache("local-cache")
