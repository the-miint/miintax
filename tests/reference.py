"""The pltax parity reference, with each file checked against manifest.json or a
SHA256SUMS file, and the helpers that compare miintax's tables with pltax's."""

import hashlib
import json
from pathlib import Path

import pytest

from miintax.constants import RANKS
from miintax.sources import g_accession
from miintax.sql import literal

# A GTDB taxonomy with no label below the domain, as GTDB writes one: 'd__Bacteria', or
# with empty tags.
_ONLY_A_DOMAIN = r"^d__[^;]+(;[pcofgs]__)*$"


class ParityReference:
    """The inputs, outputs and components of a pltax reference directory
    (miintax-parity/).

    A file is hashed the first time it is asked for, and must match its sha256 in
    manifest.json. A reference that changed fails the test instead of silently moving
    what "matches pltax" means.
    """

    def __init__(self, root):
        self.root = Path(root)
        self.manifest = self.root / "manifest.json"
        entries = json.loads(self.manifest.read_text())
        self._expected = {
            name: entry["sha256"]
            for group in (entries["outputs"], entries["components"]["files"])
            for name, entry in group.items()
        }
        self._inputs = {
            name: (entry["path"], entry["sha256"])
            for name, entry in entries.get("inputs", {}).items()
        }
        self._verified = set()

    def _check(self, path, sha256, listed_in):
        if path not in self._verified:
            with path.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            if digest != sha256:
                pytest.fail(f"{path} does not match its sha256 in {listed_in}")
            self._verified.add(path)
        return path

    def path(self, name):
        """The path of output or component name, once it is verified."""
        if name not in self._expected:
            pytest.fail(
                f"{name} is not listed as an output or component in {self.manifest}"
            )
        return self._check(self.root / name, self._expected[name], self.manifest)

    def input(self, name):
        """The path of the input the manifest calls name (e.g. 'ltp_csv'), relative to
        the reference directory, once it is verified."""
        if name not in self._inputs:
            pytest.fail(f"{name} is not listed as an input in {self.manifest}")
        relative, sha256 = self._inputs[name]
        return self._check(self.root / relative, sha256, self.manifest)

    def directory(self, relative):
        """The path of the directory `relative` to the reference directory, once it
        holds exactly the files its SHA256SUMS lists, each matching its sum. Hidden
        files, such as Finder's .DS_Store, are ignored.

        This is for inputs the manifest doesn't list, such as GTDB's raw release files
        in ../gtdb-r232, which miint reads as a whole directory: a file added there
        would be read too."""
        path = self.root / relative
        sums = path / "SHA256SUMS"
        if not sums.is_file():
            pytest.fail(f"{sums} not found")
        expected = {}
        for line in sums.read_text().splitlines():
            if line.strip():
                digest, name = line.split(maxsplit=1)
                # sha256sum marks a file hashed in binary mode with '*'.
                expected[name.removeprefix("*")] = digest
        present = {
            entry.name
            for entry in path.iterdir()
            if not entry.name.startswith(".") and entry.name != "SHA256SUMS"
        }
        unlisted = sorted(present - expected.keys())
        if unlisted:
            pytest.fail(f"{path} holds files not listed in {sums}: {unlisted}")
        missing = sorted(expected.keys() - present)
        if missing:
            pytest.fail(f"{path} lacks files listed in {sums}: {missing}")
        for name, digest in sorted(expected.items()):
            self._check(path / name, digest, sums)
        return path


def pltax_struct(struct):
    """pltax's lineage struct (fields <rank> and <rank>_polylabel) in the form
    to_pltax gives (fields <rank> and <rank>_poly), to compare with it."""
    fields = [f"'{rank}': {struct}['{rank}']" for rank in RANKS]
    fields += [f"'{rank}_poly': {struct}['{rank}_polylabel']" for rank in RANKS]
    return "{" + ", ".join(fields) + "}"


def to_pltax(lin):
    """SQL for lineage struct lin in pltax's form: each rank's base name, the
    epithet at species, and in <rank>_poly each rank's GTDB suffix. A NULL lineage
    stays NULL. It drops the genus written in a species, which pltax didn't keep."""

    def split(rank):
        if rank == "species":
            return f"gtdb_species_label(({lin})['species'])", "epithet"
        return f"gtdb_label(({lin})['{rank}'])", "base"

    fields = [f"'{r}': {split(r)[0]}['{split(r)[1]}']" for r in RANKS]
    fields += [
        f"'{r}_poly': {split(r)[0]}['{'epithet_suffix' if r == 'species' else 'suffix'}']"
        for r in RANKS
    ]
    return f"CASE WHEN ({lin}) IS NOT NULL THEN {{{', '.join(fields)}}} END"


def from_pltax(struct):
    """pltax's lineage struct as a lineage struct: each name whole, with its suffix,
    and at species the binomial, whose genus is the lineage's."""

    def whole(rank):
        return (
            f"{struct}['{rank}'] || coalesce('_' || {struct}['{rank}_polylabel'], '')"
        )

    fields = [f"'{r}': {whole(r)}" for r in RANKS if r != "species"]
    fields.append(f"'species': {whole('genus')} || ' ' || {whole('species')}")
    fields.append("'strain': NULL::VARCHAR")
    return "{" + ", ".join(fields) + "}"


def load_pltax_lineages(con, parity_file):
    """Create gtdb_lineage and ltp_lineage(id, lin) from pltax's own GTDB and LTP
    structs (r232 and 10_2024), so that differences in reading the sources can't show
    up in a pass's parity. parity_file is the fixture of that name."""
    for table, struct in (
        ("gtdb_lineage", "lineage_gtdb_struct"),
        ("ltp_lineage", "lineage_ltp_struct"),
    ):
        path = parity_file(f"components/{table}.parquet")
        con.execute(
            f"""CREATE TABLE {table} AS
                SELECT accession_greengenes2 AS id, {from_pltax(struct)} AS lin
                FROM read_parquet({literal(path)})"""
        )


def pltax_final(path):
    """pltax's final LTP state as (id, lin, method, rank).

    An unassigned record has an all-NULL struct, here NULL. The last processing message
    of an assigned record names its rank and method: 'Phylogenetic polyphyletic <rank>
    match to GTDB', or 'Exact <rank> match to GTDB', followed by 'using the same NCBI
    tax ID' for a synonym."""
    return f"""
        SELECT id,
               CASE WHEN s['domain'] IS NOT NULL THEN {from_pltax("s")} END AS lin,
               CASE WHEN starts_with(msg, 'Phylogenetic') THEN 'phylogenetic'
                    WHEN starts_with(msg, 'Exact')
                         AND ends_with(msg, 'using the same NCBI tax ID')
                    THEN 'ncbi_synonym'
                    WHEN starts_with(msg, 'Exact') THEN 'exact' END AS method,
               CASE WHEN method IS NOT NULL
                    THEN nullif(regexp_extract(msg, '(\\w+) match', 1), '') END AS rank
        FROM (SELECT accession_ltp AS id, lineage_greengenes2_struct AS s,
                     processing_messages[-1] AS msg
              FROM read_parquet({literal(path)}))"""


def left_out(gtdb):
    """SQL for the GTDB ids miintax leaves out by decision, and pltax kept: the genomes
    in the qc_failed file of the GTDB release in directory gtdb, which miintax doesn't
    read, and the metadata records in gtdb_raw, as load_gtdb creates it, with only a
    domain. Read here without miintax's lineage parser. A qc_failed genome that is also
    in the metadata isn't left out: its metadata line must still match."""
    return f"""
        (SELECT {g_accession('"Accession"')} AS id
         FROM read_gtdb_qc_failed(source := {literal(gtdb)})
         EXCEPT SELECT {g_accession("accession")} FROM gtdb_raw)
        UNION
        SELECT {g_accession("accession")} FROM gtdb_raw
        WHERE regexp_matches(gtdb_taxonomy, {literal(_ONLY_A_DOMAIN)})"""


def assert_same_rows(con, ours, theirs):
    """Fail unless two queries return the same multiset of rows, showing examples of
    each side's extra rows."""
    extra = {}
    for name, left, right in (("miintax", ours, theirs), ("pltax", theirs, ours)):
        query = f"SELECT * FROM ({left}) EXCEPT ALL SELECT * FROM ({right})"
        count = con.execute(f"SELECT count(*) FROM ({query})").fetchone()[0]
        examples = con.execute(f"{query} LIMIT 3").fetchall()
        extra[name] = (count, examples)
    assert extra["miintax"][0] == 0 and extra["pltax"][0] == 0, extra
