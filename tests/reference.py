"""The pltax parity reference, with each file checked against manifest.json, and the
helpers that compare miintax's tables with pltax's."""

import hashlib
import json
from pathlib import Path

import pytest

from miintax.constants import RANKS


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

    def _check(self, path, sha256):
        if path not in self._verified:
            with path.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            if digest != sha256:
                pytest.fail(f"{path} does not match its sha256 in {self.manifest}")
            self._verified.add(path)
        return path

    def path(self, name):
        """The path of output or component name, once it is verified."""
        if name not in self._expected:
            pytest.fail(
                f"{name} is not listed as an output or component in {self.manifest}"
            )
        return self._check(self.root / name, self._expected[name])

    def input(self, name):
        """The path of the input the manifest calls name (e.g. 'ltp_csv'), relative to
        the reference directory, once it is verified."""
        if name not in self._inputs:
            pytest.fail(f"{name} is not listed as an input in {self.manifest}")
        relative, sha256 = self._inputs[name]
        return self._check(self.root / relative, sha256)


def from_pltax(struct):
    """pltax's lineage struct (fields <rank> and <rank>_polylabel) as a miintax
    lineage struct (fields <rank> and <rank>_poly)."""
    fields = [f"'{rank}': {struct}['{rank}']" for rank in RANKS]
    fields += [f"'{rank}_poly': {struct}['{rank}_polylabel']" for rank in RANKS]
    return "{" + ", ".join(fields) + "}"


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
