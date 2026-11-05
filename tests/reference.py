"""The pltax parity reference, with each file checked against manifest.json."""

import hashlib
import json
from pathlib import Path

import pytest


class ParityReference:
    """The outputs and components of a pltax reference directory (miintax-parity/).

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
        self._verified = set()

    def path(self, name):
        """The path of reference file name, once it is verified."""
        if name not in self._expected:
            pytest.fail(
                f"{name} is not listed as an output or component in {self.manifest}"
            )
        path = self.root / name
        if name not in self._verified:
            with path.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            if digest != self._expected[name]:
                pytest.fail(f"{path} does not match its sha256 in {self.manifest}")
            self._verified.add(name)
        return path
