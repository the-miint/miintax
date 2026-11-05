"""The parity reference's checks. A reference file is used only if it matches its
sha256 in manifest.json, so what "matches pltax" means can't change silently."""

import hashlib
import json

import pytest
from reference import ParityReference

FILES = {"ref1.primary.tsv": b"G1\td__A\n", "components/x.parquet": b"PAR1"}


def make_reference(root):
    """A reference directory holding FILES, with an output and a component listed in
    its manifest the way miintax-parity/manifest.json lists them."""
    for name, data in FILES.items():
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_bytes(data)
    digest = {name: hashlib.sha256(data).hexdigest() for name, data in FILES.items()}
    manifest = {
        "outputs": {"ref1.primary.tsv": {"sha256": digest["ref1.primary.tsv"]}},
        "components": {
            "files": {
                "components/x.parquet": {"sha256": digest["components/x.parquet"]}
            }
        },
    }
    (root / "manifest.json").write_text(json.dumps(manifest))
    return ParityReference(root)


def test_listed_files_are_returned(tmp_path):
    """Outputs and components that match the manifest are usable by their names."""
    reference = make_reference(tmp_path)
    for name in FILES:
        assert reference.path(name) == tmp_path / name


def test_a_changed_file_fails(tmp_path):
    """A reference file edited after the manifest was written fails the test that
    uses it, naming the file."""
    reference = make_reference(tmp_path)
    (tmp_path / "ref1.primary.tsv").write_bytes(b"G1\td__B\n")
    with pytest.raises(pytest.fail.Exception, match="ref1.primary.tsv does not match"):
        reference.path("ref1.primary.tsv")


def test_an_unlisted_name_fails(tmp_path):
    """A name the manifest doesn't list (a typo, or a file nobody hashed) fails with
    the name, instead of a KeyError or an unchecked file."""
    reference = make_reference(tmp_path)
    with pytest.raises(pytest.fail.Exception, match="ref2.primary.tsv is not listed"):
        reference.path("ref2.primary.tsv")
