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


def make_reference_with_input(tmp_path, data=b"A1\tFoo bar\tBacteria\n"):
    """A reference whose manifest lists an input outside the reference directory, by a
    path relative to it, as miintax-parity lists '../local-cache/…'."""
    root = tmp_path / "reference"
    root.mkdir()
    (tmp_path / "input.csv").write_bytes(data)
    manifest = {
        "outputs": {},
        "components": {"files": {}},
        "inputs": {
            "ltp_csv": {
                "path": "../input.csv",
                "sha256": hashlib.sha256(data).hexdigest(),
            }
        },
    }
    (root / "manifest.json").write_text(json.dumps(manifest))
    return ParityReference(root)


def test_inputs_resolve_relative_to_the_reference(tmp_path):
    """Inputs are named by their manifest key and found relative to the reference
    directory, so parity tests read exactly the files pltax read."""
    reference = make_reference_with_input(tmp_path)
    assert reference.input("ltp_csv").resolve() == (tmp_path / "input.csv").resolve()


def test_a_changed_input_fails(tmp_path):
    """An input that changed since pltax's run fails the test that uses it."""
    reference = make_reference_with_input(tmp_path)
    (tmp_path / "input.csv").write_bytes(b"A1\tFoo baz\tBacteria\n")
    with pytest.raises(pytest.fail.Exception, match="input.csv does not match"):
        reference.input("ltp_csv")


def test_an_unlisted_input_fails(tmp_path):
    """An input the manifest doesn't list fails with its name."""
    reference = make_reference_with_input(tmp_path)
    with pytest.raises(pytest.fail.Exception, match="ltp_parquet is not listed"):
        reference.input("ltp_parquet")
