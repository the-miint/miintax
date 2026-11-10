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


RAW = {"bac120_metadata_r232.tsv.gz": b"gz", "qc_failed_r232.tsv": b"Accession\n"}


def make_checksummed_directory(tmp_path):
    """A reference directory, and beside it a directory 'raw' holding RAW and a
    SHA256SUMS in sha256sum's format, as ../gtdb-r232 sits beside miintax-parity."""
    root = tmp_path / "reference"
    root.mkdir()
    manifest = {"outputs": {}, "components": {"files": {}}}
    (root / "manifest.json").write_text(json.dumps(manifest))
    raw = tmp_path / "raw"
    raw.mkdir()
    for name, data in RAW.items():
        (raw / name).write_bytes(data)
    (raw / "SHA256SUMS").write_text(
        "".join(f"{hashlib.sha256(d).hexdigest()}  {n}\n" for n, d in RAW.items())
    )
    return ParityReference(root), raw


def test_a_checksummed_directory_is_returned(tmp_path):
    """A directory whose files all match its SHA256SUMS is usable by its path relative
    to the reference. Hidden files, such as Finder's .DS_Store, are ignored."""
    reference, raw = make_checksummed_directory(tmp_path)
    (raw / ".DS_Store").write_bytes(b"finder")
    assert reference.directory("../raw").resolve() == raw.resolve()


def test_a_changed_file_in_a_checksummed_directory_fails(tmp_path):
    """A raw input that changed since its sums were taken fails the test that uses
    it, naming the file and the sums."""
    reference, raw = make_checksummed_directory(tmp_path)
    (raw / "qc_failed_r232.tsv").write_bytes(b"Accession\nGB_1\n")
    with pytest.raises(
        pytest.fail.Exception,
        match=r"qc_failed_r232.tsv does not match its sha256 in .*SHA256SUMS",
    ):
        reference.directory("../raw")


def test_an_unlisted_file_in_a_checksummed_directory_fails(tmp_path):
    """miint reads a release directory whole, so a file nobody hashed, such as another
    release's metadata, would change the result. It fails, by name."""
    reference, raw = make_checksummed_directory(tmp_path)
    (raw / "ar53_metadata_r232.tsv.gz").write_bytes(b"gz")
    with pytest.raises(
        pytest.fail.Exception, match=r"not listed in .*\['ar53_metadata_r232.tsv.gz'\]"
    ):
        reference.directory("../raw")


def test_a_missing_file_in_a_checksummed_directory_fails(tmp_path):
    """A file SHA256SUMS lists but the directory lacks fails, by name, rather than
    being read as an empty release."""
    reference, raw = make_checksummed_directory(tmp_path)
    with (raw / "SHA256SUMS").open("a") as sums:
        sums.write(f"{hashlib.sha256(b'gz').hexdigest()}  ar53_metadata_r232.tsv.gz\n")
    with pytest.raises(
        pytest.fail.Exception, match=r"lacks files .*\['ar53_metadata_r232.tsv.gz'\]"
    ):
        reference.directory("../raw")


def test_a_directory_without_sha256sums_fails(tmp_path):
    """A directory with nothing to check its files against fails, rather than being
    read unchecked."""
    reference, _ = make_checksummed_directory(tmp_path)
    (tmp_path / "unsummed").mkdir()
    with pytest.raises(pytest.fail.Exception, match="SHA256SUMS not found"):
        reference.directory("../unsummed")
