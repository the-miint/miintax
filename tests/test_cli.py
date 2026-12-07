"""The command line.

miintax build takes one GTDB source, one LTP source, a taxdump and the tree, writes
<prefix>.primary.tsv and <prefix>.secondary.tsv, and keeps the database with every
stage. A wrong invocation exits 2 before anything is created; a failure during the
build, a violated invariant included, exits 1 with the reason.

miintax check reports the invariants of any output's files, and miintax diff the
changes between two outputs. Both exit as diff(1) does: 0 for none, 1 for some, and 2
when they couldn't tell."""

import gzip
import hashlib
import subprocess
import sys

import duckdb
import pytest
from input_files import (
    BUILD_PRIMARY,
    BUILD_SECONDARY,
    CONFLICT_PRIMARY,
    CONFLICT_SECONDARY,
    write_build_inputs,
    write_conflict_inputs,
)

import miintax.cli
from miintax.cli import main


def arguments(inputs, output, *extra):
    """The build command for build() keyword arguments inputs, writing to output."""
    argv = ["build"]
    for path in inputs.get("gtdb_metadata", ()):
        argv += ["--gtdb-metadata", path]
    for option, key in (
        ("--ltp", "ltp"),
        ("--taxdump", "taxdump"),
        ("--tree", "tree"),
    ):
        if inputs.get(key):
            argv += [option, inputs[key]]
    return [*argv, "--output", str(output), *extra]


@pytest.fixture
def inputs(tmp_path):
    """The tiny build's input files, as build() keyword arguments."""
    directory = tmp_path / "inputs"
    directory.mkdir()
    return write_build_inputs(directory)


@pytest.fixture
def conflict(tmp_path):
    """The conflicting build's input files, as build() keyword arguments. Its outputs
    violate I1."""
    directory = tmp_path / "conflict"
    directory.mkdir()
    return write_conflict_inputs(directory)


def test_build_writes_both_files_and_keeps_the_database(inputs, tmp_path):
    """A build exits 0, writes the two files and keeps <prefix>.duckdb, which holds the
    taxonomy tables, provenance and every stage, for inspection in the DuckDB
    shell."""
    assert main(arguments(inputs, tmp_path / "out")) == 0
    assert (tmp_path / "out.primary.tsv").read_bytes() == BUILD_PRIMARY.encode()
    assert (tmp_path / "out.secondary.tsv").read_bytes() == BUILD_SECONDARY.encode()
    with duckdb.connect(str(tmp_path / "out.duckdb"), read_only=True) as con:
        count = con.execute("SELECT count(*) FROM taxonomy_primary").fetchone()[0]
        assert count == 4
        assert con.execute("SELECT count(*) FROM provenance").fetchone()[0] == 4


def test_database_names_another_file_or_none(inputs, tmp_path):
    """--database puts the database elsewhere, and ':memory:' keeps none."""
    elsewhere = tmp_path / "stages.duckdb"
    argv = arguments(inputs, tmp_path / "a", "--database", str(elsewhere))
    assert main(argv) == 0
    assert elsewhere.is_file()
    assert not (tmp_path / "a.duckdb").exists()

    assert main(arguments(inputs, tmp_path / "b", "--database", ":memory:")) == 0
    assert (tmp_path / "b.primary.tsv").read_bytes() == BUILD_PRIMARY.encode()
    assert not (tmp_path / "b.duckdb").exists()


@pytest.mark.parametrize(
    "change, extra, message",
    [
        (
            {"gtdb_metadata": ()},
            [],
            "give exactly one of --gtdb-metadata and --gtdb-release",
        ),
        ({}, ["--gtdb-release", "232"], "exactly one of --gtdb-metadata and"),
        ({"ltp": None}, [], "give exactly one of --ltp and --ltp-release"),
        ({}, ["--ltp-release", "LTP_10_2024"], "exactly one of --ltp and"),
        ({"tree": None}, [], "--tree"),
    ],
)
def test_an_invocation_without_one_source_of_each_exits_2(
    inputs, tmp_path, capsys, change, extra, message
):
    """Exactly one GTDB source and one LTP source, and a tree. Anything else is a usage error, reported before any input is read
    and before the database is created, so the same command can be rerun once
    corrected."""
    with pytest.raises(SystemExit) as exit:
        main(arguments(inputs | change, tmp_path / "out", *extra))
    assert exit.value.code == 2
    assert message in capsys.readouterr().err
    assert not (tmp_path / "out.duckdb").exists()


@pytest.mark.parametrize("database", [None, "other.duckdb"])
def test_an_existing_database_is_refused(inputs, tmp_path, capsys, database):
    """A build never adds to or overwrites a database: one that exists already, at
    the default path or the one given, is a usage error, and is left as it was."""
    path = tmp_path / (database or "out.duckdb")
    path.write_bytes(b"not a database")
    extra = ["--database", str(path)] if database else []
    with pytest.raises(SystemExit) as exit:
        main(arguments(inputs, tmp_path / "out", *extra))
    assert exit.value.code == 2
    assert f"{path} exists: remove it or pass --database" in capsys.readouterr().err
    assert path.read_bytes() == b"not a database"


@pytest.mark.parametrize("name", ["primary", "secondary"])
def test_existing_output_files_are_refused(inputs, tmp_path, capsys, name):
    """A build never overwrites an earlier run's files, even with no database to
    refuse, so the two files and the database always come from one run."""
    path = tmp_path / f"out.{name}.tsv"
    path.write_bytes(b"earlier")
    with pytest.raises(SystemExit) as exit:
        main(arguments(inputs, tmp_path / "out", "--database", ":memory:"))
    assert exit.value.code == 2
    err = capsys.readouterr().err
    assert f"{path} exists: remove it or choose another --output" in err
    assert path.read_bytes() == b"earlier"


def test_an_output_directory_that_does_not_exist_exits_2(inputs, tmp_path, capsys):
    """The files go beside the prefix, so its directory must exist; the build would
    otherwise fail only at its end."""
    with pytest.raises(SystemExit) as exit:
        main(arguments(inputs, tmp_path / "missing" / "out"))
    assert exit.value.code == 2
    err = capsys.readouterr().err
    assert f"the output directory {tmp_path / 'missing'} does not exist" in err


@pytest.mark.parametrize("suffix", ["", "/"])
def test_an_output_that_names_a_directory_exits_2(inputs, tmp_path, capsys, suffix):
    """--output is a prefix for file names. Naming a directory, with or without a
    final '/', would write hidden files inside it ('.primary.tsv')."""
    output = f"{tmp_path}{suffix}"
    with pytest.raises(SystemExit) as exit:
        main(arguments(inputs, output))
    assert exit.value.code == 2
    err = capsys.readouterr().err
    assert f"--output names a directory, not a file prefix: {output}" in err
    assert not list(tmp_path.glob(".*"))


def test_a_failed_build_exits_1_with_the_reason(inputs, tmp_path, capsys):
    """A build that fails, here on a tree file that doesn't exist, exits 1 and says
    why, without a traceback. The database is kept, holding the stages built before
    the failure, and the message says where it is."""
    missing = tmp_path / "missing.nwk"
    code = main(arguments(inputs | {"tree": str(missing)}, tmp_path / "out"))
    assert code == 1
    err = capsys.readouterr().err
    assert "miintax: error: " in err
    assert str(missing) in err
    assert "Traceback" not in err
    database = tmp_path / "out.duckdb"
    assert f"{database} keeps the stages built before the failure" in err
    with duckdb.connect(str(database), read_only=True) as con:
        assert con.execute("SELECT count(*) FROM ltp_lineage").fetchone()[0] == 2


def test_an_os_error_during_the_build_exits_1(inputs, tmp_path, capsys, monkeypatch):
    """Any OSError, such as an unwritable release cache, is reported like other
    failures, not as a traceback."""

    def unwritable(*args, **kwargs):
        raise PermissionError("cannot write the cache")

    monkeypatch.setattr(miintax.cli, "build", unwritable)
    assert main(arguments(inputs, tmp_path / "out")) == 1
    assert "miintax: error: cannot write the cache" in capsys.readouterr().err


def correction(original, evidence="a test"):
    """A corrections file line: AB000002's species, expected as original, is Bacillus
    subtilis, which the tiny build's GTDB confirms, with evidence."""
    return (
        '{"accession": "AB000002", "kind": "spelling", '
        f'"original": "{original}", "corrected": "Bacillus subtilis", '
        f'"ncbi_taxid": 1423, "evidence": "{evidence}"}}\n'
    )


def test_ltp_corrections_names_the_corrections_file(inputs, tmp_path):
    """--ltp-corrections applies another corrections file in place of miintax's own:
    here AB000002 becomes Bacillus subtilis, and matches at species."""
    path = tmp_path / "corrections.ndjson"
    path.write_text(correction("Bacillus novus"))
    argv = arguments(inputs, tmp_path / "out", "--ltp-corrections", str(path))
    assert main(argv) == 0
    primary = (tmp_path / "out.primary.tsv").read_text()
    assert (
        "AB000002\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
        "f__Bacillaceae; g__Bacillus; s__Bacillus subtilis\n"
    ) in primary
    assert (tmp_path / "out.secondary.tsv").read_text() == ""


def test_a_missing_ltp_corrections_file_exits_2(inputs, tmp_path, capsys):
    """A corrections file that doesn't exist is a usage error, reported before
    anything is created."""
    missing = tmp_path / "missing.ndjson"
    argv = arguments(inputs, tmp_path / "out", "--ltp-corrections", str(missing))
    with pytest.raises(SystemExit) as exit:
        main(argv)
    assert exit.value.code == 2
    assert str(missing) in capsys.readouterr().err
    assert not (tmp_path / "out.duckdb").exists()


def test_a_stale_correction_exits_1_naming_the_record(inputs, tmp_path, capsys):
    """A correction expecting a value LTP no longer has fails the build: it exits 1,
    naming the record, the value found and the value expected, and writes no file."""
    path = tmp_path / "corrections.ndjson"
    path.write_text(correction("Bacillus vetus"))
    argv = arguments(inputs, tmp_path / "out", "--ltp-corrections", str(path))
    assert main(argv) == 1
    err = capsys.readouterr().err
    assert "AB000002 has 'Bacillus novus', expected 'Bacillus vetus'" in err
    assert not (tmp_path / "out.primary.tsv").exists()


def test_a_missing_miint_extension_exits_1(inputs, tmp_path, capsys):
    """--miint-extension loads that miint build; one that doesn't exist is named."""
    missing = tmp_path / "miint.duckdb_extension"
    argv = arguments(inputs, tmp_path / "out", "--miint-extension", str(missing))
    assert main(argv) == 1
    err = capsys.readouterr().err
    assert "miintax: error: " in err
    assert str(missing) in err


def test_a_miint_that_fails_to_load_leaves_no_database(inputs, tmp_path, capsys):
    """miint is loaded before the database is created, so a miint that fails to load
    leaves nothing behind, and the same command can be rerun once miint is fixed."""
    broken = tmp_path / "miint.duckdb_extension"
    broken.write_bytes(b"not an extension")
    argv = arguments(inputs, tmp_path / "out", "--miint-extension", str(broken))
    assert main(argv) == 1
    assert "miintax: error: " in capsys.readouterr().err
    assert not (tmp_path / "out.duckdb").exists()


def test_a_build_that_violates_an_invariant_writes_no_file(conflict, tmp_path, capsys):
    """The conflicting build's files would put g__Quasibacillus under two families.
    The build exits 1, writes neither file, and says which invariant failed and how to
    write the files anyway. Every stage was built, so the database keeps them all, and
    the violations; the message says so, rather than that it stopped early."""
    assert main(arguments(conflict, tmp_path / "out")) == 1
    err = capsys.readouterr().err
    assert "miintax: error: 1 invariant violation (I1: 1 label)" in err
    assert "--allow-violations writes the files anyway" in err
    database = tmp_path / "out.duckdb"
    assert (
        f"miintax: {database} keeps every stage, and the violations in "
        "invariant_violations"
    ) in err
    assert "before the failure" not in err
    assert not list(tmp_path.glob("out.*.tsv"))
    with duckdb.connect(str(tmp_path / "out.duckdb"), read_only=True) as con:
        rows = con.execute("SELECT invariant, label FROM invariant_violations")
        assert rows.fetchall() == [("I1", "g__Quasibacillus")]


def test_allow_violations_writes_the_files(conflict, tmp_path):
    """--allow-violations writes the files of a build that violates an invariant, to
    measure it; the build exits 0."""
    assert main(arguments(conflict, tmp_path / "out", "--allow-violations")) == 0
    assert (tmp_path / "out.primary.tsv").read_bytes() == CONFLICT_PRIMARY.encode()
    assert (tmp_path / "out.secondary.tsv").read_bytes() == CONFLICT_SECONDARY.encode()


# --- the ledger ------------------------------------------------------------------------


def ledger_header(path):
    """The lines of the ledger's header block."""
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return [line for line in f.read().splitlines() if line.startswith("# ")]


def test_build_writes_the_ledger(inputs, tmp_path):
    """miintax build writes PREFIX.ledger.tsv.gz beside the two files: a row per record
    the build read, which DuckDB reads as the header block says, and the checksums of
    the two files written with it."""
    assert main(arguments(inputs, tmp_path / "out")) == 0
    path = tmp_path / "out.ledger.tsv.gz"
    with duckdb.connect() as con:
        ids = con.execute(
            f"SELECT id FROM read_csv('{path}', delim = '\t', comment = '#', "
            "header = true)"
        ).fetchall()
    assert [id for (id,) in ids] == [
        "AB000001",
        "AB000002",
        "G000000001",
        "G000000003",
        "G000000004",
    ]
    header = ledger_header(path)
    for name in ("primary", "secondary"):
        data = (tmp_path / f"out.{name}.tsv").read_bytes()
        line = (
            f"# output: out.{name}.tsv; bytes: {len(data)}; "
            f"sha256: {hashlib.sha256(data).hexdigest()}"
        )
        assert line in header


def test_a_ledger_that_cannot_be_written_leaves_no_file(inputs, tmp_path, capsys):
    """The ledger refuses a field its readers would misread, here a correction's
    evidence holding '#'. The build fails, naming the record, before it writes
    anything: two files without their ledger would be an output the ledger can't
    describe, and the next build would refuse that --output because they exist."""
    path = tmp_path / "corrections.ndjson"
    path.write_text(correction("Bacillus novus", evidence="see #3"))
    argv = arguments(inputs, tmp_path / "out", "--ltp-corrections", str(path))
    assert main(argv) == 1
    assert "AB000002" in capsys.readouterr().err
    for name in ("primary.tsv", "secondary.tsv", "ledger.tsv.gz"):
        assert not (tmp_path / f"out.{name}").exists()


def test_an_existing_ledger_is_refused(inputs, tmp_path, capsys):
    """A build never overwrites an earlier run's ledger, as it never overwrites its
    files, so a ledger always describes the files beside it."""
    path = tmp_path / "out.ledger.tsv.gz"
    path.write_bytes(b"earlier")
    with pytest.raises(SystemExit) as exit:
        main(arguments(inputs, tmp_path / "out", "--database", ":memory:"))
    assert exit.value.code == 2
    err = capsys.readouterr().err
    assert f"{path} exists: remove it or choose another --output" in err
    assert path.read_bytes() == b"earlier"


def test_a_build_that_violates_an_invariant_writes_no_ledger(conflict, tmp_path):
    """The ledger is written only with the two files, so a build that writes neither
    writes no ledger."""
    assert main(arguments(conflict, tmp_path / "out")) == 1
    assert not (tmp_path / "out.ledger.tsv.gz").exists()


def test_allow_violations_writes_a_ledger_that_says_so(conflict, tmp_path):
    """With --allow-violations the ledger is written with the files, and says they are
    for measuring a build, never for a release."""
    assert main(arguments(conflict, tmp_path / "out", "--allow-violations")) == 0
    header = ledger_header(tmp_path / "out.ledger.tsv.gz")
    assert [line for line in header if line.startswith("# invariants:")] == [
        "# invariants: violated; the output files were written with "
        "--allow-violations, for measuring a build, never for a release"
    ]


def test_build_help_names_the_ledger(capsys):
    """build --help says the build writes the ledger beside the two files."""
    with pytest.raises(SystemExit) as exit:
        main(["build", "--help"])
    assert exit.value.code == 0
    assert "PREFIX.ledger.tsv.gz" in capsys.readouterr().out


# --- check -----------------------------------------------------------------------------


def test_check_exits_0_when_every_invariant_holds(inputs, tmp_path, capsys):
    """The tiny build's files hold every invariant: the report says so for each, on
    stdout."""
    assert main(arguments(inputs, tmp_path / "out")) == 0
    capsys.readouterr()
    assert main(["check", str(tmp_path / "out"), "--tree", inputs["tree"]]) == 0
    assert capsys.readouterr().out == (
        "I1 each label has one parent: holds\n"
        "I2 each id appears once per file: holds\n"
        "I3 every id is a tree tip: holds\n"
        "I4 no gaps between ranks: holds\n"
        "I6 every name is one tax2tree accepts: holds\n"
    )


def test_check_reads_the_files_a_prefix_with_glob_characters_names(
    inputs, tmp_path, capsys
):
    """DuckDB's readers take a glob, so 'out[1].primary.tsv' would read
    'out1.primary.tsv' where one exists. miintax check reads PREFIX's own files: here
    out[1]'s, which hold every invariant, beside out1's, which can't be read."""
    prefix = tmp_path / "out[1]"
    assert main(arguments(inputs, prefix)) == 0
    for name in ("primary", "secondary"):
        (tmp_path / f"out1.{name}.tsv").write_text("decoy\n")
    capsys.readouterr()
    assert main(["check", str(prefix), "--tree", inputs["tree"]]) == 0


def test_check_exits_1_and_reports_each_violation(conflict, tmp_path, capsys):
    """check reads the files themselves, so it finds in the conflicting build's files
    what the build found in its tables. --details writes every violation as a TSV with
    a header, NULL as an empty field."""
    out = tmp_path / "out"
    assert main(arguments(conflict, out, "--allow-violations")) == 0
    capsys.readouterr()
    details = tmp_path / "violations.tsv"
    argv = ["check", str(out), "--tree", conflict["tree"], "--details", str(details)]
    assert main(argv) == 1
    assert capsys.readouterr().out.splitlines()[:3] == [
        "I1 each label has one parent: violated by 1 label (genus 1)",
        "  g__Quasibacillus: f__Bacillaceae (secondary 1); "
        "f__Planococcaceae (secondary 1)",
        "I2 each id appears once per file: holds",
    ]
    assert details.read_text() == (
        "invariant\tfile\tid\tlabel\tdetail\n"
        "I1\t\t\tg__Quasibacillus\t"
        "f__Bacillaceae (secondary 1); f__Planococcaceae (secondary 1)\n"
    )


@pytest.mark.parametrize(
    "secondary, tree, message",
    [
        (None, None, "out.secondary.tsv"),
        ("AB000002\td__Bacteria\n", None, "malformed"),
        (
            "AB000002\td__Bacteria; p__; c__; o__; f__; g__ X; s__\n",
            None,
            "whitespace after its rank prefix",
        ),
        (BUILD_SECONDARY, "missing.nwk", "missing.nwk"),
    ],
    ids=["missing file", "malformed line", "unreadable line", "missing tree"],
)
def test_check_exits_2_when_it_cannot_check(
    inputs, tmp_path, capsys, secondary, tree, message
):
    """2 means the check couldn't be made, as in diff(1): a file or the tree can't be
    read, or a line isn't an output's line. The reason is printed."""
    (tmp_path / "out.primary.tsv").write_text(BUILD_PRIMARY)
    if secondary is not None:
        (tmp_path / "out.secondary.tsv").write_text(secondary)
    tree = str(tmp_path / tree) if tree else inputs["tree"]
    assert main(["check", str(tmp_path / "out"), "--tree", tree]) == 2
    err = capsys.readouterr().err
    assert "miintax: error: " in err
    assert message in err


# --- diff ------------------------------------------------------------------------------

DIFF_COLUMNS = (
    "file\tid\tchange\tsource\trank\told_lineage\tnew_lineage\told_method\told_rank\t"
    "new_method\tnew_rank\tnew_n_alternatives\tnew_matched_gtdb_id"
)


def test_diff_of_two_builds_from_the_same_inputs_exits_0(inputs, tmp_path, capsys):
    """Two builds from the same inputs are identical (I5). The report names each
    side's database, where its provenance came from."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert main(arguments(inputs, a)) == 0
    assert main(arguments(inputs, b)) == 0
    capsys.readouterr()
    assert main(["diff", str(a), str(b)]) == 0
    assert capsys.readouterr().out == (
        f"old: {a} (provenance: {a}.duckdb)\n"
        f"new: {b} (provenance: {b}.duckdb)\n"
        "primary: 4 lines -> 4 lines; identical\n"
        "secondary: 1 line -> 1 line; identical\n"
    )


def test_diff_exits_1_and_reports_the_changes(inputs, conflict, tmp_path, capsys):
    """Between the tiny build, kept without a database, and the conflicting one, two
    LTP records leave the primary file and two arrive, one leaves the secondary file and
    two arrive, and G000000003 gains a class.
    --details writes every change as a TSV with a header."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert main(arguments(inputs, a, "--database", ":memory:")) == 0
    assert main(arguments(conflict, b, "--allow-violations")) == 0
    capsys.readouterr()
    details = tmp_path / "changes.tsv"
    assert main(["diff", str(a), str(b), "--details", str(details)]) == 1
    assert capsys.readouterr().out == (
        f"old: {a} (no provenance)\n"
        f"new: {b} (provenance: {b}.duckdb)\n"
        "primary: 4 lines -> 4 lines; 2 added, 2 removed, 1 changed\n"
        "  changed by rank: class 1\n"
        "secondary: 1 line -> 2 lines; 2 added, 1 removed, 0 changed\n"
    )
    lines = details.read_text().splitlines()
    assert lines[0] == DIFF_COLUMNS
    assert len(lines) == 9
    assert (
        "primary\tG000000003\tchanged\tgtdb\tclass\t"
        "d__Bacteria; p__Bacillota; c__; o__; f__; g__; s__\t"
        "d__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; "
        "f__Planococcaceae; g__Planococcus; s__Planococcus citreus\t\t\t\t\t\t"
    ) in lines


@pytest.mark.parametrize("trouble", ["missing output", "missing database"])
def test_diff_exits_2_when_it_cannot_compare(inputs, tmp_path, capsys, trouble):
    """2 means the outputs couldn't be compared: one is missing, or a database named
    for provenance doesn't exist. The reason is printed."""
    a = tmp_path / "a"
    assert main(arguments(inputs, a, "--database", ":memory:")) == 0
    capsys.readouterr()
    if trouble == "missing output":
        argv, missing = ["diff", str(a), str(tmp_path / "absent")], "absent"
    else:
        missing = str(tmp_path / "nowhere.duckdb")
        argv = ["diff", str(a), str(a), "--old-database", missing]
    assert main(argv) == 2
    err = capsys.readouterr().err
    assert "miintax: error: " in err
    assert missing in err


@pytest.mark.parametrize("command", ["check", "diff"])
def test_an_existing_details_file_is_refused(inputs, tmp_path, capsys, command):
    """--details never overwrites a file: a slip such as naming an output's own TSV
    would destroy it. Like an existing output for build, it is a usage error, and the
    file is left as it was."""
    out = tmp_path / "out"
    assert main(arguments(inputs, out, "--database", ":memory:")) == 0
    capsys.readouterr()
    details = tmp_path / "out.primary.tsv"
    if command == "check":
        argv = ["check", str(out), "--tree", inputs["tree"]]
    else:
        argv = ["diff", str(out), str(out)]
    with pytest.raises(SystemExit) as exit:
        main([*argv, "--details", str(details)])
    assert exit.value.code == 2
    err = capsys.readouterr().err
    assert f"{details} exists: remove it or choose another --details" in err
    assert details.read_bytes() == BUILD_PRIMARY.encode()


def test_help_lists_the_commands(capsys):
    """miintax --help exits 0 and lists build, check and diff."""
    with pytest.raises(SystemExit) as exit:
        main(["--help"])
    assert exit.value.code == 0
    out = capsys.readouterr().out
    for command in ("build", "check", "diff"):
        assert command in out


def test_build_help_lists_allow_violations(capsys):
    """build --help lists --allow-violations, which writes the files of a build that
    violates an invariant."""
    with pytest.raises(SystemExit) as exit:
        main(["build", "--help"])
    assert exit.value.code == 0
    assert "--allow-violations" in capsys.readouterr().out


def test_build_help_lists_the_options(capsys):
    """build --help exits 0 and lists every option."""
    with pytest.raises(SystemExit) as exit:
        main(["build", "--help"])
    assert exit.value.code == 0
    out = capsys.readouterr().out
    for option in (
        "--gtdb-metadata",
        "--gtdb-release",
        "--ltp",
        "--ltp-release",
        "--ltp-corrections",
        "--taxdump",
        "--tree",
        "--output",
        "--database",
        "--miint-extension",
    ):
        assert option in out


def test_gtdb_qc_failed_is_no_longer_an_option(inputs, tmp_path, capsys):
    """miintax no longer reads GTDB's qc_failed file: GTDB failed those genomes' QC and
    no longer classifies them. An old command that names it is a usage error, so it
    isn't silently built without it."""
    argv = arguments(inputs, tmp_path / "out", "--gtdb-qc-failed", "qc_failed_r232.tsv")
    with pytest.raises(SystemExit) as exit:
        main(argv)
    assert exit.value.code == 2
    assert "--gtdb-qc-failed" in capsys.readouterr().err
    assert not (tmp_path / "out.duckdb").exists()


def test_the_module_runs_as_a_script():
    """python -m miintax.cli runs the command line, as the miintax script does."""
    done = subprocess.run(
        [sys.executable, "-m", "miintax.cli", "build", "--help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert "--gtdb-metadata" in done.stdout
