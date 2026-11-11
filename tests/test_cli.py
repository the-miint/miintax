"""miintax build, the command line: it takes one GTDB source, one LTP source, a taxdump
and the tree, writes <prefix>.primary.tsv and <prefix>.secondary.tsv, and keeps the
database with every stage. A wrong invocation exits 2 before anything is created; a
failure during the build exits 1 with the reason."""

import subprocess
import sys

import duckdb
import pytest
from input_files import BUILD_PRIMARY, BUILD_SECONDARY, write_build_inputs

import miintax.cli
from miintax.cli import main


def arguments(inputs, output, *extra):
    """The build command for build() keyword arguments inputs, writing to output."""
    argv = ["build"]
    for path in inputs.get("gtdb_metadata", ()):
        argv += ["--gtdb-metadata", path]
    for option, key in (
        ("--gtdb-qc-failed", "gtdb_qc_failed"),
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
            {"gtdb_metadata": (), "gtdb_qc_failed": None},
            [],
            "give exactly one of --gtdb-metadata and --gtdb-release",
        ),
        ({}, ["--gtdb-release", "232"], "exactly one of --gtdb-metadata and"),
        (
            {"gtdb_metadata": ()},
            ["--gtdb-release", "232"],
            "--gtdb-qc-failed needs --gtdb-metadata",
        ),
        ({"ltp": None}, [], "give exactly one of --ltp and --ltp-release"),
        ({}, ["--ltp-release", "LTP_10_2024"], "exactly one of --ltp and"),
        ({"tree": None}, [], "--tree"),
    ],
)
def test_an_invocation_without_one_source_of_each_exits_2(
    inputs, tmp_path, capsys, change, extra, message
):
    """Exactly one GTDB source and one LTP source, qc_failed only with GTDB's files,
    and a tree. Anything else is a usage error, reported before any input is read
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


def test_build_help_lists_the_options(capsys):
    """build --help exits 0 and lists every option."""
    with pytest.raises(SystemExit) as exit:
        main(["build", "--help"])
    assert exit.value.code == 0
    out = capsys.readouterr().out
    for option in (
        "--gtdb-metadata",
        "--gtdb-qc-failed",
        "--gtdb-release",
        "--ltp",
        "--ltp-release",
        "--taxdump",
        "--tree",
        "--output",
        "--database",
        "--miint-extension",
    ):
        assert option in out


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
