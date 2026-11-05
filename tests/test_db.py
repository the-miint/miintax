"""Loading miint through miintax.db.connect (DESIGN.md §4.2)."""

import re

import pytest

from miintax.db import (
    ExtensionVersionMismatch,
    connect,
    parse_build_stamp,
    require_matching_build,
)

# The exact text DuckDB 2.0.0 raises when an extension's build stamp differs from
# DuckDB's own version string. A local miint build is stamped with DuckDB's commit
# hash rather than its release tag, so this is what loading one produces.
STAMP_ERROR = (
    "Invalid Input Error: Failed to load '/x/miint.duckdb_extension', The file was "
    "built specifically for DuckDB version 'd54cbbe3df' and can only be loaded with "
    "that version of DuckDB. (this version of DuckDB is 'v2.0.0')"
)


def test_parse_build_stamp_reads_the_version_duckdb_reports():
    """connect() decides whether a local build is safe to load from this stamp."""
    assert parse_build_stamp(STAMP_ERROR) == "d54cbbe3df"


def test_parse_build_stamp_ignores_other_errors():
    """Any other load failure must reach the caller unchanged, not be mistaken for a
    stamp mismatch."""
    assert parse_build_stamp("IO Error: Extension '/x' could not be loaded") is None


def test_parse_build_stamp_refuses_a_platform_mismatch_too():
    """DuckDB adds a platform mismatch onto the version message, and the retry setting
    (allow_extensions_metadata_mismatch) bypasses every metadata check. Only a
    version-only mismatch may be retried. Otherwise a same-commit build for the wrong
    platform would be loaded."""
    both = (
        STAMP_ERROR + " Also, the file was built for the platform 'osx_amd64', but we "
        "can only load extensions built for platform 'osx_arm64'."
    )
    assert parse_build_stamp(both) is None


def test_matching_build_is_accepted():
    """A build stamped with the commit the duckdb package was built from is the same
    DuckDB, so loading it is safe."""
    require_matching_build("d54cbbe3df", "d54cbbe3df")


def test_mismatched_build_is_refused_naming_both_versions():
    """A build for a different DuckDB commit may be binary-incompatible. Refuse it,
    and say which two versions disagree so the fix (rebuild or reinstall) is obvious."""
    with pytest.raises(ExtensionVersionMismatch, match="abc1234567.*d54cbbe3df"):
        require_matching_build("abc1234567", "d54cbbe3df")


def test_connect_names_a_missing_extension_path(tmp_path):
    """A wrong path must say which path is wrong, rather than fail inside DuckDB."""
    missing = tmp_path / "nope.duckdb_extension"
    with pytest.raises(FileNotFoundError, match=re.escape(str(missing))):
        connect(extension=str(missing))


def test_connect_reads_the_extension_path_from_the_environment(tmp_path, monkeypatch):
    """When no path is passed, the CLI and the tests find miint through
    MIINT_EXTENSION."""
    missing = tmp_path / "from-env.duckdb_extension"
    monkeypatch.setenv("MIINT_EXTENSION", str(missing))
    with pytest.raises(FileNotFoundError, match=re.escape(str(missing))):
        connect()


def test_connect_requires_an_extension(monkeypatch):
    """With no path and no MIINT_EXTENSION, say how to provide one. Failing later
    inside os or DuckDB would not say that."""
    monkeypatch.delenv("MIINT_EXTENSION", raising=False)
    with pytest.raises(ValueError, match="MIINT_EXTENSION"):
        connect()


def test_connect_rejects_an_empty_extension_path(tmp_path, monkeypatch):
    """An explicitly empty path is a caller error. Silently loading whatever
    MIINT_EXTENSION points at instead would hide it."""
    monkeypatch.setenv("MIINT_EXTENSION", str(tmp_path / "from-env.duckdb_extension"))
    with pytest.raises(ValueError, match="MIINT_EXTENSION"):
        connect(extension="")


def test_connect_expands_a_home_relative_path(tmp_path, monkeypatch):
    """MIINT_EXTENSION written with a literal ~ (quoted in a shell, or set in a .env
    file or IDE config) must resolve to the home directory, not to a directory named
    '~'."""
    monkeypatch.setenv("HOME", str(tmp_path))
    expanded = tmp_path / "nope.duckdb_extension"
    with pytest.raises(FileNotFoundError, match=re.escape(str(expanded))):
        connect(extension="~/nope.duckdb_extension")


@pytest.mark.miint
def test_connect_loads_miint_table_functions(miint_extension, tmp_path):
    """miintax reads trees with miint's read_newick. With a local build, loading also
    goes through the build-stamp check from start to finish."""
    tree = tmp_path / "t.nwk"
    tree.write_text("((A:1,B:2)C:3,D:4)root;")
    with connect(extension=miint_extension) as con:
        count = con.execute("SELECT count(*) FROM read_newick(?)", [str(tree)])
        assert count.fetchone()[0] == 5
