"""Loading miint through miintax.db.connect."""

import re
from pathlib import Path

import duckdb
import pytest

import miintax.db as db
from miintax.db import (
    ExtensionVersionMismatch,
    MiintUnavailable,
    connect,
    extension_directory,
    needs_reinstall,
    parse_build_stamp,
    release,
    repository,
    require_functions,
    require_matching_build,
    require_release,
)
from miintax.sql import literal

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


def duckdb_build():
    """The installed DuckDB's version and platform, as DuckDB reports them. A
    repository holds one miint build for each pair."""
    with duckdb.connect() as plain:
        return plain.execute(
            "SELECT library_version, platform FROM pragma_version(), pragma_platform()"
        ).fetchone()


@pytest.fixture
def empty_repository(tmp_path, monkeypatch):
    """MIINT_EXTENSION unset and MIINT_REPOSITORY pointed at an empty directory, so
    connect() installs from a repository without a build, and no network is used.
    HOME and miintax's extension directory point at empty directories too, so the
    user's caches are neither read nor changed."""
    repository = tmp_path / "repository"
    repository.mkdir()
    (tmp_path / "home").mkdir()
    monkeypatch.delenv("MIINT_EXTENSION", raising=False)
    monkeypatch.setenv("MIINT_REPOSITORY", str(repository))
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("MIINT_EXTENSION_DIRECTORY", str(tmp_path / "extensions"))
    return repository


def test_the_repository_defaults_to_miints_tagged_releases(monkeypatch):
    """miint's release builds are published, unsigned, under ftp.microbio.me's
    tagged/; the builds beside it follow every merge. DuckDB's community repository
    served a miint without the functions miintax calls (2026-11-18), so it isn't
    used yet."""
    monkeypatch.delenv("MIINT_REPOSITORY", raising=False)
    assert repository() == "https://ftp.microbio.me/pub/miint/tagged"


def test_miint_repository_overrides_the_default(monkeypatch):
    """The repository can move, or be a local mirror, without a code change."""
    monkeypatch.setenv("MIINT_REPOSITORY", "/srv/miint")
    assert repository() == "/srv/miint"


def test_connect_installs_from_the_repository_without_a_local_build(empty_repository):
    """With no local build, miint is installed from the repository. One without a
    build for this DuckDB fails naming the repository, the DuckDB version and platform
    it needs a build for, and the variables that choose another source."""
    with pytest.raises(MiintUnavailable) as raised:
        connect()
    message = str(raised.value)
    for part in (str(empty_repository), *duckdb_build()):
        assert part in message
    assert "MIINT_REPOSITORY" in message and "MIINT_EXTENSION" in message


def test_an_empty_miint_extension_counts_as_unset(empty_repository, monkeypatch):
    """MIINT_EXTENSION= is how a shell line unsets it for one command, so miint comes
    from the repository rather than failing on an empty path."""
    monkeypatch.setenv("MIINT_EXTENSION", "")
    with pytest.raises(MiintUnavailable, match=re.escape(str(empty_repository))):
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


def test_connect_loads_miint_table_functions(con, tmp_path):
    """miintax reads trees with miint's read_newick. With a local build, loading also
    goes through the build-stamp check from start to finish."""
    tree = tmp_path / "t.nwk"
    tree.write_text("((A:1,B:2)C:3,D:4)root;")
    count = con.execute("SELECT count(*) FROM read_newick(?)", [str(tree)])
    assert count.fetchone()[0] == 5


def test_a_file_that_is_not_a_miint_build_fails_naming_it(tmp_path, monkeypatch):
    """A local build that DuckDB can't load fails naming the file, the DuckDB version
    and platform it must be built for, and the variable that chose it."""
    path = tmp_path / "miint.duckdb_extension"
    path.write_bytes(b"not an extension")
    monkeypatch.setenv("MIINT_EXTENSION", str(path))
    with pytest.raises(MiintUnavailable) as raised:
        connect()
    message = str(raised.value)
    for part in (str(path), *duckdb_build()):
        assert part in message
    assert "MIINT_EXTENSION" in message


def test_the_capability_check_names_each_missing_function():
    """A miint without a function miintax calls must fail when connecting, naming
    what's missing, rather than later inside a query. Here a plain DuckDB connection
    has read_newick, as a macro, and lacks the other two."""
    with duckdb.connect() as plain:
        plain.execute("CREATE MACRO read_newick(path) AS TABLE SELECT path")
        with pytest.raises(MiintUnavailable) as raised:
            require_functions(plain)
    message = str(raised.value)
    assert "read_ncbi_taxdump, read_ncbi_taxdump_names" in message
    assert "read_newick" not in message


def test_connect_checks_for_every_function_miintax_calls(monkeypatch):
    """connect() runs the capability check on the miint it loads."""
    absent = "no_such_miint_function"
    monkeypatch.setattr(db, "MIINT_FUNCTIONS", (*db.MIINT_FUNCTIONS, absent))
    with pytest.raises(MiintUnavailable, match=absent):
        connect()


def test_connect_allows_unsigned_extensions(con):
    """miint's published builds are unsigned, and DuckDB refuses an unsigned extension
    unless this is on. It goes once miint is signed."""
    setting = "SELECT current_setting('allow_unsigned_extensions')"
    assert con.execute(setting).fetchone()[0] is True


def test_a_failed_retry_reports_both_install_errors(empty_repository, monkeypatch):
    """When INSTALL fails and the FORCE INSTALL retry fails for another reason (the
    machine is offline, say), both reasons are reported. The first is often the one
    to fix."""
    errors = iter([duckdb.IOException("first failure"), duckdb.IOException("retry")])

    def failing_open(database, config, *statements):
        raise next(errors)

    monkeypatch.setattr(db, "_open", failing_open)
    with pytest.raises(MiintUnavailable) as raised:
        connect()
    assert "first failure" in str(raised.value) and "retry" in str(raised.value)


def test_a_build_for_another_duckdb_is_a_miint_failure():
    """A caller catches MiintUnavailable for every way miint fails to load, and a build
    for another DuckDB commit is one of them."""
    with pytest.raises(MiintUnavailable):
        require_matching_build("abc1234567", "d54cbbe3df")


def test_miint_functions_lists_the_miint_functions_miintax_calls(con):
    """The capability check is only as good as its list. The functions miint adds to
    DuckDB that miintax's code calls are exactly MIINT_FUNCTIONS."""
    query = "SELECT DISTINCT function_name FROM duckdb_functions()"
    with duckdb.connect() as plain:
        duckdb_own = {name for (name,) in plain.execute(query).fetchall()}
    miint_adds = {name for (name,) in con.execute(query).fetchall()} - duckdb_own
    source = "\n".join(p.read_text() for p in Path(db.__file__).parent.glob("*.py"))
    called = {n for n in miint_adds if re.search(rf"\b{re.escape(n)}\s*\(", source)}
    assert called == set(db.MIINT_FUNCTIONS)


# --- the miint release ------------------------------------------------------------------


@pytest.mark.parametrize(
    "older, newer",
    [
        ("v1.0.0", "v1.1.0"),
        ("v1.1.0", "v1.1.1"),
        ("v1.9.0", "v1.10.0"),
        ("v1.2.0-rc.1", "v1.2.0"),
        ("v1.2.0-rc.2", "v1.2.0-rc.10"),
    ],
)
def test_releases_are_ordered_by_their_numbers(older, newer):
    """miint's releases are tagged vX.Y.Z, each preceded by vX.Y.Z-rc.N candidates on
    the same commit; a number compares as a number, not as text."""
    assert release(older) < release(newer)


@pytest.mark.parametrize("version", ["5fbea2ab2b", "1.1.0", "v1.1", "v1.1.0-beta", ""])
def test_a_version_that_isnt_a_release_tag_is_not_a_release(version):
    """A build of an untagged commit reports the commit's hash; only a release tag
    says which functions a miint has."""
    assert release(version) is None


def test_the_minimum_is_the_first_release_with_taxonomy_violations():
    """The invariants I1, I2, I4 and I6 are miint's taxonomy_violations, first
    released in v1.2.0: an older miint can't check a build."""
    assert db.MIINT_MINIMUM == "v1.2.0"


def test_the_minimum_release_and_newer_are_accepted():
    """miintax needs the functions of its minimum release; later ones keep them."""
    require_release(db.MIINT_MINIMUM, "https://example.org/miint")
    require_release("v99.0.0", "https://example.org/miint")


def test_a_release_older_than_the_minimum_is_refused_naming_both():
    """An older miint lacks functions miintax calls or gives other lineages. The error
    names the version found, the minimum and where it came from."""
    with pytest.raises(MiintUnavailable) as raised:
        require_release("v1.0.0", "https://example.org/miint")
    message = str(raised.value)
    for part in ("v1.0.0", db.MIINT_MINIMUM, "https://example.org/miint"):
        assert part in message


def test_a_repositorys_miint_must_report_a_release():
    """A repository's build that reports a commit hash is no release, and can't be
    compared with the minimum: DuckDB's community repository served one on
    2026-11-18 that lacked seven functions miintax calls."""
    with pytest.raises(MiintUnavailable, match="5fbea2ab2b"):
        require_release("5fbea2ab2b", "https://example.org/miint")


def test_a_local_build_may_report_a_commit_hash():
    """A build of miint's source is how miint is worked on, and reports its commit;
    the capability check still applies to it."""
    require_release("5fbea2ab2b", "/x/miint.duckdb_extension", local=True)


def test_a_local_build_of_an_older_release_is_refused():
    """A local build that reports a release is held to the minimum like any other."""
    with pytest.raises(MiintUnavailable, match="v1.0.0"):
        require_release("v1.0.0", "/x/miint.duckdb_extension", local=True)


@pytest.mark.parametrize(
    "version, expected",
    [("v1.0.0", True), ("5fbea2ab2b", True), (None, True), ("v99.0.0", False)],
)
def test_an_installed_miint_older_than_the_minimum_needs_reinstalling(
    version, expected
):
    """INSTALL never replaces an installed extension, so a miint that isn't a release
    as recent as the minimum must be installed again from the repository."""
    assert needs_reinstall(version) is expected
    assert needs_reinstall(db.MIINT_MINIMUM) is False


def test_an_older_installed_miint_is_replaced_with_force_install(
    empty_repository, monkeypatch
):
    """A repository serves only its latest release, so an older miint left in the
    extension directory is replaced once with FORCE INSTALL. Here the repository has
    no build, so the replacement fails, and the error says why it was tried."""

    def plain_open(database, config, *statements):
        return duckdb.connect()

    monkeypatch.setattr(db, "_open", plain_open)
    monkeypatch.setattr(db, "installed_version", lambda con: "v1.0.0")
    with pytest.raises(MiintUnavailable) as raised:
        connect()
    message = str(raised.value)
    for part in ("v1.0.0", db.MIINT_MINIMUM, "FORCE INSTALL", str(empty_repository)):
        assert part in message


def test_an_older_installed_miint_is_replaced_from_the_same_repository(
    empty_repository, monkeypatch
):
    """INSTALL does nothing while miint is installed, whatever its version, so only
    FORCE INSTALL replaces an older one. connect() sends it once, to the repository
    INSTALL used, and then loads miint."""
    statements = []

    class Recorder:
        """Stands in for a connection, recording each statement it is given."""

        def execute(self, statement):
            statements.append(statement)
            return self

        def close(self):
            pass

    def recorded(database, config, *sql):
        statements.extend(sql)
        return Recorder()

    monkeypatch.setattr(db, "_open", recorded)
    monkeypatch.setattr(db, "installed_version", lambda con: "v1.0.0")
    # The stand-in still reports v1.0.0 after the replacement, so the release check
    # refuses it.
    with pytest.raises(MiintUnavailable, match="v1.0.0"):
        connect()
    install = f"INSTALL miint FROM {literal(str(empty_repository))}"
    assert statements == [install, f"FORCE {install}", "LOAD miint"]


def recorded_install(monkeypatch, failed_loads):
    """Stand connect() on connections that record every statement and fail the first
    failed_loads LOADs, as a damaged extension file does; return the statements."""
    statements = []
    left = [failed_loads]

    class Recorder:
        def execute(self, statement):
            statements.append(statement)
            if statement == "LOAD miint" and left[0]:
                left[0] -= 1
                raise duckdb.IOException("not a DuckDB extension")
            return self

        def close(self):
            pass

    def recorded(database, config, *sql):
        connection = Recorder()
        for statement in sql:
            connection.execute(statement)
        return connection

    monkeypatch.setattr(db, "_open", recorded)
    monkeypatch.setattr(db, "installed_version", lambda con: "v99.0.0")
    monkeypatch.setattr(db, "require_functions", lambda con, source=None: None)
    return statements


def test_a_miint_that_wont_load_is_installed_again(empty_repository, monkeypatch):
    """INSTALL does nothing while a file is there, so a damaged miint, from an
    interrupted download, is replaced with FORCE INSTALL and loaded again."""
    statements = recorded_install(monkeypatch, failed_loads=1)
    connect()
    install = f"INSTALL miint FROM {literal(str(empty_repository))}"
    assert statements == [install, "LOAD miint", f"FORCE {install}", "LOAD miint"]


def test_a_miint_that_still_wont_load_is_a_miint_failure(empty_repository, monkeypatch):
    """If the reinstalled miint won't load either, connect() raises MiintUnavailable,
    with both errors and how to choose another miint, not DuckDB's bare error."""
    recorded_install(monkeypatch, failed_loads=2)
    with pytest.raises(MiintUnavailable) as raised:
        connect()
    message = str(raised.value)
    assert message.count("not a DuckDB extension") == 2
    assert "MIINT_EXTENSION" in message


def test_connect_checks_the_release_it_loads(monkeypatch):
    """connect() holds the miint it loads to the minimum release."""

    def refuse(version, source, local=False):
        raise MiintUnavailable(f"checked {version}")

    monkeypatch.setattr(db, "require_release", refuse)
    with pytest.raises(MiintUnavailable, match="checked"):
        connect()


# --- miintax's extension directory -------------------------------------------------------


def test_miint_lives_in_miintaxs_own_extension_directory(monkeypatch, tmp_path):
    """Installing miint from one repository fails while DuckDB's extension directory
    holds miint from another, and micov installs it from microbio.me's latest builds
    into the shared ~/.duckdb. So miintax keeps its own, in its cache directory."""
    monkeypatch.delenv("MIINT_EXTENSION_DIRECTORY", raising=False)
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    assert extension_directory() == str(tmp_path / "miintax" / "duckdb-extensions")


def test_without_xdg_cache_home_the_extension_directory_is_under_home(
    monkeypatch, tmp_path
):
    """As for the release cache, ~/.cache stands in for XDG_CACHE_HOME."""
    monkeypatch.delenv("MIINT_EXTENSION_DIRECTORY", raising=False)
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    expected = tmp_path / ".cache" / "miintax" / "duckdb-extensions"
    assert extension_directory() == str(expected)


def test_miint_extension_directory_overrides_it(monkeypatch, tmp_path):
    """The directory can be moved without a code change. It doesn't follow
    MIINTAX_CACHE_DIR, which tests point at temporary directories: miint would be
    downloaded again for each."""
    monkeypatch.setenv("MIINT_EXTENSION_DIRECTORY", str(tmp_path / "x"))
    monkeypatch.setenv("MIINTAX_CACHE_DIR", str(tmp_path / "y"))
    assert extension_directory() == str(tmp_path / "x")


def test_connect_uses_the_extension_directory(con):
    """Every connection installs and finds extensions there, miint and the ones DuckDB
    loads itself (httpfs, encodings)."""
    setting = "SELECT current_setting('extension_directory')"
    assert con.execute(setting).fetchone()[0] == extension_directory()
