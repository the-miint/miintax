"""Connect to DuckDB with duckdb-miint loaded.

miint is a DuckDB extension, not a Python package, so pyproject.toml can't require it.
It is required here instead: every connection comes from connect(), which loads miint,
checks it has every function miintax calls, and otherwise raises, saying why.
"""

import os
import re

import duckdb

from miintax.sql import literal

# Where miint's builds are published. miint isn't in DuckDB's community repository.
MIINT_REPOSITORY = "https://ftp.microbio.me/pub/miint"

# Every miint function miintax calls, sorted. A miint without one of them fails in
# connect(), naming it, instead of inside a query later.
MIINT_FUNCTIONS = (
    "read_gtdb_metadata",
    "read_gtdb_qc_failed",
    "read_ncbi_taxdump",
    "read_ncbi_taxdump_names",
    "read_newick",
    "tree_ancestors",
    "tree_nearest_tip",
)

# DuckDB's whole message when the version stamp is the only metadata mismatch. DuckDB
# adds any other mismatch (platform, C API) after this sentence, and the full-match
# rejects such a message (src/main/extension.cpp, GetInvalidMetadataError).
_VERSION_ONLY_MISMATCH = re.compile(
    r"(?:Invalid Input Error: )?Failed to load '.*', The file was built specifically "
    r"for DuckDB version '([^']+)' and can only be loaded with that version of DuckDB\. "
    r"\(this version of DuckDB is '[^']+'\)",
    re.DOTALL,
)


class MiintUnavailable(Exception):
    """miint could not be installed or loaded, or lacks a function miintax calls. A
    local build that doesn't exist raises FileNotFoundError instead."""


class ExtensionVersionMismatch(MiintUnavailable):
    """miint was built for a different DuckDB than the installed duckdb package."""


def repository():
    """The repository miint is installed from: $MIINT_REPOSITORY if set, else
    MIINT_REPOSITORY."""
    return os.environ.get("MIINT_REPOSITORY") or MIINT_REPOSITORY


def parse_build_stamp(message):
    """Return the DuckDB version an extension was built for, if DuckDB's load error
    reports that version mismatch and nothing else. Otherwise return None.

    Retrying with allow_extensions_metadata_mismatch bypasses every metadata check,
    so only a version-only mismatch may be retried."""
    match = _VERSION_ONLY_MISMATCH.fullmatch(message)
    return match.group(1) if match else None


def require_matching_build(stamp, source_id):
    """Raise unless an extension stamped `stamp` was built from the same DuckDB commit
    (`source_id`) as the installed duckdb package."""
    if stamp != source_id:
        raise ExtensionVersionMismatch(
            f"miint was built for DuckDB {stamp}, but the installed duckdb is "
            f"{source_id}; rebuild miint or install the matching duckdb"
        )


def require_functions(con, source=None):
    """Raise MiintUnavailable unless every function in MIINT_FUNCTIONS resolves on
    `con`, naming those that don't. `source` says where the miint on `con` came from.

    Only names are checked. A miint whose function takes other arguments, or returns
    other columns, passes here and fails in the query."""
    missing = con.execute(
        """SELECT name FROM (SELECT unnest(?::VARCHAR[]) AS name)
        WHERE name NOT IN (SELECT function_name FROM duckdb_functions())
        ORDER BY name""",
        [list(MIINT_FUNCTIONS)],
    ).fetchall()
    if missing:
        names = ", ".join(name for (name,) in missing)
        origin = f" from {source}" if source else ""
        raise _unavailable(f"miint{origin} lacks functions miintax calls: {names}")


def connect(database=":memory:", extension=None):
    """Open `database` with miint loaded, and check that it has every function
    miintax calls.

    miint is a local build if `extension`, or else $MIINT_EXTENSION, names one: the
    way to work on miint itself. Otherwise it is installed from repository(). INSTALL
    downloads miint into DuckDB's extension cache (~/.duckdb/extensions) the first
    time, and does nothing after that.

    A local build is stamped with DuckDB's commit hash instead of its version tag, so
    DuckDB refuses it. If that hash is the commit the installed duckdb was built from,
    the build is the same DuckDB, and the load is retried with metadata mismatches
    allowed. Any other hash raises ExtensionVersionMismatch.
    """
    if extension == "":
        raise ValueError(
            "extension='' names no file: pass a path, or None to use MIINT_EXTENSION "
            "or the repository"
        )
    extension = extension or os.environ.get("MIINT_EXTENSION")
    if extension:
        source = os.path.expanduser(extension)
        con = _load_local(database, source)
    else:
        source = repository()
        con = _install(database, source)
    try:
        require_functions(con, source)
    except BaseException:
        con.close()
        raise
    return con


# miint's published builds are unsigned, and DuckDB refuses an unsigned extension
# unless this is on. Remove it once miint is signed.
_CONFIG = {"allow_unsigned_extensions": "true"}


def _load_local(database, extension):
    """Connect and load the miint build at `extension`, retrying a build stamped with
    the installed duckdb's own commit."""
    if not os.path.isfile(extension):
        raise FileNotFoundError(f"miint extension not found: {extension}")
    load = "LOAD " + literal(extension)
    try:
        try:
            return _open(database, _CONFIG, load)
        except duckdb.Error as error:
            stamp = parse_build_stamp(str(error))
            if stamp is None:
                raise
            require_matching_build(stamp, _duckdb_source_id())
        mismatch = {**_CONFIG, "allow_extensions_metadata_mismatch": "true"}
        return _open(database, mismatch, load)
    except duckdb.Error as error:
        raise _unavailable(
            f"miint could not be loaded from {extension}: {error}"
        ) from error


def _install(database, repository):
    """Connect, install miint from `repository` and load it.

    INSTALL fails when the cached miint came from another repository, or is damaged,
    so any failure is retried once as FORCE INSTALL, which replaces it. If the retry
    fails too, both errors are reported: the first is often the one to fix."""
    install = f"INSTALL miint FROM {literal(repository)}"
    try:
        return _open(database, _CONFIG, install, "LOAD miint")
    except duckdb.Error as error:
        first = error
    try:
        return _open(database, _CONFIG, f"FORCE {install}", "LOAD miint")
    except duckdb.Error as error:
        problem = f"miint could not be installed from {repository}: {first}"
        if str(error) != str(first):
            problem += f"\nRetried with FORCE INSTALL: {error}"
        raise _unavailable(problem) from error


def _open(database, config, *statements):
    """Connect and run `statements`. If one fails, close the connection, so a
    database file isn't left locked while the caller handles the error."""
    con = duckdb.connect(database, config=config)
    try:
        for statement in statements:
            con.execute(statement)
    except BaseException:
        con.close()
        raise
    return con


def _unavailable(problem):
    """A MiintUnavailable stating `problem`, the DuckDB build miint must match, and
    how to choose another miint."""
    version, platform = _duckdb_build()
    return MiintUnavailable(
        f"{problem}\n"
        f"miintax needs a miint built for DuckDB {version} on {platform}. "
        "MIINT_EXTENSION loads a local build. Without it, miint is installed from "
        f"MIINT_REPOSITORY, by default {MIINT_REPOSITORY}, and cached in "
        "~/.duckdb/extensions; UPDATE EXTENSIONS (miint) replaces the cached build "
        "with the repository's current one."
    )


def _duckdb_build():
    """The installed DuckDB's version and platform. A repository holds one miint
    build for each pair."""
    with duckdb.connect() as con:
        return con.execute(
            "SELECT library_version, platform FROM pragma_version(), pragma_platform()"
        ).fetchone()


def _duckdb_source_id():
    """The DuckDB commit the installed duckdb package was built from. A short-lived
    connection is used, so DuckDB's process-wide default connection is never
    created."""
    with duckdb.connect() as con:
        return con.execute("SELECT source_id FROM pragma_version()").fetchone()[0]
