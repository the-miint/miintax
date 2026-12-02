"""Connect to DuckDB with duckdb-miint loaded.

miint is a DuckDB extension, not a Python package, so pyproject.toml can't require it.
It is required here instead: every connection comes from connect(), which loads miint,
checks it has every function miintax calls, and otherwise raises, saying why.
"""

import math
import os
import re

import duckdb

from miintax.sql import literal

# Where miint's release builds are published, unsigned. DuckDB's community repository
# is signed, but on 2026-11-18 it served a miint without the functions miintax calls.
MIINT_REPOSITORY = "https://ftp.microbio.me/pub/miint/tagged"

# The oldest miint release miintax runs with: the first with every function it calls.
MIINT_MINIMUM = "v1.2.0"

# A release tag: vX.Y.Z, or vX.Y.Z-rc.N for a candidate.
_RELEASE = re.compile(r"v(\d+)\.(\d+)\.(\d+)(?:-rc\.(\d+))?")

# Every miint function miintax calls, sorted. A miint without one of them fails in
# connect(), naming it, instead of inside a query later.
MIINT_FUNCTIONS = (
    "gtdb_label",
    "gtdb_species_label",
    "lineage_rank",
    "parse_lineage",
    "read_gtdb_metadata",
    "read_ncbi_taxdump",
    "read_ncbi_taxdump_names",
    "read_newick",
    "taxonomy_violations",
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


def extension_directory():
    """Where miintax's connections install and find extensions:
    $MIINT_EXTENSION_DIRECTORY if set, else miintax's own directory in the user's
    cache. Not DuckDB's shared ~/.duckdb, where another project's miint, installed from
    another repository, would make each INSTALL fail."""
    configured = os.environ.get("MIINT_EXTENSION_DIRECTORY")
    if configured:
        return os.path.expanduser(configured)
    cache = os.environ.get("XDG_CACHE_HOME") or os.path.join(
        os.path.expanduser("~"), ".cache"
    )
    return os.path.join(cache, "miintax", "duckdb-extensions")


def release(version):
    """(major, minor, patch, candidate) of a release tag, ordered as the releases
    are, a candidate before its release; None for anything else, such as the commit
    hash a build of an untagged commit reports."""
    match = _RELEASE.fullmatch(version or "")
    if match is None:
        return None
    major, minor, patch, candidate = match.groups()
    return (
        int(major),
        int(minor),
        int(patch),
        math.inf if candidate is None else int(candidate),
    )


def needs_reinstall(version):
    """Whether an installed miint reporting `version` must be installed again: it
    isn't a release as recent as MIINT_MINIMUM."""
    found = release(version)
    return found is None or found < release(MIINT_MINIMUM)


def require_release(version, source, local=False):
    """Raise MiintUnavailable unless the miint from `source` reporting `version` is a
    release no older than MIINT_MINIMUM. A local build may report a commit hash."""
    found = release(version)
    if found is None and local:
        return
    if found is None:
        raise _unavailable(
            f"miint from {source} reports {version}, not a release; miintax needs "
            f"miint {MIINT_MINIMUM} or later"
        )
    if found < release(MIINT_MINIMUM):
        raise _unavailable(
            f"miint from {source} is {version}; miintax needs miint {MIINT_MINIMUM} "
            "or later"
        )


def installed_version(con):
    """The version the miint installed or loaded on `con` reports, or None."""
    row = con.execute(
        "SELECT extension_version FROM duckdb_extensions() "
        "WHERE extension_name = 'miint' AND (installed OR loaded)"
    ).fetchone()
    return row[0] if row else None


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
    way to work on miint itself. Otherwise it is installed from repository() into
    extension_directory() the first time, and again when the installed miint is older
    than MIINT_MINIMUM. Either way it must be a release no older than MIINT_MINIMUM; a
    local build may report a commit hash instead.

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
    local = bool(extension)
    if local:
        source = os.path.expanduser(extension)
        con = _load_local(database, source)
    else:
        source = repository()
        con = _install(database, source)
    try:
        require_release(installed_version(con), source, local=local)
        require_functions(con, source)
    except BaseException:
        con.close()
        raise
    return con


def _config():
    """Every connection's settings: miintax's extension directory, and unsigned
    extensions allowed, since miint's builds at microbio.me are unsigned. The latter
    goes once miint is installed from DuckDB's community repository."""
    return {
        "allow_unsigned_extensions": "true",
        "extension_directory": extension_directory(),
    }


def _load_local(database, extension):
    """Connect and load the miint build at `extension`, retrying a build stamped with
    the installed duckdb's own commit."""
    if not os.path.isfile(extension):
        raise FileNotFoundError(f"miint extension not found: {extension}")
    load = "LOAD " + literal(extension)
    config = _config()
    try:
        try:
            return _open(database, config, load)
        except duckdb.Error as error:
            stamp = parse_build_stamp(str(error))
            if stamp is None:
                raise
            require_matching_build(stamp, _duckdb_source_id())
        mismatch = {**config, "allow_extensions_metadata_mismatch": "true"}
        return _open(database, mismatch, load)
    except duckdb.Error as error:
        raise _unavailable(
            f"miint could not be loaded from {extension}: {error}"
        ) from error


def _install(database, repository):
    """Connect, install miint from `repository` and load it.

    INSTALL does nothing when miint is installed, so an installed miint older than
    MIINT_MINIMUM is replaced with FORCE INSTALL: a repository serves only its latest
    build. For the same reason, a miint that won't load, as an interrupted download
    leaves it, is replaced with FORCE INSTALL and loaded once more, on a fresh
    connection. If that fails too, both errors are reported."""
    install = f"INSTALL miint FROM {literal(repository)}"
    con = _installed(database, install, repository)
    try:
        found = installed_version(con)
        if needs_reinstall(found):
            try:
                con.execute(f"FORCE {install}")
            except duckdb.Error as error:
                raise _unavailable(
                    f"the installed miint, {found}, is older than miintax's minimum, "
                    f"{MIINT_MINIMUM}, and FORCE INSTALL from {repository} failed: "
                    f"{error}"
                ) from error
        try:
            con.execute("LOAD miint")
            return con
        except duckdb.Error as error:
            first = error
    except BaseException:
        con.close()
        raise
    con.close()
    try:
        return _open(database, _config(), f"FORCE {install}", "LOAD miint")
    except duckdb.Error as error:
        raise _unavailable(
            f"miint from {repository} could not be loaded: {first}\n"
            f"Retried with FORCE INSTALL: {error}"
        ) from error


def _installed(database, install, repository):
    """Connect and run `install`.

    INSTALL fails when the installed miint came from another repository, or is
    damaged, so any failure is retried once as FORCE INSTALL, which replaces it. If
    the retry fails too, both errors are reported: the first is often the one to
    fix."""
    try:
        return _open(database, _config(), install)
    except duckdb.Error as error:
        first = error
    try:
        return _open(database, _config(), f"FORCE {install}")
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
        f"MIINT_REPOSITORY, by default {MIINT_REPOSITORY}, into "
        f"MIINT_EXTENSION_DIRECTORY, by default {extension_directory()}."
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
