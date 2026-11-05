"""Connect to DuckDB with duckdb-miint loaded (DESIGN.md §4.2)."""

import os
import re

import duckdb

# DuckDB's whole message when the version stamp is the only metadata mismatch. DuckDB
# adds any other mismatch (platform, C API) after this sentence, and the full-match
# rejects such a message (src/main/extension.cpp, GetInvalidMetadataError).
_VERSION_ONLY_MISMATCH = re.compile(
    r"(?:Invalid Input Error: )?Failed to load '.*', The file was built specifically "
    r"for DuckDB version '([^']+)' and can only be loaded with that version of DuckDB\. "
    r"\(this version of DuckDB is '[^']+'\)",
    re.DOTALL,
)


class ExtensionVersionMismatch(Exception):
    """miint was built for a different DuckDB than the installed duckdb package."""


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


def connect(database=":memory:", extension=None):
    """Open `database` with the miint extension at `extension` (or $MIINT_EXTENSION)
    loaded.

    A local build is stamped with DuckDB's commit hash instead of its version tag, so
    DuckDB refuses it. If that hash is the commit the installed duckdb was built from,
    the build is the same DuckDB, and the load is retried with metadata mismatches
    allowed. Any other hash raises ExtensionVersionMismatch.
    """
    if extension is None:
        extension = os.environ.get("MIINT_EXTENSION")
    if not extension:
        raise ValueError("no miint extension: pass extension= or set MIINT_EXTENSION")
    extension = os.path.expanduser(extension)
    if not os.path.isfile(extension):
        raise FileNotFoundError(f"miint extension not found: {extension}")

    config = {"allow_unsigned_extensions": "true"}
    try:
        return _open(database, config, extension)
    except duckdb.Error as error:
        stamp = parse_build_stamp(str(error))
        if stamp is None:
            raise
        require_matching_build(stamp, _duckdb_source_id())
    config["allow_extensions_metadata_mismatch"] = "true"
    return _open(database, config, extension)


def _open(database, config, extension):
    """Connect and load `extension`. If loading fails, close the connection, so a
    database file isn't left locked while the caller handles the error."""
    con = duckdb.connect(database, config=config)
    try:
        # LOAD does not take prepared parameters, so the path is quoted by hand.
        con.execute("LOAD '" + extension.replace("'", "''") + "'")
    except BaseException:
        con.close()
        raise
    return con


def _duckdb_source_id():
    """The DuckDB commit the installed duckdb package was built from. A short-lived
    connection is used, so DuckDB's process-wide default connection is never
    created."""
    with duckdb.connect() as con:
        return con.execute("SELECT source_id FROM pragma_version()").fetchone()[0]
