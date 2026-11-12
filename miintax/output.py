"""The outputs: the taxonomy tables, provenance, and the two files tax2tree reads.

taxonomy_primary holds every tree tip that is an LTP record or a GTDB genome: an LTP
record with its final lineage, a genome with its own. taxonomy_secondary holds the LTP
records whose final lineage stops above species, each missing rank filled with the base
name from LTP's own lineage, and keeps those this completes; a filled rank gets no
suffix. Both are restricted to tree tips, and have miint's lineage columns (domain to
species as bare names, GTDB suffixes kept, the species as a binomial; strain always
NULL), plus id and the GG2 lineage string. provenance says how each primary record got
its lineage.

The files are <prefix>.primary.tsv and <prefix>.secondary.tsv: one 'id<TAB>lineage'
line per row, no header, sorted by lineage and then by id. This is the format pltax
wrote, except that it left the order of tied lineages arbitrary. The view lines holds
the lines of both, and the outputs' invariants are checked on it before anything is
written.
"""

import logging

import duckdb

from miintax.constants import RANKS
from miintax.invariants import check_invariants, check_lines, enforce_invariants
from miintax.lineage import POLY, bare_names, format_gg2
from miintax.sql import identifier, literal, sample

log = logging.getLogger(__name__)

# The two files, in the order they are written and read.
FILES = ("primary", "secondary")

_TIPS = "SELECT name FROM tree WHERE is_tip"

# tax2tree splits on tabs and lines, and doesn't unquote: a field holding any of these
# would be quoted by the writer, and misread.
_UNWRITABLE = r'[\t\n\r"]'


def _taxonomy(lin):
    """The taxonomy columns of struct lin, after id."""
    names = bare_names(lin)
    ranks = ", ".join(f"{names[rank]} AS {identifier(rank)}" for rank in RANKS)
    return f"{ranks}, NULL::VARCHAR AS strain, {format_gg2(lin)} AS lineage"


def _filled(final, own):
    """Struct final with each NULL rank taken from struct own. The suffixes stay
    final's, so a filled rank has none."""
    fields = [
        f"{literal(rank)}: coalesce(({final})[{literal(rank)}], ({own})[{literal(rank)}])"
        for rank in RANKS
    ]
    fields += [
        f"{literal(POLY[rank])}: ({final})[{literal(POLY[rank])}]" for rank in RANKS
    ]
    return "{" + ", ".join(fields) + "}"


def _any_rank_null(lin):
    """SQL true when struct lin lacks any rank, as an all-NULL or NULL struct does."""
    return " OR ".join(f"({lin})[{literal(rank)}] IS NULL" for rank in RANKS)


def build_outputs(con):
    """Create taxonomy_primary, taxonomy_secondary and provenance from ltp_assignment,
    gtdb_lineage, ltp_lineage and tree; the view lines(file, id, lineage) of the two
    tables; and invariant_violations, checking the invariants on lines."""
    con.execute(
        f"""CREATE TABLE taxonomy_primary AS
        WITH records AS (
            SELECT id, lin FROM ltp_assignment
            UNION ALL
            SELECT id, lin FROM gtdb_lineage
        )
        SELECT id, {_taxonomy("lin")} FROM records WHERE id IN ({_TIPS})"""
    )
    con.execute(
        f"""CREATE TABLE taxonomy_secondary AS
        WITH filled AS (
            SELECT a.id, {_filled("a.lin", "l.lin")} AS lin
            FROM ltp_assignment a JOIN ltp_lineage l ON l.id = a.id
            WHERE {_any_rank_null("a.lin")}
        )
        SELECT id, {_taxonomy("lin")} FROM filled
        WHERE NOT ({_any_rank_null("lin")}) AND id IN ({_TIPS})"""
    )
    con.execute(
        """CREATE TABLE provenance AS
        SELECT id, 'ltp' AS source, method, rank, n_alternatives, matched_gtdb_id
        FROM ltp_assignment WHERE id IN (SELECT id FROM taxonomy_primary)
        UNION ALL
        SELECT id, 'gtdb', NULL, NULL, NULL, NULL
        FROM gtdb_lineage WHERE id IN (SELECT id FROM taxonomy_primary)"""
    )
    _log_outputs(con)
    con.execute(
        "CREATE VIEW lines AS "
        + " UNION ALL ".join(
            f"SELECT {literal(name)} AS file, id, lineage FROM taxonomy_{name}"
            for name in FILES
        )
    )
    check_invariants(con)


def _log_outputs(con):
    """Log the records in each taxonomy table, by source."""
    for source, n in con.execute(
        "SELECT source, count(*) FROM provenance GROUP BY source ORDER BY source"
    ).fetchall():
        log.info("taxonomy_primary: %d %s records", n, source)
    n = con.execute("SELECT count(*) FROM taxonomy_secondary").fetchone()[0]
    log.info("taxonomy_secondary: %d LTP records", n)


def _check_writable(con, table, path):
    """Raise ValueError unless every id and lineage in table can be written unquoted:
    none empty or NULL, and none holding a tab, a line break or a '"'."""
    empty = con.execute(
        f"SELECT count(*) FROM {table} "
        "WHERE coalesce(id, '') = '' OR coalesce(lineage, '') = ''"
    ).fetchone()[0]
    if empty:
        raise ValueError(
            f"cannot write {table} to {path}: {empty} rows have an empty or NULL id "
            "or lineage, which tax2tree would read as data"
        )
    unwritable = sample(
        con,
        f"SELECT id FROM {table} "
        f"WHERE regexp_matches(id, {literal(_UNWRITABLE)}) "
        f"OR regexp_matches(lineage, {literal(_UNWRITABLE)})",
    )
    if unwritable:
        raise ValueError(
            f"cannot write {table} to {path}: these ids, or their lineages, hold a "
            f"tab, a line break or a '\"', which tax2tree can't read: {unwritable}"
        )


def _copy(con, table, path):
    con.execute(
        f"COPY (SELECT id, lineage FROM {table} ORDER BY lineage, id) "
        f"TO {literal(path)} (FORMAT csv, DELIMITER '\t', HEADER false)"
    )


def write_tsv(con, table, path):
    """Write table's id and lineage columns to path, one 'id<TAB>lineage' line per row,
    with no header, sorted by lineage and then by id. Raise ValueError instead, naming
    the ids where it can, if a field couldn't be written unquoted: an empty or NULL id
    or lineage, or one holding a tab, a line break or a '"'."""
    _check_writable(con, table, path)
    _copy(con, table, path)


def write_outputs(con, prefix, allow_violations=False):
    """Write taxonomy_primary to <prefix>.primary.tsv and taxonomy_secondary to
    <prefix>.secondary.tsv. Both tables are checked before either file is written, so
    the files on disk always come from one build.

    While invariant_violations has rows, raise InvariantViolations instead of writing,
    unless allow_violations, which writes the files and logs a warning per violated
    invariant."""
    files = {f"taxonomy_{name}": f"{prefix}.{name}.tsv" for name in FILES}
    for table, path in files.items():
        _check_writable(con, table, path)
    enforce_invariants(con, allow_violations)
    for table, path in files.items():
        _copy(con, table, path)
        n = con.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        log.info("%s: %d lines", path, n)


def read_outputs(con, prefix, table):
    """Create table(file, id, lineage) from <prefix>.primary.tsv and
    <prefix>.secondary.tsv, read exactly as written: every line is an id, a tab and a
    lineage, and nothing is quoted. Raise ValueError, naming the file, if one can't be
    read or has a line without two fields, and naming the ids if a line is malformed
    (check_lines)."""
    con.execute(f"CREATE TABLE {table} (file VARCHAR, id VARCHAR, lineage VARCHAR)")
    for name in FILES:
        path = f"{prefix}.{name}.tsv"
        try:
            con.execute(
                f"""INSERT INTO {table}
                SELECT {literal(name)}, id, lineage
                FROM read_csv({literal(path)}, delim = '\t', header = false,
                              quote = '', escape = '', auto_detect = false,
                              columns = {{'id': 'VARCHAR', 'lineage': 'VARCHAR'}})"""
            )
        except duckdb.Error as error:
            raise ValueError(f"cannot read {path}: {error}") from error
    check_lines(con, table)
