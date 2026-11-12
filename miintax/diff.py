"""Comparing two outputs line by line, joined with each side's provenance, so that
every change between them can be explained.

Each side is old_lines(file, id, lineage) or new_lines, read from an output's files,
and old_provenance or new_provenance, read from its database (empty for an output
without one, as pltax's has none). diff_outputs creates output_diff with a row per line
that differs: added, removed, or changed, with the most general rank whose label
changed.
"""

import os

import duckdb

from miintax.constants import RANKS
from miintax.invariants import counted
from miintax.lineage import RANK_LIST
from miintax.output import FILES, read_outputs
from miintax.sql import literal, sample

SIDES = ("old", "new")

_PROVENANCE = (
    "id VARCHAR, source VARCHAR, method VARCHAR, rank VARCHAR, "
    "n_alternatives BIGINT, matched_gtdb_id VARCHAR"
)


def read_side(con, side, prefix, database=None):
    """Create <side>_lines from the output at prefix (read_outputs), and
    <side>_provenance from the provenance table of database, by default
    <prefix>.duckdb if it exists. Without a database, <side>_provenance is empty.
    Return the database read, or None.

    Provenance is joined to lines by id, so the database must be the one the files
    were written from: its taxonomy tables must hold exactly the files' lines. Raise
    ValueError if they don't, or if database can't be read."""
    lines = f"{side}_lines"
    read_outputs(con, prefix, lines)
    if database is None and os.path.exists(f"{prefix}.duckdb"):
        database = f"{prefix}.duckdb"
    con.execute(f"CREATE TABLE {side}_provenance ({_PROVENANCE})")
    if database is None:
        return None
    alias = f"{side}_database"
    try:
        con.execute(f"ATTACH {literal(database)} AS {alias} (READ_ONLY)")
    except duckdb.Error as error:
        raise ValueError(f"cannot read provenance from {database}: {error}") from error
    built = (
        "SELECT * FROM ("
        + " UNION ALL ".join(
            f"SELECT {literal(name)} AS file, id, lineage FROM {alias}.taxonomy_{name}"
            for name in FILES
        )
        + ")"
    )
    try:
        differ = con.execute(
            f"""SELECT count(*) FROM (
                (SELECT file, id, lineage FROM {lines} EXCEPT ALL {built})
                UNION ALL
                ({built} EXCEPT ALL SELECT file, id, lineage FROM {lines})
            )"""
        ).fetchone()[0]
        con.execute(
            f"INSERT INTO {side}_provenance SELECT id, source, method, rank, "
            f"n_alternatives, matched_gtdb_id FROM {alias}.provenance"
        )
    except duckdb.Error as error:
        raise ValueError(f"cannot read provenance from {database}: {error}") from error
    finally:
        con.execute(f"DETACH {alias}")
    if differ:
        raise ValueError(
            f"{database} doesn't hold the lines of {prefix}'s files "
            f"({counted(differ, 'line')} differ), so its provenance isn't theirs; "
            "give the database they were written from, if it was kept"
        )
    return database


def _first_difference(old, new):
    """SQL: the most general rank at which lineages old and new differ."""
    cases = " ".join(
        f"WHEN split_part({old}, '; ', {i}) <> split_part({new}, '; ', {i}) "
        f"THEN {literal(rank)}"
        for i, rank in enumerate(RANKS, 1)
    )
    return f"CASE {cases} END"


def diff_outputs(con):
    """Create output_diff(file, id, change, source, rank, old_lineage, new_lineage,
    old_method, old_rank, new_method, new_rank, new_n_alternatives,
    new_matched_gtdb_id) from the two sides' lines and provenance. Lines are paired by
    file and id, so raise ValueError, naming them, if an id is twice in a file.
    Provenance is per record, joined by id; source is the new side's, else the
    old's."""
    for side in SIDES:
        repeated = sample(
            con,
            f"SELECT file || ' ' || id FROM {side}_lines "
            "GROUP BY file, id HAVING count(*) > 1 ORDER BY 1",
        )
        if repeated:
            raise ValueError(
                f"{side}_lines: ids twice in a file, which can't be paired: {repeated}"
            )
    con.execute(
        f"""CREATE TABLE output_diff AS
        WITH paired AS (
            SELECT coalesce(o.file, n.file) AS file, coalesce(o.id, n.id) AS id,
                   CASE WHEN o.id IS NULL THEN 'added'
                        WHEN n.id IS NULL THEN 'removed'
                        ELSE 'changed' END AS change,
                   o.lineage AS old_lineage, n.lineage AS new_lineage
            FROM old_lines o FULL JOIN new_lines n ON n.file = o.file AND n.id = o.id
            WHERE o.lineage IS DISTINCT FROM n.lineage
        )
        SELECT p.file, p.id, p.change, coalesce(np.source, op.source) AS source,
               CASE WHEN p.change = 'changed'
                    THEN {_first_difference("p.old_lineage", "p.new_lineage")}
               END AS rank,
               p.old_lineage, p.new_lineage,
               op.method AS old_method, op.rank AS old_rank,
               np.method AS new_method, np.rank AS new_rank,
               np.n_alternatives AS new_n_alternatives,
               np.matched_gtdb_id AS new_matched_gtdb_id
        FROM paired p
        LEFT JOIN old_provenance op ON op.id = p.id
        LEFT JOIN new_provenance np ON np.id = p.id"""
    )


def summary(con):
    """Per file: the old and new line counts; how many lines were added, removed and
    changed; the changed lines by rank ((rank, n), domain first); and the changed LTP
    lines by method ((old method, new method, n), most first)."""
    result = {}
    for file in FILES:
        old, new = (
            con.execute(
                f"SELECT count(*) FROM {side}_lines WHERE file = ?", [file]
            ).fetchone()[0]
            for side in SIDES
        )
        added, removed, changed = con.execute(
            """SELECT count(*) FILTER (change = 'added'),
                      count(*) FILTER (change = 'removed'),
                      count(*) FILTER (change = 'changed')
               FROM output_diff WHERE file = ?""",
            [file],
        ).fetchone()
        by_rank = con.execute(
            f"""SELECT rank, count(*) FROM output_diff
            WHERE file = ? AND change = 'changed'
            GROUP BY rank ORDER BY list_position({RANK_LIST}, rank)""",
            [file],
        ).fetchall()
        by_method = con.execute(
            """SELECT old_method, new_method, count(*) FROM output_diff
            WHERE file = ? AND change = 'changed' AND source = 'ltp'
            GROUP BY ALL ORDER BY count(*) DESC, old_method, new_method""",
            [file],
        ).fetchall()
        result[file] = {
            "old": old,
            "new": new,
            "added": added,
            "removed": removed,
            "changed": changed,
            "by_rank": by_rank,
            "by_method": by_method,
        }
    return result


def report(con):
    """The diff report: per file, the line counts and what changed, or that the file
    is identical."""
    lines = []
    for file, counts in summary(con).items():
        head = (
            f"{file}: {counted(counts['old'], 'line')} -> "
            f"{counted(counts['new'], 'line')}; "
        )
        if not (counts["added"] or counts["removed"] or counts["changed"]):
            lines.append(head + "identical")
            continue
        lines.append(
            head + f"{counts['added']:,} added, {counts['removed']:,} removed, "
            f"{counts['changed']:,} changed"
        )
        if counts["by_rank"]:
            ranks = ", ".join(f"{rank} {n:,}" for rank, n in counts["by_rank"])
            lines.append(f"  changed by rank: {ranks}")
        if counts["by_method"]:
            methods = ", ".join(
                f"{old or 'none'} -> {new or 'none'} {n:,}"
                for old, new, n in counts["by_method"]
            )
            lines.append(f"  changed LTP lines by method: {methods}")
    return "\n".join(lines)
