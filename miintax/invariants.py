"""The invariants of an output, checked over the lines of its two files.

I1  each label has exactly one parent, over primary and secondary together: tax2tree
    reads both, and a label under two parents is two taxa to it;
I2  each id appears once per file;
I3  every id is a tree tip;
I4  no gaps between ranks: no empty rank above a set one.

The checks read lines(file, id, lineage), where file is 'primary' or 'secondary', and
the tree, and create invariant_violations(invariant, file, id, label, detail): one row
per I1 label, and one per (file, id) for the others. A build checks its own lines,
and writes no file while an invariant is violated, unless told to; miintax check reads
any output's files.
"""

import logging

from miintax.constants import RANKS, TAGS
from miintax.sql import literal, sample

log = logging.getLogger(__name__)

DESCRIPTIONS = {
    "I1": "each label has one parent",
    "I2": "each id appears once per file",
    "I3": "every id is a tree tip",
    "I4": "no gaps between ranks",
}
# What a violation is counted in.
_UNITS = {"I1": "label", "I2": "id", "I3": "id", "I4": "id"}
# The violations the report shows of each invariant.
EXAMPLES = 5

_TAG_LIST = "[" + ", ".join(literal(TAGS[rank]) for rank in RANKS) + "]"
# A well-formed lineage: each rank's tag, in order, then its label, which holds no
# ';', separated by '; '.
_LINEAGE = "^" + "; ".join(f"{TAGS[rank]}[^;]*" for rank in RANKS) + "$"


class InvariantViolations(ValueError):
    """An output violates an invariant, so it isn't written."""


def counted(n, noun):
    """'1 label', '41 labels', '29,625 lines'."""
    return f"{n:,} {noun}" + ("" if n == 1 else "s")


def check_lines(con, table):
    """Raise ValueError, naming up to five ids, unless every line of table(file, id,
    lineage) has an id and a well-formed lineage: seven ranks separated by '; ', each
    starting with its tag, in rank order."""
    where = (
        f"FROM {table} WHERE coalesce(id, '') = '' "
        f"OR NOT coalesce(regexp_matches(lineage, {literal(_LINEAGE)}), false)"
    )
    n = con.execute(f"SELECT count(*) {where}").fetchone()[0]
    if n:
        ids = sample(
            con, f"SELECT coalesce(nullif(id, ''), '(none)') {where} ORDER BY 1"
        )
        raise ValueError(
            f"{table}: {counted(n, 'malformed line')}, where a line needs an id and "
            f"seven ranks separated by '; ', each with its tag; ids: {ids}"
        )


def check_invariants(con):
    """Check I1-I4 on lines and tree, and create invariant_violations. Raise
    ValueError first if a line is malformed (check_lines)."""
    check_lines(con, "lines")
    con.execute(
        f"""CREATE TABLE invariant_violations AS
        WITH parts AS (
            SELECT file, id, lineage, string_split(lineage, '; ') AS part
            FROM lines
        ),
        edges AS (
            SELECT file, part[i] AS label, part[i - 1] AS parent
            FROM parts, range(2, {len(RANKS) + 1}) r(i)
            WHERE NOT list_contains({_TAG_LIST}, part[i])
        ),
        conflicted AS (
            SELECT label FROM edges GROUP BY label HAVING count(DISTINCT parent) > 1
        ),
        per_file AS (
            SELECT label, parent, file, count(*) AS n
            FROM edges SEMI JOIN conflicted USING (label)
            GROUP BY label, parent, file
        ),
        per_parent AS (
            SELECT label, parent,
                   parent || ' (' || string_agg(file || ' ' || n, ', ' ORDER BY file)
                   || ')' AS text
            FROM per_file GROUP BY label, parent
        ),
        gaps AS (
            SELECT file, id, lineage, part,
                   list_position([list_contains({_TAG_LIST}, x) FOR x IN part], true)
                       AS first_empty
            FROM parts
        )
        SELECT 'I1' AS invariant, NULL::VARCHAR AS file, NULL::VARCHAR AS id,
               label, string_agg(text, '; ' ORDER BY parent) AS detail
        FROM per_parent GROUP BY label
        UNION ALL
        SELECT 'I2', file, id, NULL, count(*) || ' lines'
        FROM lines GROUP BY file, id HAVING count(*) > 1
        UNION ALL
        SELECT DISTINCT 'I3', file, id, NULL, NULL
        FROM lines l ANTI JOIN (SELECT name FROM tree WHERE is_tip) t ON t.name = l.id
        UNION ALL
        SELECT 'I4', file, id, arg_min(part[first_empty], lineage), min(lineage)
        FROM gaps
        WHERE list_contains(
            [NOT list_contains({_TAG_LIST}, x) FOR x IN part[first_empty:]], true
        )
        GROUP BY file, id"""
    )
    violated = _violated(con)
    log.info("invariants: %s", _tally(violated) if violated else "all hold")


def _tag_order(column):
    """SQL: the rank number, domain 1, of the label in column, from its tag."""
    return f"list_position({_TAG_LIST}, split_part({column}, '__', 1) || '__')"


def summary(con):
    """Rows (invariant, description, violations, breakdown) for I1-I4, from
    invariant_violations. The breakdown is (rank, labels) for I1, domain first, and
    (file, ids) for the others."""
    rows = []
    for invariant, description in DESCRIPTIONS.items():
        if invariant == "I1":
            found = dict(
                con.execute(
                    f"SELECT {_tag_order('label')}, count(*) "
                    "FROM invariant_violations WHERE invariant = 'I1' GROUP BY ALL"
                ).fetchall()
            )
            breakdown = [
                (rank, found[i]) for i, rank in enumerate(RANKS, 1) if i in found
            ]
        else:
            breakdown = con.execute(
                "SELECT file, count(*) FROM invariant_violations WHERE invariant = ? "
                "GROUP BY file ORDER BY file",
                [invariant],
            ).fetchall()
        rows.append((invariant, description, sum(n for _, n in breakdown), breakdown))
    return rows


def _violated(con):
    """The summary rows of the invariants that are violated."""
    return [row for row in summary(con) if row[2]]


def _tally(violated):
    """'41 invariant violations (I1: 41 labels)', for summary rows."""
    total = sum(n for _, _, n, _ in violated)
    which = ", ".join(
        f"{invariant}: {counted(n, _UNITS[invariant])}"
        for invariant, _, n, _ in violated
    )
    return f"{counted(total, 'invariant violation')} ({which})"


def _headline(invariant, description, n, breakdown):
    """A summary row as the report's line for it."""
    if not n:
        return f"{invariant} {description}: holds"
    where = ", ".join(f"{key} {count:,}" for key, count in breakdown)
    return (
        f"{invariant} {description}: violated by {counted(n, _UNITS[invariant])} "
        f"({where})"
    )


def report(con):
    """The invariant report: a line per invariant saying whether it holds, and under
    each violated one up to EXAMPLES of its violations, I1's labels in rank order."""
    lines = []
    for invariant, description, n, breakdown in summary(con):
        lines.append(_headline(invariant, description, n, breakdown))
        if not n:
            continue
        order = f"{_tag_order('label')}, label" if invariant == "I1" else "file, id"
        examples = con.execute(
            "SELECT file, id, label, detail FROM invariant_violations "
            f"WHERE invariant = ? ORDER BY {order} LIMIT {EXAMPLES}",
            [invariant],
        ).fetchall()
        for file, id, label, detail in examples:
            where = label if invariant == "I1" else f"{file} {id}"
            lines.append(f"  {where}: {detail}" if detail else f"  {where}")
        if n > EXAMPLES:
            lines.append(f"  and {n - EXAMPLES:,} more")
    return "\n".join(lines)


def enforce_invariants(con, allow_violations=False):
    """Raise InvariantViolations if invariant_violations has rows, unless
    allow_violations, which logs a warning per violated invariant instead."""
    violated = _violated(con)
    if not violated:
        return
    if allow_violations:
        for row in violated:
            log.warning("%s", _headline(*row))
        return
    raise InvariantViolations(
        f"{_tally(violated)}: see invariant_violations in the database; "
        "--allow-violations writes the files anyway"
    )
