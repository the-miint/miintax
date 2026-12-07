"""The invariants of an output, checked over the lines of its two files.

I1  each label has exactly one parent, over primary and secondary together: tax2tree
    reads both, and a label under two parents is two taxa to it;
I2  each id appears once per file;
I3  every id is a tree tip;
I4  no gaps between ranks: no empty rank above a set one;
I6  every name is one tax2tree accepts: none is empty, has whitespace at either end,
    starts with a rank prefix or holds ';'.

I1, I2, I4 and I6 are miint's taxonomy_violations, the checks tax2tree's input store
makes, over the rank columns of each line; I3 is miintax's own. The checks read
lines(file, id, lineage), where file is 'primary' or 'secondary', the lines' rank
columns and the tree, and create invariant_violations(invariant, file, id, label,
detail): one row per I1 label, and one per (file, id) for the others. A build checks
the rank columns of its taxonomy tables, and writes no file while an invariant is
violated, unless told to; miintax check reads any output's files, and their rank
columns with miint's parse_lineage.
"""

import logging

from miintax.constants import LINEAGE_FIELDS, RANKS, TAGS
from miintax.lineage import RANK_LIST, at_rank, unreadable
from miintax.sql import identifier, literal, sample

log = logging.getLogger(__name__)

DESCRIPTIONS = {
    "I1": "each label has one parent",
    "I2": "each id appears once per file",
    "I3": "every id is a tree tip",
    "I4": "no gaps between ranks",
    "I6": "every name is one tax2tree accepts",
}
# What a violation is counted in.
_UNITS = {"I1": "label", "I2": "id", "I3": "id", "I4": "id", "I6": "id"}
# The invariant each kind of taxonomy_violations' rows is: over both files keyed by
# row, and over each file keyed by id. A kind in neither raises.
_OVER_ROWS = {"multiple_parents": "I1", "gap": "I4", "invalid_value": "I6"}
_OVER_IDS = {"duplicate_id": "I2"}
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


def parse_lines(con, lines, target):
    """Create target(file, id, lineage, domain ... strain) from lines(file, id,
    lineage), reading each lineage with miint's parse_lineage. Raise ValueError, naming
    up to five ids and parse_lineage's reason for the first, if it can't read a
    lineage: whitespace after a tag (a species with no genus is written 's__ epithet'),
    or a second tag."""
    n, ids, first = unreadable(con, lines, "id", "lineage", order="file, id")
    if n:
        raise ValueError(
            f"{lines}: {counted(n, 'malformed line')} that miint's parse_lineage "
            f"can't read; ids: {ids}; the first: {first}"
        )
    con.execute(
        f"""CREATE TABLE {target} AS
        SELECT file, id, lineage, unnest(parse_lineage(lineage)) FROM {lines}"""
    )


def _tag(rank):
    """SQL: the tag of the rank named by SQL expression rank."""
    return at_rank(rank, lambda r: literal(TAGS[r]))


def _parent_tag(rank):
    """SQL: the tag of the rank above the one named by SQL expression rank."""
    cases = " ".join(
        f"WHEN {literal(r)} THEN {literal(TAGS[above])}"
        for above, r in zip(RANKS, RANKS[1:], strict=False)
    )
    return f"CASE {rank} {cases} END"


def _miint_violations(con, taxa):
    """Create the temporary table _found(invariant, kind, file, id, lineage, rank,
    name, parent, detail): taxonomy_violations' rows over taxa, mapped to the
    invariants. Parents and names over both files are checked once, keyed by row, so
    each row keeps its file, id and lineage; repeated ids over each file, keyed by id.
    Raise ValueError naming any kind that is no invariant."""
    fields = ", ".join(identifier(name) for name in LINEAGE_FIELDS)
    con.execute(
        f"""CREATE OR REPLACE TEMP TABLE _rows AS
        SELECT row_number() OVER () AS feature_id, file, id, lineage, {fields}
        FROM {taxa}"""
    )
    rows = (
        "SELECT v.kind, r.file, r.id, r.lineage, v.rank, v.name, v.parent, v.detail "
        "FROM taxonomy_violations('_rows') v JOIN _rows r USING (feature_id)"
    )
    selects = [rows]
    files = [f for (f,) in con.execute("SELECT DISTINCT file FROM _rows").fetchall()]
    for i, file in enumerate(files):
        con.execute(
            f"""CREATE OR REPLACE TEMP VIEW _ids_{i} AS
            SELECT id AS feature_id, {fields} FROM _rows WHERE file = {literal(file)}"""
        )
        # Its other kinds are the rows' own, found over both files.
        selects.append(
            f"SELECT kind, {literal(file)}, feature_id, NULL, rank, name, parent, "
            f"detail FROM taxonomy_violations('_ids_{i}') "
            f"WHERE kind NOT IN ({', '.join(literal(k) for k in _OVER_ROWS)})"
        )
    con.execute(
        f"""CREATE OR REPLACE TEMP TABLE _found AS
        SELECT {_invariant_of("kind")} AS invariant, *
        FROM ({" UNION ALL ".join(selects)})
          t(kind, file, id, lineage, rank, name, parent, detail)"""
    )
    for i in range(len(files)):
        con.execute(f"DROP VIEW _ids_{i}")
    con.execute("DROP TABLE _rows")
    unknown = sample(
        con, "SELECT DISTINCT kind FROM _found WHERE invariant IS NULL ORDER BY 1"
    )
    if unknown:
        con.execute("DROP TABLE _found")
        raise ValueError(
            f"miint's taxonomy_violations reports a kind of problem that is no "
            f"invariant of miintax's: {unknown}"
        )


def _invariant_of(kind):
    """SQL: the invariant the taxonomy_violations kind in SQL expression kind is."""
    cases = " ".join(
        f"WHEN {literal(k)} THEN {literal(i)}"
        for k, i in {**_OVER_ROWS, **_OVER_IDS}.items()
    )
    return f"CASE {kind} {cases} END"


def check_invariants(con, taxa=None):
    """Check every invariant on lines, taxa and tree, and create invariant_violations.
    taxa names a relation (file, id, lineage, domain ... strain) of the lines' rank
    columns; without it, lines are read with parse_lineage (parse_lines). Raise
    ValueError first if a line is malformed (check_lines, parse_lines)."""
    check_lines(con, "lines")
    if taxa is None:
        parse_lines(con, "lines", "line_taxa")
        taxa = "line_taxa"
    _miint_violations(con, taxa)
    label = f"{_tag('rank')} || name"
    parent = f"{_parent_tag('rank')} || coalesce(parent, '')"
    con.execute(
        f"""CREATE TABLE invariant_violations AS
        WITH per_file AS (
            SELECT {label} AS label, {parent} AS parent, file, count(*) AS n
            FROM _found WHERE invariant = 'I1'
            GROUP BY ALL
        ),
        per_parent AS (
            SELECT label, parent,
                   parent || ' (' || string_agg(file || ' ' || n, ', ' ORDER BY file)
                   || ')' AS text
            FROM per_file GROUP BY label, parent
        )
        SELECT 'I1' AS invariant, NULL::VARCHAR AS file, NULL::VARCHAR AS id,
               label, string_agg(text, '; ' ORDER BY parent) AS detail
        FROM per_parent GROUP BY label
        UNION ALL
        SELECT 'I2', file, id, NULL, count(*) || ' lines'
        FROM _found WHERE invariant = 'I2' GROUP BY file, id
        UNION ALL
        SELECT DISTINCT 'I3', file, id, NULL, NULL
        FROM lines l ANTI JOIN (SELECT name FROM tree WHERE is_tip) t ON t.name = l.id
        UNION ALL
        SELECT 'I4', file, id, first({_tag("rank")} ORDER BY lineage), min(lineage)
        FROM _found WHERE invariant = 'I4' GROUP BY file, id
        UNION ALL
        SELECT 'I6', file, id,
               first({label} ORDER BY list_position({RANK_LIST}, rank), name, detail),
               first(detail ORDER BY list_position({RANK_LIST}, rank), name, detail)
        FROM _found WHERE invariant = 'I6' GROUP BY file, id"""
    )
    con.execute("DROP TABLE _found")
    violated = _violated(con)
    log.info("invariants: %s", _tally(violated) if violated else "all hold")


def _tag_order(column):
    """SQL: the rank number, domain 1, of the label in column, from its tag."""
    return f"list_position({_TAG_LIST}, split_part({column}, '__', 1) || '__')"


def summary(con):
    """Rows (invariant, description, violations, breakdown) for each invariant, from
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


def headlines(con):
    """The report's line for each invariant: whether it holds, or how often it is
    violated."""
    return [_headline(*row) for row in summary(con)]


def violated(con):
    """Whether invariant_violations has a row."""
    return bool(_violated(con))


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
