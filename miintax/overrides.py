"""Overrides: curated lineages for tree tips, such as chloroplasts and mitochondria,
which neither GTDB nor LTP names well, given with no special case for any clade.

The overrides file has one JSON object per line, one line per tip, with exactly the
keys tip, lineage, replaces and evidence:
- tip, the id of a tip of the tree;
- lineage, in GG2's format ('d__X; p__Y; ...'), read with miint's parse_lineage; the
  ranks below the deepest may be written empty or left out;
- replaces, the lineage the tip would have in the primary file without the override,
  or null where it would have none;
- evidence, why, which the ledger carries.

An override sets the tip's line in the primary file, and stands only if the final
taxonomy holds every invariant with it and the tree agrees with it. The build fails,
naming the lines and tips, for:
- a line that isn't such an object, or with a field holding a character the ledger
  can't hold;
- a lineage or replaces that parse_lineage can't read, or that names no taxon;
- a lineage with a gap, a strain, or a species the primary file would write otherwise
  (with another genus, or more than one word of epithet);
- a tip on two lines, or that isn't a tip of the tree;
- a replaces that isn't the lineage the tip would have, or a lineage equal to it,
  which overrides nothing;
- a name above the lineage's deepest that isn't in the taxonomy built without
  overrides, under the same names: an override introduces at most one name, its
  deepest;
- a name the overrides bring into the primary file, at any rank, whose tips' smallest
  clade holds a tip with a lineage, overrides included, that lacks the name at its
  rank: another name there, or none, its line stopping above that rank. Tips without
  a lineage, such as placed reads, don't count. A name the primary file already has
  isn't checked against the tree: its other tips are wherever tax2tree finds them. A
  name only the secondary file has is checked: tax2tree's secondary taxonomy only
  fills in a tip's ranks below its node's name, so the name has no seed until an
  override makes one.

Overrides apply last, and only to their own tips: no pass reads them, so an overridden
genome is still the nearest genome of the records around it. An overridden LTP record
leaves the secondary file, which completes the lineage the override replaced.

read_overrides reads the file into override_records; judge_overrides and
check_override_clades check it against the taxonomy tables, before and after
output.build_outputs applies it.
"""

import logging

import duckdb

from miintax.constants import LEDGER_UNWRITABLE, RANKS, TAGS
from miintax.invariants import counted
from miintax.lineage import (
    LINEAGE_TYPE,
    RANK_LIST,
    TAG_LIST,
    at_rank,
    format_gg2,
    lineage_struct,
    trim,
)
from miintax.sources import fetched, g_accession, record_input
from miintax.sql import identifier, literal, path_literal

log = logging.getLogger(__name__)

KEYS = ("tip", "lineage", "replaces", "evidence")
_KEY_LIST = "[" + ", ".join(literal(key) for key in KEYS) + "]"

_RECORDS = (
    "line BIGINT, tip VARCHAR, lineage VARCHAR, replaces VARCHAR, evidence VARCHAR, "
    f"lin {LINEAGE_TYPE}, replaced_lin {LINEAGE_TYPE}, source VARCHAR"
)


def _names(lin):
    """SQL: the list of struct lin's names, domain to species."""
    return "[" + ", ".join(f"({lin})[{literal(rank)}]" for rank in RANKS) + "]"


def _depth(lin):
    """SQL: how many ranks struct lin names, from the domain down."""
    return f"len(list_filter({_names(lin)}, lambda x: x IS NOT NULL))"


def _tagged(names, upto):
    """SQL: the names of list names, tagged, down to position upto, as '; ' joins
    them in a GG2 lineage."""
    return (
        f"array_to_string(list_transform(list_slice({names}, 1, {upto}), "
        f"lambda x, i: {TAG_LIST}[i] || x), '; ')"
    )


def _english(items):
    """'1', '1 and 2', '1, 2 and 3'."""
    items = [str(i) for i in items]
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _some(items, n=5):
    """Up to n of items, in English, and how many more there are: '1 and 2', '1, 2,
    3, 4, 5 and 1,393 more'."""
    if len(items) <= n:
        return _english(items)
    return ", ".join(str(i) for i in items[:n]) + f" and {len(items) - n:,} more"


def _fail(path, problems):
    """Raise ValueError naming each of problems, (line or None, text) pairs, in line
    order."""
    if problems:
        listed = sorted(problems, key=lambda p: (p[0] is None, p[0] or 0, p[1]))
        raise ValueError(
            f"overrides {path}: "
            + "; ".join(
                text if line is None else f"line {line}: {text}"
                for line, text in listed
            )
        )


def _shape(j):
    """SQL for what is wrong with JSON value j as an override line, NULL if nothing.
    Once its tip is known, the problem names it."""
    keys = f"json_keys({j})"
    missing = f"list_filter({_KEY_LIST}, lambda k: NOT list_contains({keys}, k))"
    unknown = f"list_filter({keys}, lambda k: NOT list_contains({_KEY_LIST}, k))"
    tip = f"json_extract_string({j}, '$.tip')"
    unwritable = "a tab, a line break, # or \", which the ledger can''t hold'"

    def text(key):
        return (
            f"coalesce(json_type({j}, '$.{key}') <> 'VARCHAR' "
            f"OR json_extract_string({j}, '$.{key}') = '', true)"
        )

    def holds(key):
        return (
            f"coalesce(regexp_matches(json_extract_string({j}, '$.{key}'), "
            f"{literal(LEDGER_UNWRITABLE)}), false)"
        )

    return f"""CASE
        WHEN {j} IS NULL OR json_type({j}) <> 'OBJECT' THEN 'not a JSON object'
        WHEN len({missing}) > 0 THEN 'its keys must be tip, lineage, replaces and '
            || 'evidence; missing: ' || array_to_string({missing}, ', ')
        WHEN len({unknown}) > 0 THEN 'its keys must be tip, lineage, replaces and '
            || 'evidence; unknown: ' || array_to_string({unknown}, ', ')
        WHEN {text("tip")} THEN 'tip must be text, not empty'
        ELSE 'tip ' || {tip} || ': ' || CASE
            WHEN {text("lineage")} THEN 'lineage must be text, not empty'
            WHEN json_type({j}, '$.replaces') <> 'NULL' AND {text("replaces")}
                THEN 'replaces must be a lineage, or null'
            WHEN {text("evidence")} THEN 'no evidence'
            WHEN {holds("lineage")} THEN 'its lineage holds {unwritable}
            WHEN {holds("replaces")} THEN 'replaces holds {unwritable}
            WHEN {holds("evidence")} THEN 'its evidence holds {unwritable}
        END
    END"""


def _read_lines(con, path, name):
    """Create the temporary table _override_records(line, tip, lineage, replaces,
    evidence) from the file at path, raising ValueError, naming the lines, unless each
    is a well-formed override line. name names the file in errors."""
    try:
        # read_text gives no row for a missing file; path is escaped, so its glob
        # matches only itself.
        named = con.execute(
            f"SELECT count(*) FROM read_text({path_literal(path)})"
        ).fetchone()[0]
    except duckdb.Error as error:
        raise ValueError(f"cannot read overrides {name}: {error}") from error
    if named != 1:
        raise ValueError(
            f"cannot read overrides {name}: it names {named} files, not one"
        )
    con.execute(
        f"""CREATE OR REPLACE TEMP TABLE _override_lines AS
        WITH text AS (
            SELECT string_split(content, chr(10)) AS lines
            FROM read_text({path_literal(path)})
        ),
        numbered AS (
            SELECT {trim("unnest(lines)")} AS text,
                   unnest(generate_series(1, len(lines))) AS line
            FROM text
        )
        SELECT line, CASE WHEN json_valid(text) THEN text::JSON END AS j
        FROM numbered WHERE text <> ''"""
    )
    try:
        problems = con.execute(
            f"""SELECT line, problem FROM (
                SELECT line, {_shape("j")} AS problem FROM _override_lines)
            WHERE problem IS NOT NULL ORDER BY line"""
        ).fetchall()
        _fail(name, problems)
        con.execute(
            """CREATE OR REPLACE TEMP TABLE _override_records AS
            SELECT line, json_extract_string(j, '$.tip') AS tip,
                   json_extract_string(j, '$.lineage') AS lineage,
                   json_extract_string(j, '$.replaces') AS replaces,
                   json_extract_string(j, '$.evidence') AS evidence
            FROM _override_lines"""
        )
    finally:
        con.execute("DROP TABLE _override_lines")


def _unreadable(con, column):
    """(line, problem) for each record whose column parse_lineage can't read, with
    parse_lineage's reason."""
    rows = con.execute(
        f"""SELECT line, tip, {column} FROM _override_records
        WHERE {column} IS NOT NULL AND TRY(parse_lineage({column})) IS NULL
        ORDER BY line"""
    ).fetchall()
    problems = []
    for line, tip, lineage in rows:
        try:
            con.execute("SELECT parse_lineage(?)", [lineage]).fetchall()
        except duckdb.Error as error:
            reason = str(error).splitlines()[0]
        else:
            raise AssertionError(f"TRY(parse_lineage) is NULL for {lineage!r}")
        what = "its lineage" if column == "lineage" else "replaces"
        problems.append((line, f"tip {tip}: parse_lineage can't read {what}: {reason}"))
    return problems


def _check_records(con):
    """(line, problem) for each tip on two lines, lineage or replaces that
    parse_lineage can't read or that names no taxon, lineage that has a strain, a
    gap, a name tax2tree refuses or a species the primary file would write
    otherwise, and tip that isn't a tip of the tree."""
    problems = [
        (None, f"tip {tip} is on lines {_english(lines)}")
        for tip, lines in con.execute(
            """SELECT tip, list(line ORDER BY line) FROM _override_records
            GROUP BY tip HAVING count(*) > 1 ORDER BY tip"""
        ).fetchall()
    ]
    problems += _unreadable(con, "lineage") + _unreadable(con, "replaces")
    problems += con.execute(
        """SELECT line, 'tip ' || tip || ': not a tip of the tree'
        FROM _override_records
        WHERE tip NOT IN (SELECT name FROM tree WHERE is_tip) ORDER BY line"""
    ).fetchall()
    if problems:
        # The checks below read every lineage.
        return problems
    # The strain is left out: one is reported below, not as a gap above it.
    ranks = ", ".join(
        f"parse_lineage(lineage)[{literal(r)}] AS {identifier(r)}" for r in RANKS
    )
    con.execute(
        f"""CREATE OR REPLACE TEMP TABLE _override_taxa AS
        SELECT line::BIGINT AS feature_id, {ranks}, NULL::VARCHAR AS strain
        FROM _override_records"""
    )
    try:
        problems += con.execute(
            f"""SELECT o.line, 'tip ' || o.tip || ': ' || CASE v.kind
                WHEN 'gap' THEN 'its lineage has a gap at ' || v.rank
                ELSE 'its lineage has a name tax2tree refuses, '
                     || {at_rank("v.rank", lambda r: literal(TAGS[r]))}
                     || coalesce(v.name, '') || coalesce(' (' || v.detail || ')', '')
                END
            FROM taxonomy_violations('_override_taxa') v
            JOIN _override_records o ON o.line = v.feature_id
            WHERE v.kind IN ('gap', 'invalid_value')
            ORDER BY o.line, v.rank"""
        ).fetchall()
    finally:
        con.execute("DROP TABLE _override_taxa")
    lin = "parse_lineage(lineage)"
    # parse_lineage reads 'd__', or 'd__; p__', as a lineage with every rank NULL.
    problems += con.execute(
        f"""SELECT line, 'tip ' || tip || ': ' || CASE
            WHEN {_depth(lin)} = 0 THEN 'its lineage names no taxon'
            WHEN {lin}['strain'] IS NOT NULL
                THEN 'its lineage has a strain, which the files'' lineages don''t'
            ELSE 'the primary file would write its lineage as ' || {format_gg2(lin)}
                 || ': a species is written with its lineage''s genus and one word '
                 || 'of epithet'
            END
        FROM _override_records
        WHERE {_depth(lin)} = 0 OR {lin}['strain'] IS NOT NULL
           OR parse_lineage({format_gg2(lin)}) IS DISTINCT FROM {lin}
        UNION ALL
        SELECT line, 'tip ' || tip || ': replaces names no taxon'
        FROM _override_records
        WHERE replaces IS NOT NULL AND {_depth("parse_lineage(replaces)")} = 0
        ORDER BY line"""
    ).fetchall()
    return problems


def read_overrides(con, path=None):
    """Create override_records(line, tip, lineage, replaces, evidence, lin,
    replaced_lin, source) from the overrides file at path, and record the file in
    build_inputs; without a path, an empty override_records, and the build overrides
    nothing. lin and replaced_lin are lineage and replaces read with parse_lineage;
    source is 'ltp', 'gtdb' or 'tree', which of the inputs has the tip.

    Needs tree, ltp_raw and gtdb_raw. Raises ValueError, naming the lines and tips,
    unless every line is a well-formed override of a tip of the tree."""
    con.execute(f"CREATE TABLE override_records ({_RECORDS})")
    if path is None:
        return
    with fetched(con, path) as copy:
        _read_lines(con, copy, path)
        try:
            _fail(path, _check_records(con))
            con.execute(
                f"""INSERT INTO override_records
                SELECT line, tip, lineage, replaces, evidence,
                       parse_lineage(lineage), parse_lineage(replaces),
                       CASE WHEN tip IN (SELECT accession FROM ltp_raw) THEN 'ltp'
                            WHEN tip IN (SELECT {g_accession("accession")}
                                         FROM gtdb_raw) THEN 'gtdb'
                            ELSE 'tree' END
                FROM _override_records ORDER BY line"""
            )
        finally:
            con.execute("DROP TABLE _override_records")
        record_input(con, "overrides", path, path, copy=copy)
    n = con.execute("SELECT count(*) FROM override_records").fetchone()[0]
    log.info("overrides: %s read", counted(n, "tip"))


def _path(con):
    """The overrides file the build read, as it was given."""
    return con.execute(
        "SELECT any_value(source) FROM build_inputs WHERE role = 'overrides'"
    ).fetchone()[0]


def _current(alias):
    """SQL: the lineage struct of taxonomy table row alias's rank columns."""
    return lineage_struct({rank: f"{alias}.{identifier(rank)}" for rank in RANKS})


def judge_overrides(con):
    """Create override_tips(id, line, lin, source, evidence, rank, replaced_line,
    new_ranks): each override, its deepest rank, the line the tip would have in the
    primary file without it, and the ranks, domain down, whose names the primary file
    doesn't have under the same names above them.

    Reads override_records and the taxonomy tables as the build made them, before
    the overrides apply. Raises ValueError, naming the lines and tips, for a replaces
    that isn't the tip's lineage, an override that overrides nothing, or a name above
    an override's deepest that the taxonomy doesn't have under the same names."""
    names = _names("o.lin")
    depth = _depth("o.lin")
    taxonomy = " UNION ALL ".join(
        f"SELECT {_names(_current('t'))} AS names, {primary} AS in_primary "
        f"FROM {table} t"
        for table, primary in (
            ("taxonomy_primary", "true"),
            ("taxonomy_secondary", "false"),
        )
    )
    deepest = (
        "CASE "
        + " ".join(
            f"WHEN o.lin[{literal(r)}] IS NOT NULL THEN {literal(r)}"
            for r in RANKS[::-1]
        )
        + " END"
    )
    # Every lineage the taxonomy has, cut at each of its ranks, and whether the primary
    # file has it.
    con.execute(
        f"""CREATE OR REPLACE TEMP TABLE _known AS
        SELECT list_slice(names, 1, k) AS prefix, bool_or(in_primary) AS in_primary
        FROM ({taxonomy}), range(1, {len(RANKS) + 1}) r(k)
        WHERE names[k] IS NOT NULL
        GROUP BY prefix"""
    )
    try:
        con.execute(
            f"""CREATE OR REPLACE TEMP TABLE _judged AS
            SELECT o.tip AS id, o.line, o.lin, o.source, o.evidence, {deepest} AS rank,
                   p.lineage AS replaced_line,
                   coalesce(
                       (SELECT list({RANK_LIST}[r.k] ORDER BY r.k)
                        FROM range(1, {len(RANKS) + 1}) r(k)
                        WHERE r.k <= {depth} AND list_slice({names}, 1, r.k)
                              NOT IN (SELECT prefix FROM _known WHERE in_primary)),
                       []::VARCHAR[]) AS new_ranks,
                   CASE
                       WHEN p.id IS NOT NULL AND o.replaced_lin IS NULL
                           THEN 'it would have the lineage ' || p.lineage
                                || ', which replaces must state, not null'
                       WHEN p.id IS NOT NULL
                            AND o.replaced_lin IS DISTINCT FROM {_current("p")}
                           THEN 'replaces states ' || o.replaces
                                || ', but it would have ' || p.lineage
                       WHEN p.id IS NULL AND o.replaced_lin IS NOT NULL
                           THEN 'it would have no lineage, so replaces must be null'
                       WHEN p.id IS NOT NULL
                            AND o.lin IS NOT DISTINCT FROM {_current("p")}
                           THEN 'its lineage is the one it would have, so it overrides '
                                || 'nothing'
                   END AS stale,
                   (SELECT min(r.k) FROM range(1, {len(RANKS)}) r(k)
                    WHERE r.k < {depth} AND list_slice({names}, 1, r.k)
                          NOT IN (SELECT prefix FROM _known))
                       AS unknown_at
            FROM override_records o LEFT JOIN taxonomy_primary p ON p.id = o.tip"""
        )
    finally:
        con.execute("DROP TABLE _known")
    try:
        problems = con.execute(
            f"""SELECT line, 'tip ' || id || ': ' || coalesce(stale,
                {TAG_LIST}[unknown_at] || {names}[unknown_at]
                || ', above its deepest name, is not in the taxonomy'
                || CASE WHEN unknown_at > 1
                        THEN ' under ' || {_tagged(names, "unknown_at - 1")}
                        ELSE '' END
                || '; an override introduces at most one name, its deepest')
            FROM _judged o WHERE stale IS NOT NULL OR unknown_at IS NOT NULL
            ORDER BY line"""
        ).fetchall()
        _fail(_path(con), problems)
        con.execute(
            """CREATE TABLE override_tips AS
            SELECT id, line, lin, source, evidence, rank, replaced_line, new_ranks
            FROM _judged ORDER BY line"""
        )
    finally:
        con.execute("DROP TABLE _judged")


def check_override_clades(con):
    """Create override_clades(rank, name, lines, n_tips, lca_index, intruders): for
    each name the overrides bring into the primary file, at each of override_tips'
    new_ranks, its tips' smallest clade (the deepest ancestor every one of them
    shares, from miint's tree_ancestors), and the tips in it that have a lineage in
    taxonomy_primary, overrides included, without the name at its rank: with another
    name there, or none. Raises ValueError, naming each such name and some of those
    tips, unless there are none."""
    taxon = at_rank("o.rank", lambda r: f"o.lin[{literal(r)}]")
    con.execute(
        f"""CREATE OR REPLACE TEMP TABLE _override_nodes AS
        SELECT t.node_index, o.id, o.line, o.rank, {taxon} AS name
        FROM (SELECT id, line, lin, unnest(new_ranks) AS rank FROM override_tips) o
        JOIN tree t ON t.is_tip AND t.name = o.id"""
    )
    # A name's clade is the ancestor all its tips share with the fewest edges to any.
    con.execute(
        """CREATE OR REPLACE TEMP TABLE _clades AS
        WITH groups AS (
            SELECT rank, name, list(line ORDER BY line) AS lines, count(*) AS n_tips
            FROM _override_nodes GROUP BY rank, name
        ),
        shared AS (
            SELECT n.rank, n.name, a.ancestor_index, count(DISTINCT n.id) AS n,
                   min(a.edges) AS edges
            FROM tree_ancestors('tree', nodes_table := '_override_nodes') a
            JOIN _override_nodes n USING (node_index)
            GROUP BY n.rank, n.name, a.ancestor_index
        )
        SELECT g.rank, g.name, g.lines, g.n_tips, s.ancestor_index AS lca_index
        FROM groups g
        JOIN shared s ON s.rank = g.rank AND s.name = g.name AND s.n = g.n_tips
        QUALIFY row_number() OVER (PARTITION BY g.rank, g.name ORDER BY s.edges) = 1"""
    )
    con.execute("DROP TABLE _override_nodes")
    # Every tip with a lineage, and its ancestors, are searched only for a new name.
    lineage_nodes = (
        "SELECT t.node_index, p.id FROM taxonomy_primary p "
        "JOIN tree t ON t.is_tip AND t.name = p.id"
    )
    if not con.execute("SELECT count(*) FROM _clades").fetchone()[0]:
        lineage_nodes += " LIMIT 0"
    con.execute(f"CREATE OR REPLACE TEMP TABLE _lineage_nodes AS {lineage_nodes}")
    value = at_rank("c.rank", lambda r: f"p.{identifier(r)}")
    try:
        con.execute(
            f"""CREATE TABLE override_clades AS
            WITH intruding AS (
                SELECT c.rank, c.name, list(p.id ORDER BY p.id) AS ids
                FROM _clades c
                JOIN tree_ancestors('tree', nodes_table := '_lineage_nodes') a
                  ON a.ancestor_index = c.lca_index
                JOIN _lineage_nodes l ON l.node_index = a.node_index
                JOIN taxonomy_primary p ON p.id = l.id
                WHERE {value} IS DISTINCT FROM c.name
                GROUP BY c.rank, c.name
            )
            SELECT c.*, coalesce(i.ids, []::VARCHAR[]) AS intruders
            FROM _clades c LEFT JOIN intruding i USING (rank, name)
            ORDER BY c.rank, c.name"""
        )
    finally:
        con.execute("DROP TABLE _lineage_nodes")
        con.execute("DROP TABLE _clades")
    contradicted = con.execute(
        """SELECT rank, name, lines, n_tips, intruders FROM override_clades
        WHERE len(intruders) > 0 ORDER BY rank, name"""
    ).fetchall()
    _fail(
        _path(con),
        [
            (
                None,
                f"{TAGS[rank]}{name} (lines {_some(lines)}): the smallest clade "
                f"holding its {counted(n, 'tip')} also holds "
                f"{counted(len(ids), 'tip')} with a lineage without it: {_some(ids)}",
            )
            for rank, name, lines, n, ids in contradicted
        ],
    )
    n = con.execute("SELECT count(*) FROM override_clades").fetchone()[0]
    if n:
        log.info(
            "overrides: %s new to the primary file, each a clade", counted(n, "name")
        )
