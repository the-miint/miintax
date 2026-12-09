"""Lineages as SQL, in miint's shared lineage schema.

A lineage is a struct of the eight rank columns miint's lineage functions use, domain
to strain, each holding its name whole, as GTDB writes it: 'Bacillota_A', and at
species the binomial 'Pseudomonas_E fluorescens_B'. strain is always NULL here. Where a
comparison needs a name's base or its GTDB suffix, miint's gtdb_label and
gtdb_species_label split it.

A species is written and keyed with the genus of its lineage, not the genus written in
the species: LTP's species sometimes name another genus. written_species gives the
other form, the binomial as written, which the passes also match.

The expression functions take SQL text and return SQL text. The table functions run
one statement on a connection and create their target table. unreadable and
unsplit_names find the lineages and names miint refuses, for error messages. Table and
column names are inserted as given.
"""

import duckdb

from miintax.constants import GENUS, LINEAGE_FIELDS, RANKS, SPECIES, TAGS
from miintax.sql import identifier, literal, sample

# The ranks as an SQL list, most general first: list_position gives specificity.
RANK_LIST = "[" + ", ".join(literal(rank) for rank in RANKS) + "]"
# The ranks' tags, in the same order.
TAG_LIST = "[" + ", ".join(literal(TAGS[rank]) for rank in RANKS) + "]"

# miint's shared lineage schema, the type parse_lineage returns.
LINEAGE_TYPE = (
    "STRUCT(" + ", ".join(f'"{name}" VARCHAR' for name in LINEAGE_FIELDS) + ")"
)

# Unicode White_Space, which is what Rust's str::trim, and so polars' strip_chars(),
# removes from both ends.
_WHITE_SPACE = (
    r"[\x{09}-\x{0D}\x{20}\x{85}\x{A0}\x{1680}\x{2000}-\x{200A}"
    r"\x{2028}\x{2029}\x{202F}\x{205F}\x{3000}]"
)


def _get(lin, name):
    """Field name of struct expression lin."""
    return f"({lin})[{literal(name)}]"


def lineage_struct(values):
    """A struct literal of LINEAGE_TYPE from a dict of rank to SQL expression; the
    fields it doesn't name, strain among them, are NULL."""
    fields = (
        f"{literal(name)}: {values.get(name, 'NULL::VARCHAR')}"
        for name in LINEAGE_FIELDS
    )
    return "{" + ", ".join(fields) + "}"


def trim(x):
    """SQL for x trimmed of Unicode whitespace at both ends."""
    pattern = f"^{_WHITE_SPACE}+|{_WHITE_SPACE}+$"
    return f"regexp_replace({x}, {literal(pattern)}, '', 'g')"


def _field_of(parts, rank):
    """A rank's field from a lineage already split on ';'. DuckDB lists are 1-based,
    and an index past the end gives NULL."""
    return trim(f"{parts}[{RANKS.index(rank) + 1}]")


def field(x, rank):
    """The rank's field of lineage string x: split on ';', trimmed of Unicode
    whitespace, NULL when the lineage is too short."""
    return _field_of(f"string_split({x}, ';')", rank)


def _extract(x, pattern, group):
    """Capture group of pattern in x, or NULL when there is no match or the group
    doesn't take part, as in polars. regexp_extract gives '' then, so this is exact
    only for a group that is never empty when it matches; every group used here is."""
    return f"nullif(regexp_extract({x}, {literal(pattern)}, {group}), '')"


def remove_tag(x, rank):
    """x without the rank's tag. A value without the tag is unchanged, and the tag
    alone becomes NULL."""
    tag = TAGS[rank]
    # Reached only when x is longer than the tag, so the group is never empty.
    after = _extract(x, f"^{tag}(.*)$", 1)
    return (
        f"CASE WHEN NOT starts_with({x}, {literal(tag)}) THEN {x} "
        f"WHEN {x} <> {literal(tag)} THEN {after} END"
    )


def _split(name, rank):
    """miint's split of name: gtdb_label above species, gtdb_species_label at species.
    NULL for a name that isn't a GTDB label."""
    if rank == SPECIES:
        return f"gtdb_species_label({name})"
    return f"gtdb_label({name})"


def base(name, rank):
    """The base name of name, a name at rank: without GTDB's suffix. At species, the
    epithet."""
    part = "epithet" if rank == SPECIES else "base"
    return f"{_split(name, rank)}[{literal(part)}]"


def suffix(name, rank):
    """GTDB's suffix of name, a name at rank, without its '_'. At species, the
    epithet's."""
    part = "epithet_suffix" if rank == SPECIES else "suffix"
    return f"{_split(name, rank)}[{literal(part)}]"


def unsuffixed(name, rank):
    """name without GTDB's suffix. At species only the epithet's goes: the genus
    written in the species isn't used."""
    if rank != SPECIES:
        return base(name, rank)
    s = _split(name, rank)
    return (
        f"{s}['genus_base'] || coalesce('_' || {s}['genus_suffix'], '') || ' ' "
        f"|| {s}['epithet']"
    )


def fitted(name, rank):
    """name, or NULL when it isn't a GTDB label: such a name says nothing GTDB's
    names can be matched with."""
    return f"CASE WHEN {_split(name, rank)} IS NOT NULL THEN {name} END"


def _parsed(con, target, source, kept, fields):
    """Create target(id, *kept, lin) from source, a FROM clause, where fields gives
    each rank's name."""
    lin = lineage_struct({rank: fitted(fields[rank], rank) for rank in RANKS})
    con.execute(f"CREATE TABLE {target} AS SELECT id{kept}, {lin} AS lin FROM {source}")


def parse_lineages(con, source, id_col, lineage_col, target, keep=()):
    """Create table target(id, *keep, lin) with a lineage struct for each row of
    source, from lineage strings with or without rank tags: the fields split on ';'
    are the ranks in order, trimmed of Unicode whitespace, each rank's own tag removed,
    and fields after the species ignored.

    source is a table name or a parenthesized query. keep names columns of source that
    are carried through unchanged, in order."""
    kept = "".join(f", {identifier(column)}" for column in keep)
    untagged = ", ".join(
        f"{remove_tag(_field_of('parts', r), r)} AS {identifier(r)}" for r in RANKS
    )
    _parsed(
        con,
        target,
        f"""(SELECT id{kept}, {untagged} FROM (
            SELECT {id_col} AS id{kept}, string_split({lineage_col}, ';') AS parts
            FROM {source}))""",
        kept,
        {r: identifier(r) for r in RANKS},
    )


def unreadable(con, source, id_col, lineage_col, order=None):
    """The lineages of source, a table or parenthesized query, that miint's
    parse_lineage can't read: their count, up to five of their ids, comma-separated,
    and parse_lineage's error for the first, in order (by default id_col). (0, '',
    None) when it reads every one; a NULL lineage isn't counted.

    TRY finds them all, so one error can name them all; parse_lineage then runs on the
    first alone, for the reason TRY swallowed."""
    order = order or id_col
    where = (
        f"FROM {source} WHERE {lineage_col} IS NOT NULL "
        f"AND TRY(parse_lineage({lineage_col})) IS NULL"
    )
    n = con.execute(f"SELECT count(*) {where}").fetchone()[0]
    if not n:
        return 0, "", None
    ids = sample(con, f"SELECT {id_col} {where} ORDER BY {order}")
    [lineage] = con.execute(
        f"SELECT {lineage_col} {where} ORDER BY {order} LIMIT 1"
    ).fetchone()
    try:
        con.execute("SELECT parse_lineage(?)", [lineage]).fetchall()
    except duckdb.Error as error:
        return n, ids, error
    raise AssertionError(f"TRY(parse_lineage) is NULL for {lineage!r}, which it reads")


def unsplit_names(con, table, id_col, lineage_col):
    """The names in table's lineages that miint's parse_lineage reads but gtdb_label
    (at species gtdb_species_label) can't split, so the table's lin, from
    parse_gtdb_lineages, leaves them out: their count, and up to five as 'id name',
    comma-separated."""
    left_out = ", ".join(
        f"CASE WHEN {_get('lin', r)} IS NULL THEN parsed[{literal(r)}] END"
        for r in RANKS
    )
    found = con.execute(
        f"""SELECT {id_col} || ' ' || name, count(*) OVER () FROM (
            SELECT {id_col}, unnest([{left_out}]) AS name FROM (
                SELECT {id_col}, lin, parse_lineage({lineage_col}) AS parsed
                FROM {table}))
        WHERE name IS NOT NULL ORDER BY {id_col}, name LIMIT 5"""
    ).fetchall()
    if not found:
        return 0, ""
    return found[0][1], ", ".join(named for named, _ in found)


def parse_gtdb_lineages(con, source, id_col, lineage_col, target, keep=()):
    """parse_lineages for GTDB's lineages, which carry every rank's tag, with miint's
    parse_lineage: a lineage it can't read fails."""
    kept = "".join(f", {identifier(column)}" for column in keep)
    _parsed(
        con,
        target,
        f"""(SELECT {id_col} AS id{kept}, parse_lineage({lineage_col}) AS parsed
            FROM {source})""",
        kept,
        {r: f"parsed[{literal(r)}]" for r in RANKS},
    )


def _formatted(lin, rank):
    """One rank of the GG2 string, tag included."""
    tag = literal(TAGS[rank])
    if rank != SPECIES:
        return f"concat({tag}, {_get(lin, rank)})"
    s = _split(_get(lin, SPECIES), SPECIES)
    epithet = (
        f"split_part({s}['epithet'], ' ', 1)"
        f" || coalesce('_' || {s}['epithet_suffix'], '')"
    )
    genus = f"concat({tag}, {_get(lin, GENUS)})"
    # Without an epithet, the bare tag. Without a genus, 's__ epithet' (a pltax quirk).
    return f"coalesce({genus} || ' ' || {epithet}, {tag})"


def format_gg2(lin):
    """The GG2 lineage string of struct lin: 'd__X; p__Y; ...; s__Genus epithet'. The
    species takes its genus from the lineage and only the first word of its epithet."""
    return "concat_ws('; ', " + ", ".join(_formatted(lin, r) for r in RANKS) + ")"


def bare_names(lin):
    """The miint lineage columns of struct lin, as a dict of rank to SQL: each rank of
    the GG2 string without its tag, NULL when empty."""
    return {
        r: f"nullif(substr({_formatted(lin, r)}, {len(TAGS[r]) + 1}), '')"
        for r in RANKS
    }


def taxon_value(lin, rank):
    """The value matched at rank: the base name, or at species the genus's base name
    and the first word of the epithet."""
    if rank != SPECIES:
        return base(_get(lin, rank), rank)
    first = f"split_part({base(_get(lin, SPECIES), SPECIES)}, ' ', 1)"
    return f"{base(_get(lin, GENUS), GENUS)} || ' ' || {first}"


def written_genus(lin):
    """The base name of the genus written in struct lin's binomial, which may not be
    its lineage's genus."""
    return f"{_split(_get(lin, SPECIES), SPECIES)}['genus_base']"


def written_species(lin):
    """The species of struct lin as its binomial is written: the binomial's own genus
    base name and the first word of the epithet. taxon_value keys it with the
    lineage's genus instead."""
    first = f"split_part({base(_get(lin, SPECIES), SPECIES)}, ' ', 1)"
    return f"{written_genus(lin)} || ' ' || {first}"


def scrub_below(lin, rank):
    """Struct lin with the ranks below rank set to NULL."""
    kept = RANKS[: RANKS.index(rank) + 1]
    return lineage_struct({r: _get(lin, r) for r in kept})


def conflicts(a, b):
    """SQL true when structs a and b both have some rank and differ there, suffix
    included: one lineage puts the record where the other doesn't. A species goes by
    its lineage's genus, so at species only the epithets are compared, not the genus
    written in the binomial."""

    def differ(r):
        x, y = _get(a, r), _get(b, r)
        if r != SPECIES:
            return f"{x} <> {y}"
        return (
            f"({base(x, r)} IS DISTINCT FROM {base(y, r)} "
            f"OR {suffix(x, r)} IS DISTINCT FROM {suffix(y, r)})"
        )

    return " OR ".join(
        f"({_get(a, r)} IS NOT NULL AND {_get(b, r)} IS NOT NULL AND {differ(r)})"
        for r in RANKS
    )


def at_rank(rank, value):
    """SQL for value(r), for the rank r named by the SQL expression rank: NULL when
    rank is NULL or names no rank."""
    cases = " ".join(f"WHEN {literal(r)} THEN {value(r)}" for r in RANKS)
    return f"CASE {rank} {cases} END"


def each_rank(select, ranks=RANKS):
    """The UNION ALL of the queries select(rank), one for each rank of ranks."""
    return " UNION ALL ".join(select(rank) for rank in ranks)


def shared_rank(source, key, ranks=RANKS):
    """SQL for (key, rank): for each key of source, a table or CTE with columns key and
    lin, the most specific rank of ranks at which all the key's lineages have a label
    and are one lineage cut there, as they then are at every rank above; NULL when they
    share no rank. ranks runs from domain down."""
    if list(ranks) != list(RANKS[: len(ranks)]):
        raise ValueError(f"ranks must run from domain down: {ranks}")

    def select(rank):
        return (
            f"SELECT {key}, {literal(rank)} AS rank, "
            f"count(DISTINCT {scrub_below('lin', rank)}) = 1 "
            f"AND bool_and(lin[{literal(rank)}] IS NOT NULL) AS shared "
            f"FROM {source} GROUP BY {key}"
        )

    # The rank before the most general one not shared; the last rank if all are.
    depth = (
        f"coalesce(min(list_position({RANK_LIST}, rank)) FILTER (NOT shared), "
        f"{len(ranks) + 1}) - 1"
    )
    return (
        f"SELECT {key}, {RANK_LIST}[nullif({depth}, 0)] AS rank "
        f"FROM ({each_rank(select, ranks)}) GROUP BY {key}"
    )


def build_polyphyly(con, source, target):
    """Create table target(rank, taxon, is_poly) from the lin column of source. A taxon
    is polyphyletic at a rank when any record carries it with a suffix there. At
    species the taxon is the genus's base name and the whole epithet, and only the
    epithet's suffix counts."""

    def select(rank):
        lin = "lin"
        if rank == SPECIES:
            # Not taxon_value: species polyphyly is keyed on the whole epithet, so
            # 'bar subsp. baz' and 'bar' are different taxa here.
            taxon = (
                f"{base(_get(lin, GENUS), GENUS)} || ' ' || "
                f"{base(_get(lin, SPECIES), SPECIES)}"
            )
        else:
            taxon = base(_get(lin, rank), rank)
        return (
            f"SELECT {literal(rank)} AS rank, {taxon} AS taxon, "
            f"{suffix(_get(lin, rank), rank)} AS poly FROM {source}"
        )

    con.execute(
        f"""CREATE TABLE {target} AS
        SELECT rank, taxon, bool_or(poly IS NOT NULL) AS is_poly
        FROM ({each_rank(select)})
        GROUP BY rank, taxon"""
    )
