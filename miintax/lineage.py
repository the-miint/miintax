"""Lineage strings and lineage structs as SQL: a faithful port of pltax's
lineage_to_struct, struct_to_lineage and get_polyphyletic_labels.

The expression functions take SQL text and return SQL text. The table functions run
one statement on a connection and create their target table. Table and column names
are inserted as given.
"""

from miintax.constants import (
    GENUS,
    LABEL_PATTERN,
    RANKS,
    SPECIES,
    SPECIES_PATTERN,
    TAGS,
)
from miintax.sql import identifier, literal

POLY = {rank: f"{rank}_poly" for rank in RANKS}
FIELDS = (*RANKS, *POLY.values())

# The ranks as an SQL list, most general first: list_position gives specificity.
RANK_LIST = "[" + ", ".join(literal(rank) for rank in RANKS) + "]"

# The internal lineage struct: base labels by rank, then each rank's suffix.
LINEAGE_TYPE = "STRUCT(" + ", ".join(f'"{name}" VARCHAR' for name in FIELDS) + ")"

# Unicode White_Space, which is what Rust's str::trim, and so polars' strip_chars(),
# removes from both ends.
_WHITE_SPACE = (
    r"[\x{09}-\x{0D}\x{20}\x{85}\x{A0}\x{1680}\x{2000}-\x{200A}"
    r"\x{2028}\x{2029}\x{202F}\x{205F}\x{3000}]"
)


def _get(lin, name):
    """Field name of struct expression lin."""
    return f"({lin})[{literal(name)}]"


def _struct(values):
    """A struct literal from a dict of field name to SQL expression."""
    return "{" + ", ".join(f"{literal(k)}: {v}" for k, v in values.items()) + "}"


def trim(x):
    """SQL for x trimmed of Unicode whitespace at both ends."""
    pattern = f"^{_WHITE_SPACE}+|{_WHITE_SPACE}+$"
    return f"regexp_replace({x}, {literal(pattern)}, '', 'g')"


def _field_of(parts, rank):
    """A rank's field from a lineage already split on ';'. DuckDB lists are 1-based,
    and an index past the end gives NULL."""
    return trim(f"{parts}[{RANKS.index(rank) + 1}]")


def _extract(x, pattern, group):
    """Capture group of pattern in x, or NULL when there is no match or the group
    doesn't take part, as in polars. regexp_extract gives '' then, so this is exact
    only for a group that is never empty when it matches; every group used here is."""
    return f"nullif(regexp_extract({x}, {literal(pattern)}, {group}), '')"


def _label_pattern(rank):
    """The rank's label pattern and the numbers of its base and suffix groups."""
    return (SPECIES_PATTERN, 3, 4) if rank == SPECIES else (LABEL_PATTERN, 1, 2)


def _base_of(untagged, rank):
    pattern, base, _ = _label_pattern(rank)
    return _extract(untagged, pattern, base)


def _suffix_of(untagged, rank):
    pattern, _, group = _label_pattern(rank)
    # The group starts with '_', which is not part of the suffix.
    return f"substr({_extract(untagged, pattern, group)}, 2)"


def field(x, rank):
    """The rank's field of lineage string x: split on ';', trimmed of Unicode
    whitespace, NULL when the lineage is too short."""
    return _field_of(f"string_split({x}, ';')", rank)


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


def base_label(x, rank):
    """The base label of field x: the name without tag or suffix. At species, the
    epithet."""
    return _base_of(remove_tag(x, rank), rank)


def suffix(x, rank):
    """The GTDB suffix of field x, without its '_'. At species, the epithet's."""
    return _suffix_of(remove_tag(x, rank), rank)


def parse_lineages(con, source, id_col, lineage_col, target, keep=()):
    """Create table target(id, *keep, lin) with a lineage struct for each row of source.

    source is a table name or a parenthesized query. keep names columns of source that
    are carried through unchanged, in order."""
    kept = "".join(f", {identifier(column)}" for column in keep)
    fields = ", ".join(f"{_field_of('parts', r)} AS {identifier(r)}" for r in RANKS)
    untagged = ", ".join(
        f"{remove_tag(identifier(r), r)} AS {identifier(r)}" for r in RANKS
    )
    lin = _struct(
        {r: _base_of(identifier(r), r) for r in RANKS}
        | {POLY[r]: _suffix_of(identifier(r), r) for r in RANKS}
    )
    con.execute(
        f"""CREATE TABLE {target} AS
        WITH split AS (
            SELECT {id_col} AS id{kept}, string_split({lineage_col}, ';') AS parts
            FROM {source}
        ),
        fields AS (SELECT id{kept}, {fields} FROM split),
        untagged AS (SELECT id{kept}, {untagged} FROM fields)
        SELECT id{kept}, {lin} AS lin FROM untagged"""
    )


def _formatted(lin, rank):
    """One rank of the GG2 string, tag included.

    concat() skips NULLs and || propagates them, so '_' || poly adds the suffix only
    when there is one."""
    tag = literal(TAGS[rank])
    if rank != SPECIES:
        return f"concat({tag}, {_get(lin, rank)}, '_' || {_get(lin, POLY[rank])})"
    genus = f"concat({tag}, {_get(lin, GENUS)}, '_' || {_get(lin, POLY[GENUS])})"
    epithet = (
        f"split_part({_get(lin, SPECIES)}, ' ', 1)"
        f" || coalesce('_' || {_get(lin, POLY[SPECIES])}, '')"
    )
    # Without an epithet, the bare tag. Without a genus, 's__ epithet' (a pltax quirk).
    return f"coalesce({genus} || ' ' || {epithet}, {tag})"


def format_gg2(lin):
    """The GG2 lineage string of struct lin: 'd__X; p__Y; ...; s__Genus epithet'."""
    return "concat_ws('; ', " + ", ".join(_formatted(lin, r) for r in RANKS) + ")"


def bare_names(lin):
    """The miint lineage columns of struct lin, as a dict of rank to SQL: each rank of
    the GG2 string without its tag, NULL when empty."""
    return {
        r: f"nullif(substr({_formatted(lin, r)}, {len(TAGS[r]) + 1}), '')"
        for r in RANKS
    }


def taxon_value(lin, rank):
    """The value matched at rank: the base label, or at species the genus and the
    first token of the epithet."""
    if rank != SPECIES:
        return _get(lin, rank)
    first = f"split_part({_get(lin, SPECIES)}, ' ', 1)"
    return f"{_get(lin, GENUS)} || ' ' || {first}"


def scrub_below(lin, rank):
    """Struct lin with the ranks below rank, and their suffixes, set to NULL."""
    kept = RANKS[: RANKS.index(rank) + 1]
    return _struct(
        {r: _get(lin, r) if r in kept else "NULL::VARCHAR" for r in RANKS}
        | {POLY[r]: _get(lin, POLY[r]) if r in kept else "NULL::VARCHAR" for r in RANKS}
    )


def conflicts(a, b):
    """SQL true when structs a and b both have some rank and differ there, in its base
    label or its suffix: one lineage puts the record where the other doesn't."""
    return " OR ".join(
        f"({_get(a, r)} IS NOT NULL AND {_get(b, r)} IS NOT NULL "
        f"AND ({_get(a, r)} <> {_get(b, r)} "
        f"OR {_get(a, POLY[r])} IS DISTINCT FROM {_get(b, POLY[r])}))"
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
    species the taxon is genus and full epithet, and only the species suffix counts."""

    def select(rank):
        if rank == SPECIES:
            # Not taxon_value: pltax keys species polyphyly on the whole epithet,
            # so 'bar subsp. baz' and 'bar' are different taxa here.
            taxon = f"{_get('lin', GENUS)} || ' ' || {_get('lin', SPECIES)}"
        else:
            taxon = _get("lin", rank)
        return (
            f"SELECT {literal(rank)} AS rank, {taxon} AS taxon, "
            f"{_get('lin', POLY[rank])} AS poly FROM {source}"
        )

    con.execute(
        f"""CREATE TABLE {target} AS
        SELECT rank, taxon, bool_or(poly IS NOT NULL) AS is_poly
        FROM ({each_rank(select)})
        GROUP BY rank, taxon"""
    )
