"""Lineage parsing and formatting, in miint's shared lineage schema.

Most cases are ported one-to-one from pltax's tests/test_expr.py (at commit 8340342), so
a difference from pltax shows up at the step that causes it, not only in the final
taxonomy. Lineages hold whole names; where a case states pltax's base names and
suffixes, the lineage is read in pltax's form (reference.to_pltax), so the cases keep
pltax's values. The label cases now exercise miint's gtdb_label and gtdb_species_label,
so a change to miint's rules shows here.
"""

import pytest
from reference import to_pltax

from miintax.constants import LINEAGE_FIELDS, RANKS, TAGS
from miintax.lineage import (
    LINEAGE_TYPE,
    bare_names,
    base,
    build_polyphyly,
    conflicts,
    field,
    format_gg2,
    parse_lineages,
    remove_tag,
    scrub_below,
    shared_rank,
    suffix,
    taxon_value,
)

# pltax's lineage struct: base names by rank, then each rank's suffix.
FIELDS = [*RANKS, *(f"{rank}_poly" for rank in RANKS)]

# The four lineages of pltax's test_lineage_to_struct and test_struct_to_lineage.
LINEAGES = [
    "a;b;c;d_A;e;f_Y_123;g_Y_123 h_Z_4",
    "a;b_X;c;d",
    "a; p__b_Z; c; d;e;f;g",
    "d__Bacteria;p__Bacillota_A;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;"
    "g__RUG191;s__RUG191 sp905234525",
]


def lin(fields):
    """A lineage in pltax's form, as to_pltax gives it: every field present, NULL
    unless given."""
    return {name: fields.get(name) for name in FIELDS}


def whole(fields):
    """A lineage struct as DuckDB returns it: the eight fields of miint's shared
    schema, NULL unless given."""
    return {name: fields.get(name) for name in LINEAGE_FIELDS}


def value(con, sql_of, x, *args):
    """Evaluate the SQL expression sql_of('x', *args), with x bound to a VARCHAR."""
    sql = f"SELECT {sql_of('x', *args)} FROM (SELECT ?::VARCHAR AS x)"
    return con.execute(sql, [x]).fetchone()[0]


def parse(con, *lineages, form=to_pltax):
    """Parse lineage strings with parse_lineages into table parsed; return the
    lineages, by default in pltax's form."""
    con.execute("CREATE OR REPLACE TABLE src (id INTEGER, lineage VARCHAR)")
    con.executemany("INSERT INTO src VALUES (?, ?)", list(enumerate(lineages)))
    parse_lineages(con, "src", "id", "lineage", "parsed")
    selected = form("lin") if form else "lin"
    return [
        row[0]
        for row in con.execute(f"SELECT {selected} FROM parsed ORDER BY id").fetchall()
    ]


def struct_table(con, *structs):
    """A table `structs(id, lin)` holding lineage structs given as dicts of whole
    names."""
    con.execute(f"CREATE OR REPLACE TABLE structs (id INTEGER, lin {LINEAGE_TYPE})")
    placeholders = ", ".join(f"'{name}': ?" for name in LINEAGE_FIELDS)
    for i, fields in enumerate(structs):
        con.execute(
            f"INSERT INTO structs VALUES (?, {{{placeholders}}})",
            [i, *(fields.get(name) for name in LINEAGE_FIELDS)],
        )


def untagged(function):
    """function(name, rank) applied to name without the rank's tag."""
    return lambda x, rank: function(remove_tag(x, rank), rank)


def column(con, expression, table="parsed"):
    return [
        row[0]
        for row in con.execute(
            f"SELECT {expression} FROM {table} ORDER BY id"
        ).fetchall()
    ]


# --- ported from pltax test_expr --------------------------------------------------


@pytest.mark.parametrize(
    "given, expected",
    [("g__foo_ABC", "foo"), ("foo bar", None), ("", None), ("foo", "foo")],
)
def test_base_general(con, given, expected):
    """pltax test_extract_label_general: the base drops the tag and the GTDB suffix,
    and anything that isn't a single name is not a label."""
    assert value(con, untagged(base), given, "genus") == expected


@pytest.mark.parametrize(
    "given, expected",
    [
        ("foo bar", "bar"),
        ("", None),
        ("foo sp12345", "sp12345"),
        ("foo_A bar_B", "bar"),
        ("foo_A bar-B", "bar-B"),
    ],
)
def test_base_species(con, given, expected):
    """pltax test_extract_label_species: a species label's base is its epithet. The
    genus written inside the species string isn't used; the genus rank supplies it."""
    assert value(con, base, given, "species") == expected


@pytest.mark.parametrize(
    "given, expected",
    [
        ("foo bar", None),
        ("foo_A bar", None),
        ("foo bar_A", "A"),
        ("foo_A bar_B", "B"),
        ("foo-A bar_B", "B"),
        ("foo_A bar-B", None),
        ("foo_ABC bar_XYZ", "XYZ"),
    ],
)
def test_suffix_species(con, given, expected):
    """pltax test_extract_poly_species: the species suffix is the epithet's, never the
    genus's. Absent means NULL."""
    assert value(con, suffix, given, "species") == expected


@pytest.mark.parametrize(
    "given, expected",
    [
        ("foo", None),
        ("foo bar", None),
        ("foo bar_A", None),
        ("foo_A", "A"),
        ("foo-A", None),
        ("foo_ABC", "ABC"),
        ("X_Z", "Z"),
    ],
)
def test_suffix_general(con, given, expected):
    """pltax test_extract_poly_general: a suffix is '_' plus uppercase letters,
    digits and underscores. A hyphen is part of the name, not a suffix."""
    assert value(con, suffix, given, "genus") == expected


@pytest.mark.parametrize(
    "given, expected",
    [
        ("s__foo bar", "foo bar"),
        ("s__", None),
        ("s__foo .bar baz", "foo .bar baz"),
        ("what", "what"),
        ("g__asd", "g__asd"),
        ("s__asd_B foo", "asd_B foo"),
    ],
)
def test_remove_tag(con, given, expected):
    """pltax test_remove_tag: only this rank's tag is removed, and a bare tag means
    "no label"."""
    assert value(con, remove_tag, given, "species") == expected


def test_field_splits_and_trims(con):
    """pltax test_split_extract_lineage: lineages are positional, missing trailing
    ranks are NULL, and surrounding spaces are not part of a label."""
    lineages = ["a;b;c;d;e;f;g", "a;b;c;d", "a; b; c; d;e;f;g"]
    expected = {
        "domain": ["a", "a", "a"],
        "phylum": ["b", "b", "b"],
        "class": ["c", "c", "c"],
        "order": ["d", "d", "d"],
        "family": ["e", None, "e"],
        "genus": ["f", None, "f"],
        "species": ["g", None, "g"],
    }
    for rank in RANKS:
        assert [value(con, field, x, rank) for x in lineages] == expected[rank], rank


def test_parse_lineages(con):
    """pltax test_lineage_to_struct: read in pltax's form, each rank is a base label
    plus a suffix, and a tag (p__ at phylum is its own) and a species that isn't a
    binomial are handled as pltax handles them."""
    assert parse(con, *LINEAGES) == [
        lin(
            {
                "domain": "a",
                "phylum": "b",
                "class": "c",
                "order": "d",
                "family": "e",
                "genus": "f",
                "species": "h",
                "order_poly": "A",
                "genus_poly": "Y_123",
                "species_poly": "Z_4",
            }
        ),
        lin(
            {
                "domain": "a",
                "phylum": "b",
                "class": "c",
                "order": "d",
                "phylum_poly": "X",
            }
        ),
        lin(
            {
                "domain": "a",
                "phylum": "b",
                "class": "c",
                "order": "d",
                "family": "e",
                "genus": "f",
                "phylum_poly": "Z",
            }
        ),
        lin(
            {
                "domain": "Bacteria",
                "phylum": "Bacillota",
                "class": "Clostridia",
                "order": "Lachnospirales",
                "family": "Lachnospiraceae",
                "genus": "RUG191",
                "species": "sp905234525",
                "phylum_poly": "A",
            }
        ),
    ]


def test_format_gg2(con):
    """pltax test_struct_to_lineage: the GG2 string tax2tree reads. The genus in the
    species binomial comes from the genus rank, and a lineage that isn't a binomial
    at species ends in a bare s__."""
    parse(con, *LINEAGES)
    assert column(con, format_gg2("lin")) == [
        "d__a; p__b; c__c; o__d_A; f__e; g__f_Y_123; s__f_Y_123 h_Z_4",
        "d__a; p__b_X; c__c; o__d; f__; g__; s__",
        "d__a; p__b_Z; c__c; o__d; f__e; g__f; s__",
        "d__Bacteria; p__Bacillota_A; c__Clostridia; o__Lachnospirales; "
        "f__Lachnospiraceae; g__RUG191; s__RUG191 sp905234525",
    ]


def test_build_polyphyly(con):
    """pltax test_get_polyphyletic_labels: a label is polyphyletic at a rank when any
    record carries it with a suffix. At species the taxon is genus plus epithet."""
    names = {
        "domain": "A",
        "phylum": "B",
        "class": "C",
        "order": "D",
        "family": "E",
        "genus": "F",
        "species": "F G",
    }
    struct_table(con, names, {**names, "species": "F GX"}, {**names, "order": "D_P1"})
    build_polyphyly(con, "structs", "polyphyly")
    rows = con.execute("SELECT rank, taxon, is_poly FROM polyphyly").fetchall()
    assert sorted(rows) == sorted(
        [
            ("domain", "A", False),
            ("phylum", "B", False),
            ("class", "C", False),
            ("order", "D", True),
            ("family", "E", False),
            ("genus", "F", False),
            ("species", "F G", False),
            ("species", "F GX", False),
        ]
    )


# --- behaviour pltax relies on without a test of its own -----------------------------


def test_field_trims_unicode_whitespace(con):
    """polars' strip_chars() removes all Unicode White_Space. LTP has trailing
    non-breaking spaces (e.g. ACDP02000000 'Oxalobacter paraformigenes\\xa0'), which
    pltax drops, so the port must too."""
    lineage = "\u00a0d__Bacteria\u2003;\tp__X\u3000"
    assert value(con, field, lineage, "domain") == "d__Bacteria"
    assert value(con, field, lineage, "phylum") == "p__X"


def test_inner_non_breaking_space_is_not_a_label(con):
    """A non-breaking space inside a name fails miint's label rules, so the rank is
    NULL. The parser keeps this; load_ltp turns LTP's non-breaking spaces into spaces
    before it parses LTP's lineages, so no LTP name meets it."""
    [parsed] = parse(con, "Bacteria;P;C;O;F;Bacillus;Bacillus\u00a0subtilis")
    assert parsed["genus"] == "Bacillus"
    assert parsed["species"] is None


def test_species_uses_the_first_token_of_the_epithet(con):
    """Epithets may carry infraspecific parts ('bar subsp. baz'). The struct keeps them,
    but matching and output use only the first token, as pltax does."""
    [parsed] = parse(con, "d__B;p__P;c__C;o__O;f__F;g__Foo;s__Foo bar subsp. baz")
    assert parsed["species"] == "bar subsp. baz"
    assert column(con, format_gg2("lin"))[0].endswith("; s__Foo bar")
    assert column(con, taxon_value("lin", "species")) == ["Foo bar"]


def test_unassigned_lineages_format_as_bare_tags(con):
    """An LTP record nothing matched has an all-NULL lineage, and a record missing from
    a LEFT JOIN has a NULL struct. pltax writes both as bare tags."""
    parse(con, None)
    bare = "d__; p__; c__; o__; f__; g__; s__"
    assert column(con, format_gg2("lin")) == [bare]
    null_struct = con.execute(
        f"SELECT {format_gg2(f'NULL::{LINEAGE_TYPE}')}"
    ).fetchone()[0]
    assert null_struct == bare


def test_species_without_genus_keeps_the_epithet(con):
    """A pltax quirk, kept for the faithful port: with no genus in the lineage, the
    species part is formatted as 's__ epithet' (with a space) rather than bare
    's__'. The species' own genus isn't used."""
    struct_table(con, {"domain": "a", "species": "foo bar"})
    assert column(con, format_gg2("lin"), "structs") == [
        "d__a; p__; c__; o__; f__; g__; s__ bar"
    ]


def test_bare_names_are_the_miint_lineage_columns(con):
    """The taxonomy tables use read_ncbi_lineage's columns: bare names with GTDB
    suffixes kept, species as the binomial, NULL where a rank is absent. Writing each
    tag before its name (empty when NULL) reproduces the GG2 string exactly."""
    parse(con, *LINEAGES)
    names = bare_names("lin")
    assert set(names) == set(RANKS)
    rows = con.execute(
        f"SELECT {', '.join(names[r] for r in RANKS)} FROM parsed ORDER BY id"
    )
    rows = rows.fetchall()
    assert rows[0] == ("a", "b", "c", "d_A", "e", "f_Y_123", "f_Y_123 h_Z_4")
    assert rows[1] == ("a", "b_X", "c", "d", None, None, None)
    rebuilt = " || '; ' || ".join(
        f"'{TAGS[r]}' || coalesce({names[r]}, '')" for r in RANKS
    )
    assert column(con, rebuilt) == column(con, format_gg2("lin"))


def test_taxon_value(con):
    """Matching compares base labels, so a GTDB suffix never prevents a match. At
    species the value is genus base plus epithet, and NULL without a genus."""
    parse(con, *LINEAGES)
    assert column(con, taxon_value("lin", "phylum")) == ["b", "b", "b", "Bacillota"]
    assert column(con, taxon_value("lin", "genus")) == ["f", None, "f", "RUG191"]
    assert column(con, taxon_value("lin", "species")) == [
        "f h",
        None,
        None,
        "RUG191 sp905234525",
    ]


def test_scrub_below(con):
    """A match at a rank says nothing about the ranks below it, so they are set to
    NULL. The matched rank and those above keep their suffixes."""
    parse(con, LINEAGES[0])
    [scrubbed] = column(con, to_pltax(scrub_below("lin", "family")))
    assert scrubbed == lin(
        {
            "domain": "a",
            "phylum": "b",
            "class": "c",
            "order": "d",
            "family": "e",
            "order_poly": "A",
        }
    )


def test_polyphyly_at_species_ignores_the_genus_suffix(con):
    """Only the species suffix makes a species polyphyletic. A species under a split
    genus (gB_A sB) is still matched exactly; pltax's test_integrate relies on this."""
    struct_table(
        con,
        {"genus": "gB_A", "species": "gB_A sB"},
        {"genus": "gC", "species": "gC sC_A"},
        {"genus": "gC", "species": "gC sC"},
    )
    build_polyphyly(con, "structs", "polyphyly")
    rows = dict(
        ((rank, taxon), is_poly)
        for rank, taxon, is_poly in con.execute("SELECT * FROM polyphyly").fetchall()
    )
    assert rows[("species", "gB sB")] is False
    assert rows[("species", "gC sC")] is True
    assert rows[("genus", "gB")] is True
    assert rows[("genus", "gC")] is False


def test_polyphyly_at_species_uses_the_full_epithet(con):
    """Unlike taxon_value, the polyphyly table keys a species on its whole epithet, as
    pltax does: 'Foo bar subsp. baz' and 'Foo bar' are different taxa there, and only
    the subspecies is polyphyletic."""
    struct_table(
        con,
        {"genus": "Foo", "species": "Foo bar subsp. baz_A"},
        {"genus": "Foo", "species": "Foo bar"},
    )
    build_polyphyly(con, "structs", "polyphyly")
    rows = con.execute(
        "SELECT taxon, is_poly FROM polyphyly WHERE rank = 'species' ORDER BY taxon"
    ).fetchall()
    assert rows == [("Foo bar", False), ("Foo bar subsp. baz", True)]


# --- carrying columns through --------------------------------------------------------


def test_parse_lineages_keeps_columns(con):
    """Sources keep the accession, subset and lineage string next to the struct, for
    provenance and for parity with pltax's tables. keep= carries them through
    unchanged, in order, before lin."""
    con.execute(
        """CREATE TABLE src AS SELECT * FROM (VALUES (1, 'x1', 'd__A;p__B_C'))
           t(id, extra, lineage)"""
    )
    parse_lineages(con, "src", "id", "lineage", "parsed", keep=("extra", "lineage"))
    cursor = con.execute("SELECT * FROM parsed")
    assert [d[0] for d in cursor.description] == ["id", "extra", "lineage", "lin"]
    [(id_, extra, lineage, _)] = cursor.fetchall()
    assert (id_, extra, lineage) == (1, "x1", "d__A;p__B_C")
    [struct] = column(con, to_pltax("lin"))
    assert (struct["phylum"], struct["phylum_poly"]) == ("B", "C")


def test_parse_lineages_accepts_a_query_as_its_source(con):
    """Sources parse a corrected lineage computed in a query, without a staging table."""
    parse_lineages(
        con, "(SELECT 1 AS id, 'd__A' AS lineage)", "id", "lineage", "parsed"
    )
    assert column(con, "lin['domain']") == ["A"]


@pytest.mark.parametrize("ranks", [RANKS[1:4], [RANKS[0], RANKS[2]]])
def test_shared_rank_needs_ranks_from_domain_down(ranks):
    """shared_rank finds the most specific shared rank by its position in the full
    rank list, so it would name the wrong rank for ranks that don't start at domain or
    skip one. It refuses them instead."""
    with pytest.raises(ValueError, match="from domain down"):
        shared_rank("t", "id", ranks)


# --- miint's shared lineage schema -----------------------------------------------------


def test_the_lineage_type_is_miints_shared_schema(con):
    """Lineages are miint's shared schema, the type parse_lineage returns and tax2tree
    reads, so they pass between miintax and miint unchanged. DuckDB pads a struct that
    lacks a field instead of failing, so the type is pinned here."""
    shared = con.execute("SELECT typeof(parse_lineage('d__A'))").fetchone()[0]
    assert con.execute(f"SELECT typeof(NULL::{LINEAGE_TYPE})").fetchone()[0] == shared
    parse(con, LINEAGES[0])
    assert column(con, "typeof(lin)") == [shared]


def test_names_are_kept_whole(con):
    """A lineage holds each name as GTDB writes it, suffix included, and the species
    as its binomial; strain is NULL."""
    assert parse(con, LINEAGES[0], form=None) == [
        whole(
            {
                "domain": "a",
                "phylum": "b",
                "class": "c",
                "order": "d_A",
                "family": "e",
                "genus": "f_Y_123",
                "species": "g_Y_123 h_Z_4",
            }
        )
    ]


def test_a_name_miint_cant_split_is_left_out(con):
    """A name that isn't a GTDB label (LTP's 'Bacillota_incertae_sedis', 'Aquipluma.')
    can't be matched with GTDB's names, so its rank is NULL, as pltax's parser left
    it. The ranks around it stay."""
    [parsed] = parse(
        con,
        "Bacteria;Bacillota;Bacillota_incertae_sedis;O;F;Aquipluma.;Aquipluma. foo",
        form=None,
    )
    assert parsed == whole(
        {"domain": "Bacteria", "phylum": "Bacillota", "order": "O", "family": "F"}
    )


def test_fields_after_the_species_are_ignored(con):
    """LTP's lineage has seven ranks; a field after the species (two LTP records had an
    eighth before their corrections) is not a strain."""
    [parsed] = parse(con, "a;b;c;d;e;f;f g;x", form=None)
    assert parsed == whole(
        {
            "domain": "a",
            "phylum": "b",
            "class": "c",
            "order": "d",
            "family": "e",
            "genus": "f",
            "species": "f g",
        }
    )


def test_a_null_lineage_is_a_struct_of_nulls(con):
    """An LTP record without a lineage gets a struct of NULLs, not a NULL struct, so
    it compares as every other lineage does."""
    assert parse(con, None, form=None) == [whole({})]


def test_a_species_naming_another_genus_takes_the_lineages_genus(con):
    """LTP's species sometimes name another genus than their lineage's (AF159453:
    Rhizobium, Pseudorhizobium banfieldiae). The lineage keeps the species as written,
    and writes and matches it with the lineage's genus, as pltax did."""
    [parsed] = parse(con, "B;P;C;O;F;Rhizobium;Pseudorhizobium banfieldiae", form=None)
    assert parsed["species"] == "Pseudorhizobium banfieldiae"
    assert column(con, format_gg2("lin"))[0].endswith(
        "; g__Rhizobium; s__Rhizobium banfieldiae"
    )
    assert column(con, taxon_value("lin", "species")) == ["Rhizobium banfieldiae"]


def test_polyphyly_keys_a_species_with_its_lineages_genus(con):
    """The polyphyly table keys a species as taxon_value matches it, with the
    lineage's genus rather than the genus written in the species, so a record whose
    species names another genus is looked up under the taxon it is matched as."""
    struct_table(
        con, {"genus": "Rhizobium", "species": "Pseudorhizobium banfieldiae_A"}
    )
    build_polyphyly(con, "structs", "polyphyly")
    rows = con.execute(
        "SELECT taxon, is_poly FROM polyphyly WHERE rank = 'species'"
    ).fetchall()
    assert rows == [("Rhizobium banfieldiae", True)]


def test_conflicts_compares_suffixes(con):
    """Two lineages conflict where both have a rank and differ there, a suffix
    included: gA and gA_B are different pieces of a genus. A rank only one has is no
    conflict."""
    struct_table(
        con,
        {"domain": "d", "genus": "gA"},
        {"domain": "d", "genus": "gA_B"},
        {"domain": "d"},
    )
    pairs = con.execute(
        f"""SELECT a.id, b.id, {conflicts("a.lin", "b.lin")}
        FROM structs a, structs b WHERE a.id < b.id ORDER BY ALL"""
    ).fetchall()
    assert pairs == [(0, 1, True), (0, 2, False), (1, 2, False)]


def test_conflicts_compares_a_species_by_its_epithet(con):
    """A species goes by its lineage's genus, not the genus written in it, so at
    species two lineages conflict where their epithets differ, suffix included, and
    not where only the written genus does (AF159453 writes Pseudorhizobium under
    Rhizobium)."""
    struct_table(
        con,
        {"genus": "gA", "species": "gB sX"},
        {"genus": "gA", "species": "gA sX"},
        {"genus": "gA", "species": "gA sX_A"},
    )
    pairs = con.execute(
        f"""SELECT a.id, b.id, {conflicts("a.lin", "b.lin")}
        FROM structs a, structs b WHERE a.id < b.id ORDER BY ALL"""
    ).fetchall()
    assert pairs == [(0, 1, False), (0, 2, True), (1, 2, True)]
