"""The exact pass: each LTP record takes the GTDB lineage of its most specific taxon,
matched by name or through an NCBI synonym, cut below the matched rank.

This is a faithful port of pltax's ltp_into_gtdb_exact, computed with set operations
instead of a loop over ranks. Where pltax picked arbitrarily among several GTDB
lineages, miintax picks the one whose GG2 string sorts first and records how many there
were as n_alternatives, so the ambiguity stays visible.
"""

import pytest

from miintax.constants import RANKS, SPECIES, TAGS
from miintax.exact import exact_pass
from miintax.lineage import POLY, parse_lineages

# The GTDB and LTP records of pltax's test_ltp_into_gtdb_exact (test_integrate.py).
PLTAX_GTDB = [
    # The species matches exactly.
    ("GA", "dA;pXA;cA;oA;fA;gA;gA sA"),
    # The genus label is polyphyletic but the species is not, so the species matches.
    ("GB", "dA;pXB;cB;oB;fB;gB_A;gB_A sB"),
    # The species is polyphyletic, so LC matches at genus.
    ("GC", "dA;pXB;cB;oB;fB;gC;gC sC_A"),
    ("GD", "dA;pXB;cB;oB;fB;gC;gC sC_B"),
    ("GE", "dA;pXB;cB;oB;fB;gC;gC sC_C"),
]
PLTAX_LTP = [
    ("LA", "dA;pA;cA;oA;fA;gA;gA sA"),
    ("LB", "dA;pB;cB;oB;fB;gB;gB sB"),
    ("LC", "dA;pB;cB;oB;fB;gC;gC sC"),
    # No species match in GTDB.
    ("LD", "dA;pB;cB;oB;fB;gC;gC sD"),
    # No family match in GTDB.
    ("LE", "dA;pB;cB;oB;fX;gX;gX sX"),
]


def lin(lineage):
    """The lineage struct of a lineage string, written out here rather than parsed by
    the code under test. Labels run from domain down, tagged or not; '_X' is a suffix;
    the species is 'genus epithet'. Ranks past the end are NULL."""
    struct = {name: None for rank in RANKS for name in (rank, POLY[rank])}
    for rank, label in zip(RANKS, lineage.split(";"), strict=False):
        label = label.removeprefix(TAGS[rank])
        if rank == SPECIES:
            label = label.split(" ", 1)[1]
        base, _, poly = label.partition("_")
        struct[rank] = base
        struct[POLY[rank]] = poly or None
    return struct


def tables(con, gtdb, ltp, ncbi=()):
    """Create the exact pass's inputs: gtdb_lineage and ltp_lineage from
    (id, lineage string) pairs, parsed as pltax parsed them, and ncbi_names from
    (taxid, name, name_class, rank) rows, with load_ncbi's column types."""
    for table, rows in (("gtdb_lineage", gtdb), ("ltp_lineage", ltp)):
        con.execute(f"CREATE TABLE {table}_text (id VARCHAR, lineage VARCHAR)")
        con.executemany(f"INSERT INTO {table}_text VALUES (?, ?)", list(rows))
        parse_lineages(con, f"{table}_text", "id", "lineage", table, keep=("lineage",))
    con.execute(
        "CREATE TABLE ncbi_names "
        "(taxid BIGINT, name VARCHAR, name_class VARCHAR, rank VARCHAR)"
    )
    if ncbi:
        con.executemany("INSERT INTO ncbi_names VALUES (?, ?, ?, ?)", list(ncbi))


def assignment(con):
    """exact_assignment as {id: (rank, method, lin, n_alternatives)}."""
    rows = con.execute(
        "SELECT id, rank, method, lin, n_alternatives FROM exact_assignment"
    ).fetchall()
    return {row[0]: tuple(row[1:]) for row in rows}


def run(con, gtdb, ltp, ncbi=()):
    """Run the exact pass on the given records and return its assignment."""
    tables(con, gtdb, ltp, ncbi)
    exact_pass(con)
    return assignment(con)


def candidates(con, id_):
    """id_'s rows in exact_candidates as sorted (rank, method, n_alternatives)."""
    return sorted(
        con.execute(
            "SELECT rank, method, n_alternatives FROM exact_candidates WHERE id = ?",
            [id_],
        ).fetchall()
    )


def test_pltax_exact_pass(con):
    """pltax's own test of its exact pass: each record takes the GTDB lineage of its
    most specific monophyletic taxon, with everything below that rank removed. LB keeps
    GTDB's genus suffix because its species matched; LC and LD fall back to the genus
    because the species is polyphyletic or absent; LE falls back to the order."""
    assert run(con, PLTAX_GTDB, PLTAX_LTP) == {
        "LA": ("species", "exact", lin("dA;pXA;cA;oA;fA;gA;gA sA"), 1),
        "LB": ("species", "exact", lin("dA;pXB;cB;oB;fB;gB_A;gB_A sB"), 1),
        "LC": ("genus", "exact", lin("dA;pXB;cB;oB;fB;gC"), 1),
        "LD": ("genus", "exact", lin("dA;pXB;cB;oB;fB;gC"), 1),
        "LE": ("order", "exact", lin("dA;pXB;cB;oB"), 1),
    }


def test_the_lineage_is_cut_below_the_matched_rank(con):
    """A record gets the GTDB lineage only down to the rank it matched at: the ranks
    below it and their suffixes are NULL, because nothing below was matched and they
    may be polyphyletic. Suffixes above the matched rank are GTDB's and are kept."""
    result = run(
        con,
        [("G1", "dA;pA_B;cA;oA;fA;gA_C;gA_C sA_D")],
        [("L1", "dA;pZ;cZ;oZ;fA;gZ;gZ sZ")],
    )
    assert result == {"L1": ("family", "exact", lin("dA;pA_B;cA;oA;fA"), 1)}


def test_a_polyphyletic_label_is_not_matched_exactly(con):
    """A label that GTDB splits (gX and gX_A) can't say which part a record belongs
    to, so the record matches at the next rank up instead. Placing it inside the
    split label is the polyphyletic pass's job."""
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fA;gX;gX sX"),
            ("G2", "dA;pA;cA;oA;fA;gX_A;gX_A sY"),
        ],
        [("L1", "dA;pA;cA;oA;fA;gX;gX sZ")],
    )
    assert result == {"L1": ("family", "exact", lin("dA;pA;cA;oA;fA"), 1)}


def test_a_label_with_two_parent_lineages_counts_both(con):
    """GTDB can carry one species under two lineages (stale qc_failed records, such as
    Agathobacter faecis under p__Bacillota_A and p__Bacillota). pltax kept an arbitrary
    one; miintax keeps the one whose GG2 string sorts first and records that there
    were 2."""
    # pltax defect D1: changes in M9
    tail = "c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__Agathobacter"
    species = "s__Agathobacter faecis"
    result = run(
        con,
        [
            ("G1", f"d__Bacteria;p__Bacillota_A;{tail};{species}"),
            ("G2", f"d__Bacteria;p__Bacillota;{tail};{species}"),
        ],
        [("L1", f"d__Bacteria;p__Firmicutes;{tail};{species}")],
    )
    # 'p__Bacillota;' sorts before 'p__Bacillota_A;'.
    expected = lin(f"d__Bacteria;p__Bacillota;{tail};{species}")
    assert result == {"L1": ("species", "exact", expected, 2)}


def test_alternatives_are_counted_after_cutting(con):
    """Two GTDB genomes in one genus but different species give one genus-level
    lineage once cut below the genus, so a genus match is not ambiguous."""
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fA;gA;gA sA"),
            ("G2", "dA;pA;cA;oA;fA;gA;gA sB"),
        ],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sZ")],
    )
    assert result == {"L1": ("genus", "exact", lin("dA;pA;cA;oA;fA;gA"), 1)}


def test_alternatives_that_format_the_same_still_count(con):
    """Alternatives are distinct lineage structs, so a difference the GG2 string
    doesn't show, such as an infraspecific epithet, still counts. This errs towards
    flagging ambiguity. The struct breaks the tie between equal GG2 strings."""
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fA;gA;gA sA subsp. x"),
            ("G2", "dA;pA;cA;oA;fA;gA;gA sA"),
        ],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sA")],
    )
    assert result == {"L1": ("species", "exact", lin("dA;pA;cA;oA;fA;gA;gA sA"), 2)}


def test_a_single_synonym_match(con):
    """A label GTDB doesn't use can still match through NCBI: any other name of the
    NCBI taxon carrying it, at the same rank, that is a monophyletic GTDB label."""
    result = run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gNew;gNew sA")],
        [("L1", "dA;pA;cA;oA;fA;gOld;gOld sZ")],
        [
            (7, "gNew", "scientific name", "genus"),
            (7, "gOld", "synonym", "genus"),
        ],
    )
    assert result == {"L1": ("genus", "ncbi_synonym", lin("dA;pA;cA;oA;fA;gNew"), 1)}


def test_synonyms_that_are_different_gtdb_taxa_count_both(con):
    """Pseudomonas is polyphyletic in GTDB, so it can't match exactly, but its NCBI
    taxon's other names include Chryseomonas and Serpens, both monophyletic GTDB
    genera. pltax picked one arbitrarily, which made 222 Pseudomonas records flip
    between runs; miintax picks the one whose GG2 string sorts first and records that
    there were 2."""
    # pltax defect D3: changes in M9
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fP;Pseudomonas;Pseudomonas sA"),
            ("G2", "dA;pA;cA;oA;fP;Pseudomonas_E;Pseudomonas_E sB"),
            ("G3", "dA;pA;cA;oA;fP;Serpens;Serpens sC"),
            ("G4", "dA;pA;cA;oA;fP;Chryseomonas;Chryseomonas sD"),
        ],
        [("L1", "dA;pA;cA;oA;fP;Pseudomonas;Pseudomonas aeruginosa")],
        [
            (286, "Pseudomonas", "scientific name", "genus"),
            (286, "Serpens", "synonym", "genus"),
            (286, "Chryseomonas", "synonym", "genus"),
        ],
    )
    expected = lin("dA;pA;cA;oA;fP;Chryseomonas")
    assert result == {"L1": ("genus", "ncbi_synonym", expected, 2)}


def test_an_exact_match_beats_a_synonym_at_the_same_rank(con):
    """pltax tried synonyms only for records with no exact match at the rank, so an
    exact match wins and the synonym's other candidates don't count against it."""
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fA;gA;gA sA"),
            ("G2", "dA;pA;cA;oA;fA;gB;gB sB"),
        ],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sZ")],
        [
            (7, "gA", "scientific name", "genus"),
            (7, "gB", "synonym", "genus"),
        ],
    )
    assert result == {"L1": ("genus", "exact", lin("dA;pA;cA;oA;fA;gA"), 1)}


def test_a_synonym_at_a_more_specific_rank_beats_an_exact_match(con):
    """pltax went from species up and stopped at the first rank with any match, so a
    species synonym wins over an exact genus match."""
    result = run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gA;gA sNew")],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sOld")],
        [
            (9, "gA sNew", "scientific name", "species"),
            (9, "gA sOld", "synonym", "species"),
        ],
    )
    expected = lin("dA;pA;cA;oA;fA;gA;gA sNew")
    assert result == {"L1": ("species", "ncbi_synonym", expected, 1)}


@pytest.mark.parametrize(
    "ncbi_rank, expected",
    [
        ("superkingdom", {}),
        ("domain", {"L1": ("domain", "ncbi_synonym", lin("Bacteria"), 1)}),
    ],
)
def test_synonyms_use_the_rank_string_literally(con, ncbi_rank, expected):
    """A synonym counts only when NCBI's rank name equals the rank being matched.
    Taxdumps from before 2025 call the domain rank 'superkingdom', so with them no
    record ever matches a domain through a synonym."""
    # pltax defect D14: changes in M13
    result = run(
        con,
        [("G1", "Bacteria;pA;cA;oA;fA;gA;gA sA")],
        [("L1", "Eubacteria;pZ;cZ;oZ;fZ;gZ;gZ sZ")],
        [
            (2, "Bacteria", "scientific name", ncbi_rank),
            (2, "Eubacteria", "synonym", ncbi_rank),
        ],
    )
    assert result == expected


@pytest.mark.parametrize(
    "ltp_class, gtdb_class",
    [
        ("synonym", "scientific name"),
        ("scientific name", "synonym"),
        ("scientific name", "includes"),
        ("in-part", "scientific name"),
        ("misspelling", "equivalent name"),
    ],
)
def test_synonyms_of_any_name_class_count(con, ltp_class, gtdb_class):
    """pltax linked names through any NCBI name class, not only synonyms, so the LTP
    label and the GTDB label can each be any kind of name of the taxon."""
    result = run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gNew;gNew sA")],
        [("L1", "dA;pA;cA;oA;fA;gOld;gOld sZ")],
        [
            (7, "gNew", gtdb_class, "genus"),
            (7, "gOld", ltp_class, "genus"),
        ],
    )
    assert result == {"L1": ("genus", "ncbi_synonym", lin("dA;pA;cA;oA;fA;gNew"), 1)}


def test_names_match_case_sensitively(con):
    """Labels and NCBI names are compared exactly, as pltax compared them, so a name
    that differs only in case doesn't link a record to a GTDB taxon."""
    result = run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gNew;gNew sA")],
        [("L1", "dA;pA;cA;oA;fA;gold;gold sZ")],
        [
            (7, "gNew", "scientific name", "genus"),
            (7, "gOld", "synonym", "genus"),
        ],
    )
    assert result == {"L1": ("family", "exact", lin("dA;pA;cA;oA;fA"), 1)}


def test_a_records_own_name_is_not_a_synonym_candidate(con):
    """Every NCBI taxon has the record's own name among its names. Reaching the
    record's own exact match through it adds nothing, and would make every exact match
    look like a synonym match as well, so only the taxon's other names count."""
    run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gA;gA sA")],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sZ")],
        [(7, "gA", "scientific name", "genus")],
    )
    ranks = con.execute(
        "SELECT DISTINCT rank FROM exact_candidates "
        "WHERE id = 'L1' AND method = 'ncbi_synonym'"
    )
    assert ranks.fetchall() == []


def test_other_names_come_from_the_same_rank(con):
    """pltax took a taxon's other names only from NCBI names at the rank being
    matched. load_ncbi gives every name its node's rank, so this can't differ there, but
    a names table from elsewhere could have a name at another rank."""
    result = run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gNew;gNew sA")],
        [("L1", "dA;pA;cA;oA;fA;gOld;gOld sZ")],
        [
            (7, "gOld", "scientific name", "genus"),
            (7, "gNew", "synonym", "family"),
        ],
    )
    assert result == {"L1": ("family", "exact", lin("dA;pA;cA;oA;fA"), 1)}


def test_null_never_matches(con):
    """A rank a record doesn't have can't match a GTDB record that lacks it too: L1
    has no genus and L2 no species, so neither matches G2 or G3 there."""
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fA;gA;gA sA"),
            ("G2", "dB;pB;cB;oB;fB"),
            ("G3", "dA;pA;cA;oA;fA;gA"),
        ],
        [
            ("L1", "dA;pA;cA;oA;fA"),
            ("L2", "dA;pA;cA;oA;fA;gA"),
        ],
    )
    assert result == {
        "L1": ("family", "exact", lin("dA;pA;cA;oA;fA"), 1),
        "L2": ("genus", "exact", lin("dA;pA;cA;oA;fA;gA"), 1),
    }
    ranks = con.execute("SELECT DISTINCT rank FROM exact_candidates WHERE id = 'L1'")
    assert {row[0] for row in ranks.fetchall()} == set(RANKS[:5])


def test_unassigned_records_have_no_assignment(con):
    """A record that matches nothing at any rank has no row in exact_assignment, and
    no candidates, so the next pass can tell it apart from an assigned one."""
    result = run(
        con,
        [("G1", "dA;pA;cA;oA;fA;gA;gA sA")],
        [
            ("L1", "dZ;pZ;cZ;oZ;fZ;gZ;gZ sZ"),
            ("L2", "dA;pA;cA;oA;fA;gA;gA sA"),
        ],
    )
    assert set(result) == {"L2"}
    assert candidates(con, "L1") == []


def test_every_candidate_is_kept(con):
    """exact_candidates holds every match at every rank, by either method, each counted
    on its own, not only the winning one. Choosing between them differently is
    future policy work, and needs them all."""
    result = run(
        con,
        [
            ("G1", "dA;pA;cA;oA;fA;gA;gA sA"),
            ("G2", "dA;pB;cA;oX;fX;gX;gX sX"),
        ],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sA")],
        [
            (7, "gA", "scientific name", "genus"),
            (7, "gX", "synonym", "genus"),
        ],
    )
    assert result == {"L1": ("species", "exact", lin("dA;pA;cA;oA;fA;gA;gA sA"), 1)}
    assert candidates(con, "L1") == [
        ("class", "exact", 2),
        ("class", "exact", 2),
        ("domain", "exact", 1),
        ("family", "exact", 1),
        ("genus", "exact", 1),
        ("genus", "ncbi_synonym", 1),
        ("order", "exact", 1),
        ("phylum", "exact", 1),
        ("species", "exact", 1),
    ]


def test_the_exact_pass_keeps_its_tables(con):
    """Each step of the exact pass is a table that stays in the database, with the
    columns later passes and anyone inspecting a run rely on."""
    run(con, PLTAX_GTDB, PLTAX_LTP)
    expected = {
        "polyphyly": ["rank", "taxon", "is_poly"],
        "monophyletic": ["rank", "taxon", "lin"],
        "ltp_taxa": ["id", "rank", "taxon"],
        "exact_candidates": ["id", "rank", "method", "lin", "n_alternatives"],
        "exact_assignment": ["id", "rank", "method", "lin", "n_alternatives"],
    }
    for table, columns in expected.items():
        found = con.execute(
            "SELECT column_name FROM information_schema.columns "
            "WHERE table_name = ? ORDER BY ordinal_position",
            [table],
        ).fetchall()
        assert [row[0] for row in found] == columns, table


def test_a_gtdb_lineage_without_a_domain_raises(con):
    """The set-based pass equals pltax's loop only if every matched GTDB lineage has a
    domain: pltax took a NULL domain to mean "not matched yet". A GTDB record without
    one is refused, by id."""
    tables(
        con,
        [
            ("G1", ";pA;cA;oA;fA;gA;gA sA"),
            ("G2", "dA;pA;cA;oA;fA;gA;gA sA"),
        ],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sA")],
    )
    with pytest.raises(ValueError, match="without a domain: G1"):
        exact_pass(con)


def test_ltp_rows_without_an_id_raise(con):
    """An LTP record without an id can't be joined to anything later, and pltax's join
    dropped it silently. It is refused instead."""
    tables(
        con,
        [("G1", "dA;pA;cA;oA;fA;gA;gA sA")],
        [
            ("L1", "dA;pA;cA;oA;fA;gA;gA sA"),
            (None, "dA;pA;cA;oA;fA;gA;gA sB"),
        ],
    )
    with pytest.raises(ValueError, match="1 rows without an id"):
        exact_pass(con)


def test_duplicate_ltp_ids_raise(con):
    """pltax's join required one row per LTP id. A duplicated id would get two
    assignments, so it is refused, by id."""
    tables(
        con,
        [("G1", "dA;pA;cA;oA;fA;gA;gA sA")],
        [
            ("L1", "dA;pA;cA;oA;fA;gA;gA sA"),
            ("L1", "dA;pA;cA;oA;fA;gA;gA sB"),
        ],
    )
    with pytest.raises(ValueError, match="duplicate ids: L1"):
        exact_pass(con)
