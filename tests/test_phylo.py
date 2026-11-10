"""The polyphyletic pass: an LTP record whose label GTDB splits into pieces (gA sA_A,
gA sA_B) takes the lineage of a piece only where the GG2 tree agrees with its name.

Each LTP record in the tree has one nearest GTDB genome: the nearest one in the smallest
clade around it that holds any. For each rank from species up, a record still without
that rank, whose label is split there, takes its nearest genome's lineage at that rank,
but only if that genome carries the record's label. pltax searched only the genomes of
split labels and could put a record into a piece of its label even where the tree put
it with another taxon; measured against type strains, the agreement rule is right far
more often.
"""

import pytest
from pass_inputs import PLTAX_GTDB, PLTAX_LTP, lin, tables

from miintax.exact import exact_pass
from miintax.phylo import phylo_pass
from miintax.tree import load_tree

# pltax's tree for its polyphyletic tests (test_integrate.py), with GD's branch length
# left open: GD and GE carry two pieces of LC's split species, gC sC.
PLTAX_TREE = (
    "((GA:0.1,LA:0.2):0.3,(GB:0.2,LB:0.1,GC:0.5):0.2,"
    "(GD:{gd},LC:0.2,GE:0.2):0.2,(LD:0.1,LE:0.1):0.1)root;"
)

# The other tests' records: two pieces of gA sA, and the record whose label they split.
FAMILY = "dA;pA;cA;oA;fA"
PIECES = [("G1", f"{FAMILY};gA;gA sA_A"), ("G2", f"{FAMILY};gA;gA sA_B")]
RECORD = ("L1", f"{FAMILY};gA;gA sA")
# What L1 gets without a placement: gA is not split, so the exact pass matches it there.
L1_EXACT = ("genus", "exact", lin(f"{FAMILY};gA"), 1, None)


def run(con, tmp_path, newick, gtdb, ltp, ncbi=()):
    """Run the exact pass, load newick as the tree and run the polyphyletic pass.
    Return ltp_assignment."""
    tables(con, gtdb, ltp, ncbi)
    exact_pass(con)
    path = tmp_path / "tree.nwk"
    path.write_text(newick + "\n")
    load_tree(con, str(path))
    phylo_pass(con)
    return assignment(con)


def assignment(con):
    """ltp_assignment as {id: (rank, method, lin, n_alternatives, matched_gtdb_id)},
    after checking it has one row per id."""
    rows = con.execute(
        "SELECT id, rank, method, lin, n_alternatives, matched_gtdb_id "
        "FROM ltp_assignment"
    ).fetchall()
    result = {row[0]: tuple(row[1:]) for row in rows}
    assert len(result) == len(rows), "ltp_assignment repeats an id"
    return result


def candidates(con):
    """phylo_candidates as sorted (rank, id, taxon, gtdb_id, gtdb_taxon, accepted)."""
    return sorted(
        con.execute(
            "SELECT rank, id, taxon, gtdb_id, gtdb_taxon, accepted FROM phylo_candidates"
        ).fetchall()
    )


def placements(con):
    """phylo_assignment as sorted (id, rank, matched_gtdb_id, lin, n_alternatives)."""
    return sorted(
        con.execute(
            "SELECT id, rank, matched_gtdb_id, lin, n_alternatives "
            "FROM phylo_assignment"
        ).fetchall(),
        key=lambda row: (row[0], row[1]),
    )


@pytest.mark.parametrize(
    "gd, piece, nearest",
    [
        # GD is nearest LC: 0.21 against GE's 0.4.
        (0.01, "gC sC_B", "GD"),
        # GE is nearest LC: 0.4 against GD's 1.2. pltax gave sC_B here, because its
        # search compared children by the distance below them and ignored the edges
        # to them.
        (1.0, "gC sC_C", "GE"),
    ],
)
def test_pltax_polyphyletic_pass(con, tmp_path, gd, piece, nearest):
    """pltax's own tests of its polyphyletic pass (LC_to_GD and LC_to_GE), on its
    tree. LC's species is split into gC sC_A, gC sC_B and gC sC_C, so the exact pass
    matched it only at genus, and an exact genus match still leaves the species open.
    LC takes the piece of its nearest genome, which carries its label. Its clade holds
    two pieces, so n_alternatives is 2. The other records keep their exact matches.

    With GD's branch at 1.0, pltax expected sC_B, which GD carries though GE is
    nearer. This test expects the nearest genome instead, as the user approved."""
    result = run(con, tmp_path, PLTAX_TREE.format(gd=gd), PLTAX_GTDB, PLTAX_LTP)
    assert result == {
        "LA": ("species", "exact", lin("dA;pXA;cA;oA;fA;gA;gA sA"), 1, None),
        "LB": ("species", "exact", lin("dA;pXB;cB;oB;fB;gB_A;gB_A sB"), 1, None),
        "LC": (
            "species",
            "phylogenetic",
            lin(f"dA;pXB;cB;oB;fB;gC;{piece}"),
            2,
            nearest,
        ),
        "LD": ("genus", "exact", lin("dA;pXB;cB;oB;fB;gC"), 1, None),
        "LE": ("order", "exact", lin("dA;pXB;cB;oB"), 1, None),
    }


@pytest.mark.parametrize(
    "other, other_taxon",
    [
        # Another split label.
        (f"{FAMILY};gA;gA sZ_A", "gA sZ"),
        # A label GTDB doesn't split. pltax never searched such genomes, so it found
        # G1 or G2 further away and placed L1 in their piece.
        (f"{FAMILY};gB;gB sB", "gB sB"),
        # No label at the rank.
        (f"{FAMILY};gB", None),
    ],
)
def test_a_record_whose_nearest_genome_has_another_label_is_not_placed(
    con, tmp_path, other, other_taxon
):
    """L1's nearest genome, G3, does not carry L1's species label, so the tree and the
    name disagree, and neither piece of gA sA can be trusted. Usually GTDB has moved
    the species to another genus. L1 keeps its exact match, and the conflict is kept
    in phylo_candidates."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;",
        [*PIECES, ("G3", other)],
        [RECORD],
    )
    assert result == {"L1": L1_EXACT}
    assert candidates(con) == [("species", "L1", "gA sA", "G3", other_taxon, False)]
    assert placements(con) == []


def test_a_conflict_at_species_can_agree_at_genus(con, tmp_path):
    """Both L1's species and its genus are split. Its nearest genome, G3, is in
    another species (gA sZ) but in a piece of its genus (gA_A), so L1 is placed at
    genus, in G3's piece."""
    gtdb = [
        ("G1", f"{FAMILY};gA_A;gA_A sA_A"),
        ("G2", f"{FAMILY};gA_B;gA_B sA_B"),
        ("G3", f"{FAMILY};gA_A;gA_A sZ"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;",
        gtdb,
        [RECORD],
    )
    assert result == {
        "L1": ("genus", "phylogenetic", lin(f"{FAMILY};gA_A"), 1, "G3"),
    }
    assert candidates(con) == [
        ("genus", "L1", "gA", "G3", "gA", True),
        ("species", "L1", "gA sA", "G3", "gA sZ", False),
    ]


def test_the_smallest_clade_holding_a_genome_beats_a_nearer_genome(con, tmp_path):
    """L1's sister G1 is 5.1 away, and G2, outside their clade, is 0.3 away. The
    nearest genome is looked for in the smallest clade around the record that holds
    one, so L1 takes G1's piece: the tree puts L1 with G1 whatever the branch
    lengths."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:5.0):0.1,G2:0.1)root;",
        PIECES,
        [RECORD],
    )
    assert result == {
        "L1": ("species", "phylogenetic", lin(f"{FAMILY};gA;gA sA_A"), 1, "G1"),
    }


def test_n_alternatives_counts_the_pieces_in_the_clade(con, tmp_path):
    """L1's clade holds two pieces of its label (sA_A in G1 and G4, sA_B in G2), so
    which piece it belongs to is uncertain: n_alternatives is 2. L2's clade holds one
    piece in two genomes: 1. Genomes with other labels (G6) and pieces outside the
    clade (G3, G5 for L1) don't count. Placements in mixed clades are right only about
    half the time, against type strains."""
    gtdb = [
        ("G1", f"{FAMILY};gA;gA sA_A"),
        ("G2", f"{FAMILY};gA;gA sA_B"),
        ("G3", f"{FAMILY};gA;gA sA_C"),
        ("G4", f"{FAMILY};gA;gA sA_A"),
        ("G5", f"{FAMILY};gA;gA sA_C"),
        ("G6", f"{FAMILY};gB;gB sB"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,(G1:0.1,G2:0.3,G4:0.2,G6:0.4):0.1):0.1,"
        "(L2:0.1,G3:0.1,G5:0.2):0.1)root;",
        gtdb,
        [RECORD, ("L2", f"{FAMILY};gA;gA sA")],
    )
    assert result == {
        "L1": ("species", "phylogenetic", lin(f"{FAMILY};gA;gA sA_A"), 2, "G1"),
        "L2": ("species", "phylogenetic", lin(f"{FAMILY};gA;gA sA_C"), 1, "G3"),
    }


def test_an_exact_species_match_is_not_placed_again(con, tmp_path):
    """L1's species, gA sA, is split, but NCBI lists gQ sQ as a synonym and GTDB
    doesn't split gQ sQ, so the exact pass matched L1 at species. A record with its
    species matched is resolved there, even by a synonym, so its nearer genome G1
    doesn't override the match. A species name is tied to its type strain, so a
    species synonym names the same organism: such matches agree with type strains
    713 times in 714."""
    gtdb = [*PIECES, ("G3", "dA;pA;cA;oA;fQ;gQ;gQ sQ")]
    ncbi = [
        (7, "gA sA", "scientific name", "species"),
        (7, "gQ sQ", "synonym", "species"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,(G2:0.1,G3:0.1):0.1)root;",
        gtdb,
        [RECORD],
        ncbi,
    )
    assert result == {
        "L1": ("species", "ncbi_synonym", lin("dA;pA;cA;oA;fQ;gQ;gQ sQ"), 1, None),
    }
    assert candidates(con) == []


# L1's genus, gA, is split, and NCBI lists gQ as another name of the same genus. GTDB
# doesn't split gQ, so the exact pass matches L1 to gQ, at genus.
SYNONYM_GTDB = [
    ("G1", f"{FAMILY};gA_A;gA_A sX"),
    ("G2", f"{FAMILY};gA_B;gA_B sY"),
    ("G3", "dA;pA;cA;oA;fQ;gQ;gQ sQ"),
]
SYNONYM_NCBI = [
    (9, "gA", "scientific name", "genus"),
    (9, "gQ", "synonym", "genus"),
]
SYNONYM_RECORD = ("L1", f"{FAMILY};gA;gA sZ")


def test_a_genus_synonym_match_yields_to_the_tree(con, tmp_path):
    """A genus synonym is a judgment about which species a genus holds, and where GTDB
    splits the genus it usually names a piece the record isn't in: against type
    strains, such matches were right for 0 of 11 records whose nearest genome carries
    a piece of their own genus, and the tree for 10. So a synonym match above species
    doesn't resolve its rank: L1's nearest genome, G1, carries gA, and L1 is placed in
    G1's piece."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,(G2:0.1,G3:0.1):0.1)root;",
        SYNONYM_GTDB,
        [SYNONYM_RECORD],
        SYNONYM_NCBI,
    )
    assert result == {
        "L1": ("genus", "phylogenetic", lin(f"{FAMILY};gA_A"), 1, "G1"),
    }
    assert candidates(con) == [("genus", "L1", "gA", "G1", "gA", True)]


def test_a_genus_synonym_match_stands_where_the_tree_disagrees(con, tmp_path):
    """L1's nearest genome, G3, is in gQ, the synonym's genus, not in a piece of gA. The
    tree doesn't place L1 in its own genus, so the synonym match stands, and the
    conflict is kept in phylo_candidates. The ranks above the match (L1's family) stay
    resolved by it."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;",
        SYNONYM_GTDB,
        [SYNONYM_RECORD],
        SYNONYM_NCBI,
    )
    assert result == {
        "L1": ("genus", "ncbi_synonym", lin("dA;pA;cA;oA;fQ;gQ"), 1, None),
    }
    assert candidates(con) == [("genus", "L1", "gA", "G3", "gQ", False)]


def test_ranks_run_from_species_up(con, tmp_path):
    """L1's species and genus are both split. Placed at species, L1 is resolved, so it
    is not a candidate at genus, and it has one placement."""
    gtdb = [
        ("G1", f"{FAMILY};gA_A;gA_A sA_A"),
        ("G2", f"{FAMILY};gA_B;gA_B sA_B"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,G2:0.1)root;",
        gtdb,
        [RECORD],
    )
    placed = lin(f"{FAMILY};gA_A;gA_A sA_A")
    assert result == {"L1": ("species", "phylogenetic", placed, 1, "G1")}
    assert candidates(con) == [("species", "L1", "gA sA", "G1", "gA sA", True)]
    assert placements(con) == [("L1", "species", "G1", placed, 1)]


def test_a_candidate_outside_the_tree_is_counted_and_not_placed(con, tmp_path):
    """L2 carries a split label but isn't in the tree, so it has no nearest genome. It
    is still a candidate, so the per-rank counts show it, and it keeps its exact
    match."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,G2:0.1)root;",
        PIECES,
        [RECORD, ("L2", f"{FAMILY};gA;gA sA")],
    )
    assert result == {
        "L1": ("species", "phylogenetic", lin(f"{FAMILY};gA;gA sA_A"), 1, "G1"),
        "L2": L1_EXACT,
    }
    assert candidates(con) == [
        ("species", "L1", "gA sA", "G1", "gA sA", True),
        ("species", "L2", "gA sA", None, None, False),
    ]


def test_a_label_split_only_outside_the_tree_makes_no_candidates(con, tmp_path):
    """No genome in the tree carries gA sA, so the tree can't place L1 in a piece of
    it, and L1 isn't a candidate, as in pltax."""
    result = run(
        con,
        tmp_path,
        "(L1:0.1,G3:0.1)root;",
        [*PIECES, ("G3", f"{FAMILY};gB;gB sB")],
        [RECORD],
    )
    assert result == {"L1": L1_EXACT}
    assert candidates(con) == []


def test_a_genome_with_two_gtdb_rows_counts_both(con, tmp_path):
    """GTDB can list one genome twice (the RS_ and GB_ versions of an assembly, or a
    genome in both qc_failed and the metadata), here under two pieces of gA sA. pltax
    would have placed L1 twice. miintax takes the lineage whose GG2 string sorts first
    and counts both as alternatives."""
    gtdb = [
        ("G1", f"{FAMILY};gA;gA sA_B"),
        ("G1", f"{FAMILY};gA;gA sA_A"),
        ("G2", f"{FAMILY};gB;gB sB"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,G2:0.1)root;",
        gtdb,
        [RECORD],
    )
    assert result == {
        "L1": ("species", "phylogenetic", lin(f"{FAMILY};gA;gA sA_A"), 2, "G1"),
    }


def test_a_tie_goes_to_the_smallest_name_and_is_counted(con, tmp_path):
    """G1 and G2 are equally near L1 (0.375; the lengths are exact in binary). miint
    breaks the tie by name, so L1 takes G1, even though G2's lineage sorts first.
    nearest_genome keeps n_tied, and n_alternatives shows that the clade holds two
    pieces."""
    result = run(
        con,
        tmp_path,
        "((L1:0.125,G1:0.25,G2:0.25):0.5,G3:0.5)root;",
        [
            ("G1", f"{FAMILY};gA;gA sA_B"),
            ("G2", f"{FAMILY};gA;gA sA_A"),
            ("G3", f"{FAMILY};gB;gB sB"),
        ],
        [RECORD],
    )
    assert result == {
        "L1": ("species", "phylogenetic", lin(f"{FAMILY};gA;gA sA_B"), 2, "G1"),
    }
    # Postorder: L1 0, G1 1, G2 2, their clade 3, G3 4, the root 5.
    nearest = con.execute(
        "SELECT id, gtdb_id, distance, n_tied, lca_index FROM nearest_genome"
    ).fetchall()
    assert nearest == [("L1", "G1", 0.375, 2, 3)]


def test_a_record_without_a_match_has_an_empty_assignment(con, tmp_path):
    """ltp_assignment has a row for every LTP record. One that neither pass matched
    has NULLs, so the output step can tell it apart from a missing record."""
    result = run(
        con,
        tmp_path,
        "(L1:0.1,G1:0.1)root;",
        [("G1", f"{FAMILY};gA;gA sA")],
        [("L1", "dZ;pZ;cZ;oZ;fZ;gZ;gZ sZ")],
    )
    assert result == {"L1": (None, None, None, None, None)}


def test_the_polyphyletic_pass_keeps_its_tables(con, tmp_path):
    """Each step of the pass is a table that stays in the database, with the columns
    the output step and anyone inspecting a run rely on."""
    run(con, tmp_path, PLTAX_TREE.format(gd=0.01), PLTAX_GTDB, PLTAX_LTP)
    expected = {
        "nearest_genome": ["id", "gtdb_id", "distance", "n_tied", "lca_index"],
        "phylo_candidates": [
            "rank",
            "id",
            "taxon",
            "gtdb_id",
            "gtdb_taxon",
            "accepted",
        ],
        "phylo_assignment": ["id", "rank", "matched_gtdb_id", "lin", "n_alternatives"],
        "ltp_assignment": [
            "id",
            "lin",
            "method",
            "rank",
            "n_alternatives",
            "matched_gtdb_id",
        ],
    }
    for table, columns in expected.items():
        found = con.execute(
            "SELECT column_name FROM information_schema.columns "
            "WHERE table_name = ? ORDER BY ordinal_position",
            [table],
        ).fetchall()
        assert [row[0] for row in found] == columns, table
    # Every LTP record in the tree has its nearest genome, candidate or not.
    searched = con.execute("SELECT id FROM nearest_genome ORDER BY id").fetchall()
    assert [row[0] for row in searched] == ["LA", "LB", "LC", "LD", "LE"]
