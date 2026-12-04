"""The polyphyletic pass: an LTP record whose label GTDB splits into pieces (gA sA_A,
gA sA_B) takes the lineage of a piece only where the GG2 tree agrees with its name.

Each LTP record in the tree has one nearest GTDB genome: the nearest one in the smallest
clade around it that holds any. For each rank from species up, a record still without
that rank, whose label is split there, takes its nearest genome's lineage at that rank,
but only if that genome carries the record's label. pltax searched only the genomes of
split labels and could put a record into a piece of its label even where the tree put
it with another taxon; measured against type strains, the agreement rule is right far
more often.

Last, a record of a genus GTDB splits, which its names and the tree leave above genus,
takes the genus's consensus parent: the ranks all GTDB genomes of the genus share.
"""

import pytest
from pass_inputs import PLTAX_GTDB, PLTAX_LTP, PLTAX_TREE, lin, run_passes

# The other tests' records: two pieces of gA sA, and the record whose label they split.
FAMILY = "dA;pA;cA;oA;fA"
PIECES = [("G1", f"{FAMILY};gA;gA sA_A"), ("G2", f"{FAMILY};gA;gA sA_B")]
RECORD = ("L1", f"{FAMILY};gA;gA sA")
# What L1 gets without a placement: gA is not split, so the exact pass matches it there.
L1_EXACT = ("genus", "exact", lin(f"{FAMILY};gA"), 1, None)
# What L1 gets where its nearest genome is in another genus of its family: the tree
# contradicts its genus, so the match is cut to the family.
L1_FAMILY = ("family", "exact", lin(FAMILY), 1, None)


def run(con, tmp_path, newick, gtdb, ltp, ncbi=()):
    """Run the passes (see run_passes) and return name_assignment."""
    run_passes(con, tmp_path, newick, gtdb, ltp, ncbi)
    return assignment(con)


def assignment(con):
    """name_assignment as {id: (rank, method, lin, n_alternatives, matched_gtdb_id)},
    after checking it has one row per id."""
    rows = con.execute(
        "SELECT id, rank, method, lin, n_alternatives, matched_gtdb_id "
        "FROM name_assignment"
    ).fetchall()
    result = {row[0]: tuple(row[1:]) for row in rows}
    assert len(result) == len(rows), "name_assignment repeats an id"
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
    "other, other_taxon, expected",
    [
        # Another split label, in L1's genus: L1 keeps its exact genus match.
        (f"{FAMILY};gA;gA sZ_A", "gA sZ", L1_EXACT),
        # A label GTDB doesn't split. pltax never searched such genomes, so it found
        # G1 or G2 further away and placed L1 in their piece. G3 is in gB, so the tree
        # contradicts L1's genus too, and its match is cut to their family.
        (f"{FAMILY};gB;gB sB", "gB sB", L1_FAMILY),
        # No label at the rank, and again in gB.
        (f"{FAMILY};gB", None, L1_FAMILY),
    ],
)
def test_a_record_whose_nearest_genome_has_another_label_is_not_placed(
    con, tmp_path, other, other_taxon, expected
):
    """L1's nearest genome, G3, does not carry L1's species label, so the tree and the
    name disagree, and neither piece of gA sA can be trusted. Usually GTDB has moved
    the species to another genus. L1 keeps its exact match where G3 is in its genus,
    and is cut to their family where G3 is in another; the conflict is kept in
    phylo_candidates."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;",
        [*PIECES, ("G3", other)],
        [RECORD],
    )
    assert result == {"L1": expected}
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
    it, and L1 isn't a candidate, as in pltax. Its nearest genome, G3, is in gB, so
    its genus match is cut to their family."""
    result = run(
        con,
        tmp_path,
        "(L1:0.1,G3:0.1)root;",
        [*PIECES, ("G3", f"{FAMILY};gB;gB sB")],
        [RECORD],
    )
    assert result == {"L1": L1_FAMILY}
    assert candidates(con) == []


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
    """name_assignment has a row for every LTP record. One that neither pass matched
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
        "name_assignment": [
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


# --- the consensus parent --------------------------------------------------------------

# GTDB splits gA into two pieces, both in oT; fT, so its consensus parent is
# dA;pA;cA;oT;fT. G3 is in another genus and is the nearest genome of the records
# below, so the tree places none of them in a piece of gA.
CONSENSUS_GTDB = [
    ("G1", "dA;pA;cA;oT;fT;gA_A;gA_A sX"),
    ("G2", "dA;pA;cA;oT;fT;gA_B;gA_B sY"),
    ("G3", "dA;pA;cA;oL;fL;gL;gL sL"),
]
CONSENSUS = ("family", "consensus", lin("dA;pA;cA;oT;fT"), 1, None)
APART = "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;"


@pytest.mark.parametrize(
    "record",
    [
        # LTP's family, fQ, isn't in GTDB, so the exact pass matches oT.
        "dA;pA;cA;oT;fQ;gA;gA sZ",
        # GTDB has no domain dZ, so nothing matches.
        "dZ;pZ;cZ;oZ;fZ;gA;gA sZ",
    ],
    ids=["exact order match", "no match"],
)
def test_the_consensus_parent_extends_a_lineage_that_agrees(con, tmp_path, record):
    """GTDB splits L1's genus, gA, and the tree doesn't place L1 in a piece of it, so
    its names and the tree leave it above genus. Every GTDB genome of gA, in either
    piece, is in oT; fT, so L1 belongs there whichever piece it is in: its lineage is
    extended to that consensus parent. Without it, the secondary file would complete
    L1 with LTP's own family."""
    result = run(con, tmp_path, APART, CONSENSUS_GTDB, [("L1", record)])
    assert result == {"L1": CONSENSUS}


@pytest.mark.parametrize(
    "gtdb",
    [
        CONSENSUS_GTDB,
        [
            ("G1", "dA;pA;cA;oT;fT;gA_A;gA_A sX"),
            ("G2", "dA;pA;cA;oT;fS;gA_B;gA_B sY"),
            CONSENSUS_GTDB[2],
        ],
    ],
    ids=["as deep", "deeper"],
)
def test_a_match_that_agrees_with_the_consensus_and_goes_as_deep_stands(
    con, tmp_path, gtdb
):
    """L1's family, fT, is one GTDB doesn't split, so the exact pass matches it. GTDB's
    genomes of gA share fT, or only oT, above fT. Either way the consensus agrees with
    the match and adds nothing to it, so the match stands, with its method and
    provenance."""
    result = run(con, tmp_path, APART, gtdb, [("L1", "dA;pA;cA;oT;fT;gA;gA sZ")])
    assert result == {"L1": ("family", "exact", lin("dA;pA;cA;oT;fT"), 1, None)}


@pytest.mark.parametrize(
    "record, ncbi",
    [
        ("dA;pA;cA;oL;fL;gA;gA sZ", []),
        (
            "dA;pA;cA;oL;fQ;gA;gA sZ",
            [(5, "fL", "scientific name", "family"), (5, "fQ", "synonym", "family")],
        ),
    ],
    ids=["exact", "ncbi_synonym"],
)
def test_the_consensus_parent_replaces_a_name_match_that_conflicts(
    con, tmp_path, record, ncbi
):
    """LTP files gA in fL, which GTDB has in oL, so the exact pass, or NCBI's synonym
    of fQ, matches L1 to fL. But every GTDB genome of gA is in oT; fT. The name match
    rests only on LTP's family label, and GTDB's genomes of the genus contradict it, so
    L1 takes the consensus parent, as LTP's Tumebacillus records, filed in
    f__Alicyclobacillaceae, take f__Tumebacillaceae, where GTDB has the genus."""
    result = run(con, tmp_path, APART, CONSENSUS_GTDB, [("L1", record)], ncbi)
    assert result == {"L1": CONSENSUS}


@pytest.mark.parametrize(
    "near, far, expected, outcome",
    [
        (
            "cA_A",
            "cA_B",
            CONSENSUS[:2] + (lin("dA;pA;cA_A;oT;fT"), 1, None),
            "extended",
        ),
        (
            "cA_B",
            "cA_A",
            ("class", "phylogenetic", lin("dA;pA;cA_B"), 2, "G4"),
            "placement kept",
        ),
    ],
    ids=["agrees", "conflicts"],
)
def test_the_consensus_parent_extends_a_placement_and_never_overrides_one(
    con, tmp_path, near, far, expected, outcome
):
    """GTDB splits L1's class, cA, and its genus, gA. L1's nearest genome, G4, carries
    a piece of cA but not gA, so the tree places L1 in G4's class only, and its clade
    holds two pieces of cA (n_alternatives 2). Every genome of gA is in cA_A; oT; fT.
    Where G4's piece is cA_A, the placement agrees with that, and is extended to it;
    no choice among lineages is left, so n_alternatives is 1. Where G4's piece is cA_B,
    the tree is evidence about L1 itself, and the consensus only about its genus, so
    the placement stands, and consensus_cases records that it was kept."""
    gtdb = [
        ("G1", "dA;pA;cA_A;oT;fT;gA_A;gA_A sX"),
        ("G2", "dA;pA;cA_A;oT;fT;gA_B;gA_B sY"),
        ("G4", f"dA;pA;{near};oW;fW;gW;gW sW"),
        ("G5", f"dA;pA;{far};oV;fV;gV;gV sV"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G4:0.1,G5:0.2):0.1,(G1:0.1,G2:0.1):0.1)root;",
        gtdb,
        [("L1", "dA;pA;cA;oQ;fQ;gA;gA sZ")],
    )
    assert result == {"L1": expected}
    assert con.execute("SELECT outcome FROM consensus_cases").fetchall() == [(outcome,)]


def test_the_consensus_parent_keeps_each_case(con, tmp_path):
    """consensus_cases holds each record the consensus parent applies to, with its
    genus's consensus rank and lineage and what the consensus did: L1's agreeing order
    match is extended, L2's conflicting family match replaced, and L3's family match,
    as deep as the consensus, left as it is (NULL). So a record the consensus left
    alone can be found as well as one it changed."""
    run(
        con,
        tmp_path,
        "((L1:0.1,L2:0.1,L3:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;",
        CONSENSUS_GTDB,
        [
            ("L1", "dA;pA;cA;oT;fQ;gA;gA sZ"),
            ("L2", "dA;pA;cA;oL;fL;gA;gA sZ"),
            ("L3", "dA;pA;cA;oT;fT;gA;gA sZ"),
        ],
    )
    columns = con.execute(
        "SELECT column_name FROM information_schema.columns "
        "WHERE table_name = 'consensus_cases' ORDER BY ordinal_position"
    ).fetchall()
    assert [row[0] for row in columns] == ["id", "rank", "lin", "outcome"]
    rows = con.execute("SELECT * FROM consensus_cases ORDER BY id").fetchall()
    consensus = lin("dA;pA;cA;oT;fT")
    assert rows == [
        ("L1", "family", consensus, "extended"),
        ("L2", "family", consensus, "replaced"),
        ("L3", "family", consensus, None),
    ]


@pytest.mark.parametrize(
    "first, second, consensus, expected",
    [
        (
            "dA;pA;cA;oT;fT;gA_A;gA_A sX",
            "dA;pA;cA;oT;fT;gA_B;gA_B sY",
            ("family", lin("dA;pA;cA;oT;fT")),
            ("family", "consensus", lin("dA;pA;cA;oT;fT"), 1, None),
        ),
        (
            "dA;pA;cA;oT;fT;gA_A;gA_A sX",
            "dA;pA;cA;oT;fS;gA_B;gA_B sY",
            ("order", lin("dA;pA;cA;oT")),
            ("order", "consensus", lin("dA;pA;cA;oT"), 1, None),
        ),
        (
            "dA;pA;cA;oT;fT_A;gA_A;gA_A sX",
            "dA;pA;cA;oT;fT_B;gA_B;gA_B sY",
            ("order", lin("dA;pA;cA;oT")),
            ("order", "consensus", lin("dA;pA;cA;oT"), 1, None),
        ),
        (
            "dA;pA;cA;oT;;gA_A;gA_A sX",
            "dA;pA;cA;oT;;gA_B;gA_B sY",
            ("order", lin("dA;pA;cA;oT")),
            ("order", "consensus", lin("dA;pA;cA;oT"), 1, None),
        ),
        (
            "dA;pA;cA;oT;fT;gA_A;gA_A sX",
            "dB;pB;cB;oB;fB;gA_B;gA_B sY",
            (None, None),
            ("class", "exact", lin("dA;pA;cA"), 1, None),
        ),
    ],
    ids=[
        "same family",
        "two families",
        "two pieces of a family",
        "no family",
        "two domains",
    ],
)
def test_the_consensus_is_what_every_genome_of_the_genus_shares(
    con, tmp_path, first, second, consensus, expected
):
    """genus_consensus holds, for each GTDB genus base name, the most specific rank
    above genus where all its genomes, in every piece, share one label, suffix
    included, and their lineage cut there: fT_A and fT_B are different families, and
    a rank they all leave empty isn't one they share, or the consensus would have a
    gap. L1, matched exactly at class, takes that consensus. Where the genomes don't
    share even a domain, there is no consensus, and L1 keeps its match."""
    gtdb = [("G1", first), ("G2", second), ("G3", "dA;pA;cA;oL;fL;gL;gL sL")]
    result = run(con, tmp_path, APART, gtdb, [("L1", "dA;pA;cA;oQ;fQ;gA;gA sZ")])
    assert result == {"L1": expected}
    columns = con.execute(
        "SELECT column_name FROM information_schema.columns "
        "WHERE table_name = 'genus_consensus' ORDER BY ordinal_position"
    ).fetchall()
    assert [row[0] for row in columns] == ["genus", "rank", "lin"]
    row = con.execute(
        "SELECT rank, lin FROM genus_consensus WHERE genus = 'gA'"
    ).fetchone()
    assert row == consensus


# --- the genus check -------------------------------------------------------------------

# GTDB has no gA sA, so the exact pass falls back to L1's genus, gA (G1). G2 is in
# another genus of the same family, G3 in another order and G4 has no genus.
CHECK_GTDB = [
    ("G1", f"{FAMILY};gA;gA sZ"),
    ("G2", f"{FAMILY};gB;gB sB"),
    ("G3", "dA;pA;cA;oC;fC;gC;gC sC"),
    ("G4", "dA;pA;cA;oA;fA"),
]
GENUS_A = ("genus", "exact", lin(f"{FAMILY};gA"), 1, None)


def checks(con):
    """genus_checks as sorted (id, method, genus, gtdb_id, nearest_genus, outcome,
    rank)."""
    return sorted(
        con.execute(
            "SELECT id, method, genus, gtdb_id, nearest_genus, outcome, rank "
            "FROM genus_checks"
        ).fetchall()
    )


def test_a_genus_fallback_the_tree_contradicts_is_cut_to_their_family(con, tmp_path):
    """L1's species doesn't match, so its names give it its genus, gA. Its nearest
    genome, G2, is in gB: against type strains, such a fallback was wrong 179 times in
    223, so the genus goes, and L1 keeps the family it shares with G2. Nothing takes
    G2's genus from the tree alone: tax2tree names the tip from the genomes around
    it."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G2:0.1):0.1,(G1:0.1,G3:0.1,G4:0.1):0.1)root;",
        CHECK_GTDB,
        [RECORD],
    )
    assert result == {"L1": ("family", "exact", lin(FAMILY), 1, None)}
    assert checks(con) == [("L1", "exact", "gA", "G2", "gB", "cut", "family")]


def test_a_genus_fallback_the_tree_agrees_with_stands(con, tmp_path):
    """L1's nearest genome, G1, carries its genus: such fallbacks were right 627 times
    in 644, so L1 keeps gA, and the check is recorded."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,(G2:0.1,G3:0.1,G4:0.1):0.1)root;",
        CHECK_GTDB,
        [RECORD],
    )
    assert result == {"L1": GENUS_A}
    assert checks(con) == [("L1", "exact", "gA", "G1", "gA", "agrees", "genus")]


def test_a_conflict_above_family_cuts_at_the_deepest_shared_rank(con, tmp_path):
    """L1's nearest genome, G3, is in another order, oC, so L1 keeps only the ranks it
    shares with G3: its class."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1,G4:0.1):0.1)root;",
        CHECK_GTDB,
        [RECORD],
    )
    assert result == {"L1": ("class", "exact", lin("dA;pA;cA"), 1, None)}
    assert checks(con) == [("L1", "exact", "gA", "G3", "gC", "cut", "class")]


@pytest.mark.parametrize(
    "newick, nearest, outcome",
    [
        # G4 has no genus, so it says nothing about L1's.
        ("((L1:0.1,G4:0.1):0.1,(G1:0.1,G2:0.1,G3:0.1):0.1)root;", "G4", "no genus"),
        # G2 and G3 are equally near: the tree can't say which genome is nearest.
        ("((L1:0.1,G2:0.1,G3:0.1):0.1,(G1:0.1,G4:0.1):0.1)root;", "G2", "tied"),
    ],
    ids=["no genus", "tied"],
)
def test_a_nearest_genome_that_says_nothing_of_the_genus_leaves_it(
    con, tmp_path, newick, nearest, outcome
):
    """The tree contradicts a genus only through one nearest genome carrying another.
    A nearest genome without a genus, or one tied with others, leaves L1's gA, and
    the check records why."""
    result = run(con, tmp_path, newick, CHECK_GTDB, [RECORD])
    assert result == {"L1": GENUS_A}
    genus = None if nearest == "G4" else "gB"
    assert checks(con) == [("L1", "exact", "gA", nearest, genus, outcome, "genus")]


def test_a_record_off_the_tree_keeps_its_genus(con, tmp_path):
    """L1 isn't in the tree, so nothing contradicts its genus, and it isn't checked."""
    result = run(con, tmp_path, "(G1:0.1,G2:0.1)root;", CHECK_GTDB, [RECORD])
    assert result == {"L1": GENUS_A}
    assert checks(con) == []


# L1's genus, gA, isn't in GTDB; NCBI lists gQ and gS as other names of it, and GTDB
# has both. G5 is in L1's family but in another genus.
RENAMED_GTDB = [
    ("G3", "dA;pA;cA;oA;fQ;gQ;gQ sQ"),
    ("G5", f"{FAMILY};gR;gR sR"),
    ("G6", "dA;pA;cA;oA;fS;gS;gS sS"),
]
RENAMED_NCBI = [
    (9, "gA", "scientific name", "genus"),
    (9, "gQ", "synonym", "genus"),
]


def test_a_genus_synonym_the_tree_contradicts_is_cut(con, tmp_path):
    """L1's genus, gA, matches only through NCBI's synonym gQ. Its nearest genome, G5,
    is in gR: against type strains, such synonyms were wrong 203 times in 206, so the
    match is cut to the order L1 shares with G5."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G5:0.1):0.1,(G3:0.1,G6:0.1):0.1)root;",
        RENAMED_GTDB,
        [SYNONYM_RECORD],
        RENAMED_NCBI,
    )
    assert result == {"L1": ("order", "ncbi_synonym", lin("dA;pA;cA;oA"), 1, None)}
    assert checks(con) == [("L1", "ncbi_synonym", "gQ", "G5", "gR", "cut", "order")]


@pytest.mark.parametrize(
    "newick, expected, check",
    [
        (
            "((L1:0.1,G6:0.1):0.1,(G3:0.1,G5:0.1):0.1)root;",
            ("genus", "ncbi_synonym", lin("dA;pA;cA;oA;fS;gS"), 2, None),
            ("L1", "ncbi_synonym", "gQ", "G6", "gS", "chosen", "genus"),
        ),
        (
            "((L1:0.1,G5:0.1):0.1,(G3:0.1,G6:0.1):0.1)root;",
            ("order", "ncbi_synonym", lin("dA;pA;cA;oA"), 2, None),
            ("L1", "ncbi_synonym", "gQ", "G5", "gR", "cut", "order"),
        ),
    ],
    ids=["the tree chooses one", "the tree chooses none"],
)
def test_the_tree_chooses_among_several_genus_synonyms(
    con, tmp_path, newick, expected, check
):
    """NCBI lists both gQ and gS as other names of L1's genus, and GTDB has both, so
    the exact pass takes the first and counts 2, which was right for 2 of 194 such
    records. Where L1's nearest genome carries one of them, L1 takes it; where it
    carries neither, the match is cut. n_alternatives still counts the two."""
    ncbi = [*RENAMED_NCBI, (9, "gS", "synonym", "genus")]
    result = run(con, tmp_path, newick, RENAMED_GTDB, [SYNONYM_RECORD], ncbi)
    assert result == {"L1": expected}
    assert checks(con) == [check]


def test_a_cut_record_of_a_split_genus_takes_its_consensus_parent(con, tmp_path):
    """GTDB splits L1's genus, gA, and NCBI's synonym gQ matches it at genus. L1's
    nearest genome, G3, is in oL, so the match is cut to class; then, left above
    genus in a split genus, L1 takes gA's consensus parent, oT; fT."""
    ncbi = [(9, "gA", "scientific name", "genus"), (9, "gQ", "synonym", "genus")]
    gtdb = [*CONSENSUS_GTDB, ("G7", "dA;pA;cA;oT;fQ;gQ;gQ sQ")]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1,G7:0.1):0.1)root;",
        gtdb,
        [("L1", "dA;pA;cA;oT;fT;gA;gA sZ")],
        ncbi,
    )
    assert result == {"L1": CONSENSUS}
    assert checks(con) == [("L1", "ncbi_synonym", "gQ", "G3", "gL", "cut", "class")]


def test_the_tree_chooses_between_the_genera_of_a_names_two_forms(con, tmp_path):
    """LTP writes L1's species gB sX but files it under gA. Neither species is in
    GTDB, and both genera are, so its names give it two genera. Its nearest genome,
    G2, is in gB, so L1 takes gB."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G2:0.1):0.1,(G1:0.1,G3:0.1):0.1)root;",
        CHECK_GTDB[:3],
        [("L1", f"{FAMILY};gA;gB sX")],
    )
    assert result == {"L1": ("genus", "exact", lin(f"{FAMILY};gB"), 2, None)}
    assert checks(con) == [("L1", "exact", "gA", "G2", "gB", "chosen", "genus")]


def test_genus_checks_is_kept(con, tmp_path):
    """genus_checks stays in the database, one row per genus-level name match of a
    record in the tree, with the evidence the check used."""
    run(con, tmp_path, PLTAX_TREE.format(gd=0.01), PLTAX_GTDB, PLTAX_LTP)
    found = con.execute(
        "SELECT column_name FROM information_schema.columns "
        "WHERE table_name = 'genus_checks' ORDER BY ordinal_position"
    ).fetchall()
    assert [row[0] for row in found] == [
        "id",
        "method",
        "genus",
        "gtdb_id",
        "nearest_genus",
        "outcome",
        "rank",
    ]


def test_an_ambiguous_genus_the_tree_cant_settle_keeps_what_the_candidates_share(
    con, tmp_path
):
    """NCBI's synonyms gQ and gS of L1's genus are both GTDB genera. Where L1's nearest
    genomes tie, or the nearest has no genus, the tree can't choose between them, and
    neither is used: L1 keeps the ranks both candidates share, their order, and the
    check says why."""
    ncbi = [*RENAMED_NCBI, (9, "gS", "synonym", "genus")]
    gtdb = [*RENAMED_GTDB, ("G4", "dA;pA;cA;oA;fA")]
    shared = ("order", "ncbi_synonym", lin("dA;pA;cA;oA"), 2, None)
    tied = "((L1:0.1,G3:0.1,G6:0.1):0.1,(G4:0.1,G5:0.1):0.1)root;"
    assert run(con, tmp_path, tied, gtdb, [SYNONYM_RECORD], ncbi) == {"L1": shared}
    assert checks(con) == [("L1", "ncbi_synonym", "gQ", "G3", "gQ", "tied", "order")]


def test_an_ambiguous_genus_whose_nearest_genome_has_none_keeps_what_they_share(
    con, tmp_path
):
    """As above, where L1's nearest genome, G4, has no genus."""
    ncbi = [*RENAMED_NCBI, (9, "gS", "synonym", "genus")]
    gtdb = [*RENAMED_GTDB, ("G4", "dA;pA;cA;oA;fA")]
    shared = ("order", "ncbi_synonym", lin("dA;pA;cA;oA"), 2, None)
    apart = "((L1:0.1,G4:0.1):0.1,(G3:0.1,G5:0.1,G6:0.1):0.1)root;"
    assert run(con, tmp_path, apart, gtdb, [SYNONYM_RECORD], ncbi) == {"L1": shared}
    assert checks(con) == [
        ("L1", "ncbi_synonym", "gQ", "G4", None, "no genus", "order")
    ]


def test_the_tree_chooses_a_synonym_over_the_genus_it_contradicts(con, tmp_path):
    """L1's species isn't in GTDB, so its names give it its own genus, gA, and through
    NCBI the synonym gQ. Its nearest genome, G3, carries gQ: of the record's two names
    for its genus, the tree agrees with the synonym, so L1 takes it. The method is the
    synonym's, and n_alternatives counts the two genera the tree chose between."""
    gtdb = [("G1", f"{FAMILY};gA;gA sY"), *RENAMED_GTDB]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G3:0.1):0.1,(G1:0.1,G5:0.1,G6:0.1):0.1)root;",
        gtdb,
        [SYNONYM_RECORD],
        RENAMED_NCBI,
    )
    assert result == {
        "L1": ("genus", "ncbi_synonym", lin("dA;pA;cA;oA;fQ;gQ"), 2, None)
    }
    assert checks(con) == [("L1", "exact", "gA", "G3", "gQ", "chosen", "genus")]


def test_a_genus_the_tree_contradicts_down_to_the_domain_is_left_unassigned(
    con, tmp_path
):
    """L1's nearest genome, G9, shares not even a domain with its genus gA: nothing of
    the match stands, so L1 has no lineage and no method, and the check says why."""
    gtdb = [*CHECK_GTDB, ("G9", "dB;pB;cB;oB;fB;gB;gB sB")]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G9:0.1):0.1,(G1:0.1,G2:0.1,G3:0.1):0.1)root;",
        gtdb,
        [RECORD],
    )
    assert result == {"L1": (None, None, None, None, None)}
    assert checks(con) == [("L1", "exact", "gA", "G9", "gB", "cut", None)]


def test_a_form_that_matches_by_name_leaves_the_other_to_the_tree(con, tmp_path):
    """LTP files L1 under gA, which GTDB splits, but writes its species gB sN, and gB
    is a GTDB genus. L1's nearest genome, G1, is in gA_A: the tree and one of L1's
    names agree, which beats the other name alone, so L1 is placed in gA_A."""
    gtdb = [
        ("G1", "dA;pA;cA;oA;fA;gA_A;gA_A sX"),
        ("G2", "dA;pA;cA;oA;fA;gA_B;gA_B sY"),
        ("G3", "dA;pA;cA;oB;fB;gB;gB sZ"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,(G2:0.1,G3:0.1):0.1)root;",
        gtdb,
        [("L1", "dA;pA;cA;oA;fA;gA;gB sN")],
    )
    placed = ("genus", "phylogenetic", lin("dA;pA;cA;oA;fA;gA_A"), 1, "G1")
    assert result == {"L1": placed}
    assert checks(con) == []


def test_a_cut_genus_keeps_what_the_tree_confirms_against_the_consensus(con, tmp_path):
    """LTP files L1 under gA, which GTDB splits in oA, and writes its species gB sN, in
    oB. Its nearest genome, G4, is in gC of fB, so the match gB is cut to fB, which
    the name and the tree share. gA's consensus parent, oA, conflicts with it, and
    rests only on LTP's lineage, so the cut stands, as a placement would."""
    gtdb = [
        ("G1", "dA;pA;cA;oA;fA;gA_A;gA_A sX"),
        ("G2", "dA;pA;cA;oA;fA2;gA_B;gA_B sY"),
        ("G3", "dA;pA;cA;oB;fB;gB;gB sZ"),
        ("G4", "dA;pA;cA;oB;fB;gC;gC sC"),
    ]
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G4:0.1):0.1,(G1:0.1,G2:0.1,G3:0.1):0.1)root;",
        gtdb,
        [("L1", "dA;pA;cA;oA;fA;gA;gB sN")],
    )
    assert result == {"L1": ("family", "exact", lin("dA;pA;cA;oB;fB"), 1, None)}
    assert checks(con) == [("L1", "exact", "gB", "G4", "gC", "cut", "family")]
    outcomes = con.execute("SELECT id, outcome FROM consensus_cases").fetchall()
    assert outcomes == [("L1", "cut kept")]


# --- the species check -----------------------------------------------------------------

# LTP files L1 under gA but writes its species gZ sN, and GTDB has both gA sN and gZ sN:
# its name's two forms are two GTDB species, so the exact pass takes the first GG2
# string, gA sN, and counts 2. G3 is another species of gA; G4 has no species.
SPECIES_GTDB = [
    ("G1", "dA;pA;cA;oA;fA;gA;gA sN"),
    ("G2", "dA;pA;cA;oZ;fZ;gZ;gZ sN"),
    ("G3", "dA;pA;cA;oA;fA;gA;gA sQ"),
    ("G4", "dA;pA;cA;oA;fA;gA"),
]
TWO_SPECIES = ("L1", "dA;pA;cA;oA;fA;gA;gZ sN")


def species_checks(con):
    """species_checks as sorted (id, method, species, gtdb_id, nearest_species,
    outcome, rank)."""
    return sorted(
        con.execute(
            "SELECT id, method, species, gtdb_id, nearest_species, outcome, rank "
            "FROM species_checks"
        ).fetchall()
    )


@pytest.mark.parametrize(
    "newick, expected, check",
    [
        # The nearest genome carries gZ sN: L1 takes it.
        (
            "((L1:0.1,G2:0.1):0.1,(G1:0.1,G3:0.1,G4:0.1):0.1)root;",
            ("species", lin("dA;pA;cA;oZ;fZ;gZ;gZ sN")),
            ("G2", "gZ sN", "chosen", "species"),
        ),
        # It carries neither, but is in gA, which L1's pick shares with it.
        (
            "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1,G4:0.1):0.1)root;",
            ("genus", lin("dA;pA;cA;oA;fA;gA")),
            ("G3", "gA sQ", "cut", "genus"),
        ),
        # The nearest genomes tie: L1 keeps what both candidates share.
        (
            "((L1:0.1,G1:0.1,G2:0.1):0.1,(G3:0.1,G4:0.1):0.1)root;",
            ("class", lin("dA;pA;cA")),
            ("G1", "gA sN", "tied", "class"),
        ),
        # The nearest genome has no species: likewise.
        (
            "((L1:0.1,G4:0.1):0.1,(G1:0.1,G2:0.1,G3:0.1):0.1)root;",
            ("class", lin("dA;pA;cA")),
            ("G4", None, "no species", "class"),
        ),
    ],
    ids=["the tree chooses one", "the tree chooses none", "tied", "no species"],
)
def test_the_tree_chooses_between_two_species_a_name_gives(
    con, tmp_path, newick, expected, check
):
    """Where both forms of L1's name are GTDB species, the first GG2 string was an
    arbitrary choice between two species (in LTP 10_2024: Marmoricola and Nocardioides
    endophyticus). The tree settles it as it settles genera: L1 takes the candidate
    its nearest genome carries; where the genome carries another species, the match is
    cut below the rank it shares with it; where the tree can't say, L1 keeps the ranks
    both candidates share."""
    rank, lineage = expected
    result = run(con, tmp_path, newick, SPECIES_GTDB, [TWO_SPECIES])
    assert result == {"L1": (rank, "exact", lineage, 2, None)}
    assert species_checks(con) == [("L1", "exact", "gA sN", *check)]
