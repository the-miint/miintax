"""The type-strain pass: an LTP record whose type strain has a GTDB genome takes GTDB's
lineage for that genome, over the lineage its names and the tree give it.

LTP records are type strains, and GTDB classifies genomes, so where GTDB has a genome of
the record's type strain, its lineage for that genome is the answer by definition. The
link: the record's binomial is an NCBI species name, of any class but a scientific name
first, whose taxid is the ncbi_species_taxid of GTDB genomes designated 'type strain of
species'. A record takes the ranks all its type genomes share, unless its name-and-tree
lineage agrees with them and goes deeper, or its name and the tree agree with each
other against them at order or above: there the genome isn't the organism LTP
sequenced.
"""

import pytest
from pass_inputs import lin, run_all_passes

SPECIES = "type strain of species"
# The record of most tests, and a genome that gives it an exact genus match: GTDB has
# no gA sA, so the exact pass falls back to gA.
RECORD = ("L1", "dA;pA;cA;oA;fA;gA;gA sA")
GENUS_MATCH = ("G1", "dA;pA;cA;oA;fA;gA;gA sZ")
L1_NAMES = ("genus", "exact", lin("dA;pA;cA;oA;fA;gA"), 1, None)
# NCBI's name for L1's species: taxid 1.
NAME = (1, "gA sA", "scientific name", "species")


def run(con, tmp_path, newick, gtdb, types, ltp=(RECORD,), ncbi=(NAME,)):
    """Run the exact, polyphyletic and type-strain passes on gtdb ((id, lineage)), ltp
    and ncbi (see pass_inputs.tables), the GTDB genomes in types ({id: (taxid,
    designation)}) having that metadata. Return ltp_assignment as {id: (rank, method,
    lin, n_alternatives, matched_gtdb_id)}."""
    run_all_passes(con, tmp_path, newick, gtdb, ltp, ncbi, types)
    rows = con.execute(
        "SELECT id, rank, method, lin, n_alternatives, matched_gtdb_id "
        "FROM ltp_assignment"
    ).fetchall()
    result = {row[0]: tuple(row[1:]) for row in rows}
    assert len(result) == len(rows), "ltp_assignment repeats an id"
    return result


def type_strains(con):
    """type_strain_assignment as {id: (rank, lin, n_genomes, n_lineages,
    matched_gtdb_id, tree_conflict, outcome)}."""
    rows = con.execute(
        "SELECT id, rank, lin, n_genomes, n_lineages, matched_gtdb_id, tree_conflict, "
        "outcome FROM type_strain_assignment"
    ).fetchall()
    return {row[0]: tuple(row[1:]) for row in rows}


def genomes(con):
    """type_strain_genomes as sorted (id, gtdb_id, taxid, name_class)."""
    return sorted(
        con.execute(
            "SELECT id, gtdb_id, taxid, name_class FROM type_strain_genomes"
        ).fetchall()
    )


def test_a_type_strain_replaces_a_genus_fallback_it_contradicts(con, tmp_path):
    """GTDB moved gA sA to gB, so the exact pass falls back to L1's genus, gA, and is
    wrong: this is how 241 genus matches disagreed with their type strains. L1's type
    genome T1 is in gB, and L1 takes T1's lineage, to species. One genome, one lineage;
    T1 is the matched genome. The tree agrees: T1 is L1's nearest genome."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,G1:0.3)root;",
        [GENUS_MATCH, ("T1", "dA;pA;cA;oA;fA;gB;gB sA")],
        {"T1": (1, SPECIES)},
    )
    assert result == {
        "L1": ("species", "type_strain", lin("dA;pA;cA;oA;fA;gB;gB sA"), 1, "T1"),
    }
    assert type_strains(con) == {
        "L1": ("species", lin("dA;pA;cA;oA;fA;gB;gB sA"), 1, 1, "T1", None, "used"),
    }
    assert genomes(con) == [("L1", "T1", 1, "scientific name")]


def test_a_type_strain_more_specific_than_the_names_is_used(con, tmp_path):
    """L1's genus, gQ, isn't in GTDB, so its names give only its family. Its type
    genome gives the rest."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,G1:0.3)root;",
        [GENUS_MATCH, ("T1", "dA;pA;cA;oA;fA;gB;gB sQ")],
        {"T1": (1, SPECIES)},
        ltp=[("L1", "dA;pA;cA;oA;fA;gQ;gQ sQ")],
        ncbi=[(1, "gQ sQ", "scientific name", "species")],
    )
    assert result == {
        "L1": ("species", "type_strain", lin("dA;pA;cA;oA;fA;gB;gB sQ"), 1, "T1"),
    }


def test_the_link_can_go_through_an_ncbi_synonym(con, tmp_path):
    """NCBI lists L1's binomial as a synonym of taxid 2, whose scientific name is gB
    sA: a renamed species keeps its type strain. Records linked only through a synonym
    match their type genome's 16S as well as the rest."""
    run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,G1:0.3)root;",
        [GENUS_MATCH, ("T1", "dA;pA;cA;oA;fA;gB;gB sA")],
        {"T1": (2, SPECIES)},
        ncbi=[
            (2, "gB sA", "scientific name", "species"),
            (2, "gA sA", "synonym", "species"),
        ],
    )
    assert genomes(con) == [("L1", "T1", 2, "synonym")]
    assert type_strains(con)["L1"][-1] == "used"


def test_a_scientific_name_is_preferred_to_a_synonym(con, tmp_path):
    """gA sA is the scientific name of taxid 1, and an old synonym of taxid 3, as
    'Nocardia alni' is of Frankia alni. Through both, L1's type genomes would agree
    only to the domain; it links only through its own scientific name."""
    run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,(G1:0.3,T3:0.3):0.1)root;",
        [
            GENUS_MATCH,
            ("T1", "dA;pA;cA;oA;fA;gB;gB sA"),
            ("T3", "dA;pZ;cZ;oZ;fZ;gZ;gZ sZ"),
        ],
        {"T1": (1, SPECIES), "T3": (3, SPECIES)},
        ncbi=[
            NAME,
            (3, "gZ sZ", "scientific name", "species"),
            (3, "gA sA", "synonym", "species"),
        ],
    )
    assert genomes(con) == [("L1", "T1", 1, "scientific name")]
    assert type_strains(con)["L1"][:2] == ("species", lin("dA;pA;cA;oA;fA;gB;gB sA"))


@pytest.mark.parametrize(
    "designation",
    [
        "type strain of subspecies",
        "type strain of heterotypic synonym",
        "not type material",
        None,
    ],
)
def test_only_type_strains_of_species_count(con, tmp_path, designation):
    """A subspecies' or a heterotypic synonym's type strain is another strain of the
    species, and a genome without a designation isn't type material. With no type
    genome, L1 keeps the lineage its names and the tree give it: T1 is its nearest
    genome, in gB, so its genus fallback, gA, is cut to their family."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,G1:0.3)root;",
        [GENUS_MATCH, ("T1", "dA;pA;cA;oA;fA;gB;gB sA")],
        {"T1": (1, designation)},
    )
    assert result == {"L1": ("family", "exact", lin("dA;pA;cA;oA;fA"), 1, None)}
    assert genomes(con) == []
    assert type_strains(con) == {}


def test_a_record_takes_the_ranks_its_type_genomes_share(con, tmp_path):
    """L1's two type genomes disagree at genus, so it takes their family, fB, which
    conflicts with the family its names give, fA. n_lineages counts their two
    lineages; the smaller id is the matched genome."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1,T2:0.2):0.1,G1:0.3)root;",
        [
            GENUS_MATCH,
            ("T1", "dA;pA;cA;oA;fB;gB;gB sA"),
            ("T2", "dA;pA;cA;oA;fB;gC;gC sA"),
        ],
        {"T1": (1, SPECIES), "T2": (1, SPECIES)},
    )
    assert result == {"L1": ("family", "type_strain", lin("dA;pA;cA;oA;fB"), 2, "T1")}
    assert type_strains(con)["L1"] == (
        "family",
        lin("dA;pA;cA;oA;fB"),
        2,
        2,
        "T1",
        None,
        "used",
    )


def test_a_deeper_name_that_agrees_with_the_type_strain_stays(con, tmp_path):
    """L1's type genomes disagree at species (gA sA and gA sB), so they give only gA.
    Its names give gA sA, which agrees with them and goes deeper: the name picks among
    the type genomes, and L1 keeps its exact species match."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1,T2:0.2):0.1,G1:0.3)root;",
        [
            GENUS_MATCH,
            ("T1", "dA;pA;cA;oA;fA;gA;gA sA"),
            ("T2", "dA;pA;cA;oA;fA;gA;gA sB"),
        ],
        {"T1": (1, SPECIES), "T2": (1, SPECIES)},
    )
    assert result == {
        "L1": ("species", "exact", lin("dA;pA;cA;oA;fA;gA;gA sA"), 1, None)
    }
    assert type_strains(con)["L1"][-1] == "name_deeper"


# The type genome T1 differs from L1's names from the rank given down; L1's nearest
# genome, G1, carries L1's names.
CONTRADICTED = {
    "domain": "dZ;pZ;cZ;oZ;fZ;gZ;gZ sA",
    "phylum": "dA;pZ;cZ;oZ;fZ;gZ;gZ sA",
    "class": "dA;pA;cZ;oZ;fZ;gZ;gZ sA",
    "order": "dA;pA;cA;oZ;fZ;gZ;gZ sA",
}


@pytest.mark.parametrize("rank", sorted(CONTRADICTED))
def test_a_type_genome_the_name_and_the_tree_contradict_is_not_used(
    con, tmp_path, rank
):
    """At order or above, L1's name and its 16S's place in the tree agree with each
    other and not with its type genome. On the reference inputs all 15 such genomes,
    at phylum, class or order, are another organism, or a mixed assembly whose marker
    genes are another organism, so L1 keeps its names' lineage and the conflict is
    recorded. A domain conflict, which the reference inputs don't have, is the
    strongest case."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,T1:0.5)root;",
        [GENUS_MATCH, ("T1", CONTRADICTED[rank])],
        {"T1": (1, SPECIES)},
    )
    assert result == {"L1": L1_NAMES}
    strain = type_strains(con)["L1"]
    assert strain[5:] == (rank, "contradicted")


def test_at_genus_the_type_strain_overrules_the_name_and_the_tree(con, tmp_path):
    """16S resolves genera poorly, and GTDB moves species between genera, so at genus
    the name and the tree agreeing against the type strain doesn't overrule it."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,T1:0.5)root;",
        [GENUS_MATCH, ("T1", "dA;pA;cA;oA;fA;gZ;gZ sA")],
        {"T1": (1, SPECIES)},
    )
    assert result == {
        "L1": ("species", "type_strain", lin("dA;pA;cA;oA;fA;gZ;gZ sA"), 1, "T1"),
    }
    assert type_strains(con)["L1"][5:] == ("genus", "used")


def test_a_conflict_with_the_tree_alone_is_recorded(con, tmp_path):
    """L1's name and its type genome agree, and its nearest genome, G9, is in another
    phylum: the LTP 16S sits far from any genome of its own, or next to a bad tip. The
    type strain is used, and the conflict is recorded for later work."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G9:0.1):0.1,T1:0.5)root;",
        [("T1", "dA;pA;cA;oA;fA;gA;gA sA"), ("G9", "dA;pY;cY;oY;fY;gY;gY sY")],
        {"T1": (1, SPECIES)},
    )
    assert result == {
        "L1": ("species", "type_strain", lin("dA;pA;cA;oA;fA;gA;gA sA"), 1, "T1"),
    }
    assert type_strains(con)["L1"][5:] == ("phylum", "used")


def test_type_genomes_sharing_no_rank_are_not_used(con, tmp_path):
    """Type genomes in different domains share nothing to take; L1 keeps its names'
    lineage. None do on the reference inputs."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,(T1:0.5,T2:0.5):0.1)root;",
        [
            GENUS_MATCH,
            ("T1", "dA;pA;cA;oA;fA;gB;gB sA"),
            ("T2", "dB;pB;cB;oB;fB;gB;gB sA"),
        ],
        {"T1": (1, SPECIES), "T2": (1, SPECIES)},
    )
    assert result == {"L1": L1_NAMES}
    strain = type_strains(con)["L1"]
    assert (strain[0], strain[2], strain[3], strain[-1]) == (
        None,
        2,
        2,
        "no_shared_rank",
    )


def test_a_record_without_a_type_genome_keeps_its_names(con, tmp_path):
    """L2 has no type genome, so its row is the name-and-tree lineage, unchanged, and
    every LTP record has one row."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,(G1:0.3,L2:0.3):0.1)root;",
        [GENUS_MATCH, ("T1", "dA;pA;cA;oA;fA;gB;gB sA")],
        {"T1": (1, SPECIES)},
        ltp=[RECORD, ("L2", "dA;pA;cA;oA;fA;gA;gA sY")],
    )
    assert result["L2"] == L1_NAMES
    assert set(result) == {"L1", "L2"}
    assert set(type_strains(con)) == {"L1"}


def test_a_type_strain_comes_before_the_consensus_parent(con, tmp_path):
    """GTDB splits L1's genus, gA, into pieces in oT; fT, so its names and the tree give
    it that consensus parent. But GTDB has L1's type strain, T1, in oV; fV; gV: GTDB
    has moved the species out of gA. The type strain is about the organism itself, and
    the consensus only about the genus the name gives it, so L1 takes T1's lineage."""
    result = run(
        con,
        tmp_path,
        "((L1:0.1,T1:0.1):0.1,(G1:0.1,G2:0.1):0.1)root;",
        [
            ("G1", "dA;pA;cA;oT;fT;gA_A;gA_A sX"),
            ("G2", "dA;pA;cA;oT;fT;gA_B;gA_B sY"),
            ("T1", "dA;pA;cA;oV;fV;gV;gV sA"),
        ],
        {"T1": (1, SPECIES)},
        ltp=[("L1", "dA;pA;cA;oQ;fQ;gA;gA sA")],
    )
    assert result == {
        "L1": ("species", "type_strain", lin("dA;pA;cA;oV;fV;gV;gV sA"), 1, "T1"),
    }
    names = con.execute(
        "SELECT rank, method, lin FROM name_assignment WHERE id = 'L1'"
    ).fetchone()
    assert names == ("family", "consensus", lin("dA;pA;cA;oT;fT"))
    assert type_strains(con)["L1"][-1] == "used"


# --- a name's two forms ----------------------------------------------------------------

# L1's species is written gB sX but filed under gA, so its name has two forms, gB sX and
# gA sX. T1 is the type genome of taxid 1, T2 of taxid 2.
TWO_FORMS = ("L1", "dA;pA;cA;oA;fA;gA;gB sX")
FORM_GENOMES = [
    ("T1", "dA;pA;cA;oA;fA;gA;gA sY"),
    ("T2", "dA;pA;cA;oA;fB;gB;gB sZ"),
]
FORM_TYPES = {"T1": (1, SPECIES), "T2": (2, SPECIES)}
NEAR_T2 = "((L1:0.1,T2:0.1):0.1,T1:0.3)root;"
NEAR_T1 = "((L1:0.1,T1:0.1):0.1,T2:0.3)root;"


def links(con):
    """type_strain_genomes as sorted (id, gtdb_id, taxid, name_class, name)."""
    return sorted(
        con.execute(
            "SELECT id, gtdb_id, taxid, name_class, name FROM type_strain_genomes"
        ).fetchall()
    )


@pytest.mark.parametrize(
    "ncbi, newick, linked",
    [
        # NCBI knows only the binomial as written (Bombiscardovia coagulans, filed
        # under Bifidobacterium).
        ([(2, "gB sX", "scientific name", "species")], NEAR_T2, ("T2", 2, "gB sX")),
        # Both forms are scientific names, of different species (Marmoricola
        # endophyticus and Nocardioides endophyticus): LTP's own name links.
        (
            [
                (1, "gA sX", "scientific name", "species"),
                (2, "gB sX", "scientific name", "species"),
            ],
            NEAR_T2,
            ("T2", 2, "gB sX"),
        ),
        # NCBI doesn't know the binomial as written, but knows the lineage's form
        # (LTP writes Rhodococcus corynebacterioides; NCBI knows Nocardia
        # corynebacterioides).
        ([(1, "gA sX", "synonym", "species")], NEAR_T1, ("T1", 1, "gA sX")),
        # NCBI's scientific name comes first: the lineage's form is one, and the
        # binomial as written only another species' synonym.
        (
            [
                (1, "gA sX", "scientific name", "species"),
                (2, "gB sX", "synonym", "species"),
            ],
            NEAR_T1,
            ("T1", 1, "gA sX"),
        ),
    ],
    ids=["as written", "both scientific", "the lineage's form", "scientific first"],
)
def test_the_link_takes_the_first_form_of_the_name_ncbi_knows(
    con, tmp_path, ncbi, newick, linked
):
    """Neither of LTP's two forms of a name is always the current one, so the link
    takes the first NCBI knows: its scientific name first, then LTP's form as
    written. type_strain_genomes keeps the form that linked."""
    gtdb_id, taxid, name = linked
    run(con, tmp_path, newick, FORM_GENOMES, FORM_TYPES, ltp=(TWO_FORMS,), ncbi=ncbi)
    name_class = next(row[2] for row in ncbi if row[1] == name)
    assert links(con) == [("L1", gtdb_id, taxid, name_class, name)]
