"""The outputs: the taxonomy tables, provenance, and the two files tax2tree reads.

The primary file holds every tree tip with its lineage: LTP records with their final
lineage and GTDB genomes with their own. The secondary file holds the LTP records whose
final lineage stops above species, completed from LTP's own lineage. tax2tree uses
both, so their lines must be exactly what pltax wrote. The taxonomy tables hold the
same records in miint's lineage columns, and provenance says how each record got its
lineage.
"""

import logging

import pytest
from pass_inputs import PLTAX_GTDB, PLTAX_LTP, PLTAX_TREE, lin, run_all_passes

from miintax.output import build_outputs, read_outputs, write_outputs, write_tsv

# pltax's records after both passes on its tree, with GD nearest LC: LA and LB match
# exactly at species, LC is placed in gC sC_B, LD matches at genus and LE at order.
# Lines are sorted by lineage, then id.
PRIMARY_TSV = (
    "GA\td__dA; p__pXA; c__cA; o__oA; f__fA; g__gA; s__gA sA\n"
    "LA\td__dA; p__pXA; c__cA; o__oA; f__fA; g__gA; s__gA sA\n"
    "LE\td__dA; p__pXB; c__cB; o__oB; f__; g__; s__\n"
    "GB\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gB_A; s__gB_A sB\n"
    "LB\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gB_A; s__gB_A sB\n"
    "LD\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__\n"
    "GC\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_A\n"
    "GD\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_B\n"
    "LC\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_B\n"
    "GE\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_C\n"
)
# LD and LE, completed from LTP: LD's species, and LE's family, genus and species.
SECONDARY_TSV = (
    "LD\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sD\n"
    "LE\td__dA; p__pXB; c__cB; o__oB; f__fX; g__gX; s__gX sX\n"
)
PRIMARY = dict(line.split("\t") for line in PRIMARY_TSV.splitlines())
SECONDARY = dict(line.split("\t") for line in SECONDARY_TSV.splitlines())

TAXONOMY_COLUMNS = [
    "id",
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "strain",
    "lineage",
]


@pytest.fixture
def outputs(con, tmp_path):
    """A connection after the passes on pltax's records and tree, and the outputs."""
    run_all_passes(con, tmp_path, PLTAX_TREE.format(gd=0.01), PLTAX_GTDB, PLTAX_LTP)
    build_outputs(con)
    return con


def lineages(con, table):
    """table's (id, lineage) rows as a dict, after checking no id repeats."""
    rows = con.execute(f"SELECT id, lineage FROM {table}").fetchall()
    result = dict(rows)
    assert len(result) == len(rows), f"{table} repeats an id"
    return result


# --- primary and secondary -------------------------------------------------------------


def test_primary_holds_every_tip_with_its_lineage(outputs):
    """LTP records carry their final lineage and GTDB genomes their own, as GG2
    strings. A record cut above species keeps its empty tags (LD's 's__', LE's
    'f__; g__; s__'), as pltax wrote them."""
    assert lineages(outputs, "taxonomy_primary") == PRIMARY


def test_the_secondary_completes_records_cut_above_species(outputs):
    """The secondary file holds only the LTP records whose final lineage stops above
    species, each rank it lacks taken from LTP's own lineage: LD gets its species
    from LTP and LE its family, genus and species. GTDB genomes and records already
    complete are absent."""
    assert lineages(outputs, "taxonomy_secondary") == SECONDARY


def test_only_tree_tips_are_written(con, tmp_path):
    """tax2tree decorates the tree, so a record that isn't one of its tips is left
    out of both files, even with a lineage: here GE and LE."""
    newick = (
        "((GA:0.1,LA:0.2):0.3,(GB:0.2,LB:0.1,GC:0.5):0.2,(GD:0.01,LC:0.2):0.2,"
        "LD:0.2)root;"
    )
    run_all_passes(con, tmp_path, newick, PLTAX_GTDB, PLTAX_LTP)
    build_outputs(con)
    absent = {"GE", "LE"}
    assert lineages(con, "taxonomy_primary") == {
        id: lineage for id, lineage in PRIMARY.items() if id not in absent
    }
    assert lineages(con, "taxonomy_secondary") == {"LD": SECONDARY["LD"]}


# Three more LTP records, tips beside LD and LE.
EXTRA_LTP = [
    # Suffixes in LTP's own lineage. GTDB has no family fY, so LF matches at order.
    ("LF", "dA;pB;cB;oB;fY_A;gY_B;gY_B sY_C"),
    # No species in LTP's lineage. LG matches at order.
    ("LG", "dA;pB;cB;oB;fZ;gZ"),
    # No GTDB domain dZ, so LH has no match at all.
    ("LH", "dZ;pZ;cZ;oZ;fZ;gZ;gZ sZ"),
]
EXTRA_TREE = (
    "((GA:0.1,LA:0.2):0.3,(GB:0.2,LB:0.1,GC:0.5):0.2,(GD:0.01,LC:0.2,GE:0.2):0.2,"
    "(LD:0.1,LE:0.1,LF:0.1,LG:0.1,LH:0.1):0.1)root;"
)


@pytest.fixture
def extended(con, tmp_path):
    """outputs, with EXTRA_LTP's records added to pltax's."""
    run_all_passes(con, tmp_path, EXTRA_TREE, PLTAX_GTDB, PLTAX_LTP + EXTRA_LTP)
    build_outputs(con)
    return con


def test_the_secondary_fills_base_names_without_suffixes(extended):
    """pltax filled a missing rank with LTP's base name only, so LF's family, genus
    and species come without LTP's suffixes A, B and C."""
    assert lineages(extended, "taxonomy_secondary").get("LF") == (
        "d__dA; p__pXB; c__cB; o__oB; f__fY; g__gY; s__gY sY"
    )


def test_a_record_ltp_cannot_complete_is_left_out_of_the_secondary(extended):
    """LG's LTP lineage has no species, so even filled, its lineage stops above
    species, and the secondary file leaves it out. It is still in the primary file."""
    assert "LG" not in lineages(extended, "taxonomy_secondary")
    assert lineages(extended, "taxonomy_primary").get("LG") == (
        "d__dA; p__pXB; c__cB; o__oB; f__; g__; s__"
    )


def test_a_record_without_a_match_has_empty_tags_and_ltps_lineage(extended):
    """LH matched nothing. pltax wrote it to the primary file with every tag empty,
    and to the secondary file with LTP's whole lineage."""
    assert lineages(extended, "taxonomy_primary").get("LH") == (
        "d__; p__; c__; o__; f__; g__; s__"
    )
    assert lineages(extended, "taxonomy_secondary").get("LH") == (
        "d__dZ; p__pZ; c__cZ; o__oZ; f__fZ; g__gZ; s__gZ sZ"
    )


# --- the secondary file's anchor -------------------------------------------------------

# GTDB splits gG between cA_C; oG; fG and cA_D; oP; fP, so its genomes share only a
# phylum, and fH between oH and oI. Each LTP record below matches only its phylum, and
# its nearest genome, G3, carries none of the split labels, so the tree places none of
# them.
ANCHOR_GTDB = [
    ("G1", "dA;pA;cA_C;oG;fG;gG;gG sG"),
    ("G2", "dA;pA;cA_D;oP;fP;gG_A;gG_A sP"),
    ("G4", "dA;pA;cA_C;oH;fH;gH;gH sH"),
    ("G5", "dA;pA;cA_D;oI;fH_A;gI;gI sI"),
    ("G3", "dA;pA;cQ;oQ;fQ;gQ;gQ sQ"),
]
ANCHOR_TREE = "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1,G4:0.1,G5:0.1):0.1)root;"


@pytest.mark.parametrize(
    "record, line",
    [
        (
            # LTP files gG in fH. GTDB has both, gG in fG.
            "dA;pA;cA;oX;fH;gG;gG sN",
            "d__dA; p__pA; c__cA_C; o__oG; f__fG; g__gG; s__gG sN",
        ),
        (
            # GTDB has fH, but no genus gN and no species gN sN.
            "dA;pA;cA;oX;fH;gN;gN sN",
            "d__dA; p__pA; c__cA_C; o__oH; f__fH; g__gN; s__gN sN",
        ),
        (
            # GTDB uses none of LTP's labels below the phylum.
            "dA;pA;cA;oX;fX;gN;gN sN",
            "d__dA; p__pA; c__cA; o__oX; f__fX; g__gN; s__gN sN",
        ),
    ],
    ids=["anchored at genus", "anchored at family", "no anchor"],
)
def test_the_secondary_takes_gtdbs_lineage_above_ltps_last_gtdb_label(
    con, tmp_path, record, line
):
    """L1's names give it only its phylum, so the secondary file completes it from
    LTP. Where LTP writes a label GTDB uses, the line takes GTDB's lineage down to the
    most specific such label, the anchor, GTDB's suffixes included (cA_C), so the label
    keeps the one parent GTDB gives it. Below the anchor, LTP's names stay, though GTDB
    has no genome of them (gN, gN sN): many type strains have none. Where GTDB uses no
    filled label, the line is LTP's, as before."""
    run_all_passes(con, tmp_path, ANCHOR_TREE, ANCHOR_GTDB, [("L1", record)])
    build_outputs(con)
    assert lineages(con, "taxonomy_primary")["L1"] == (
        "d__dA; p__pA; c__; o__; f__; g__; s__"
    )
    assert lineages(con, "taxonomy_secondary") == {"L1": line}


# The old conflicting build: GTDB splits Bacillaceae, and has it under Bacillales.
BACILLI = "Bacteria;Bacillota;Bacilli"
BACILLACEAE_GTDB = [
    ("G1", f"{BACILLI};Bacillales;Bacillaceae;Bacillus;Bacillus subtilis"),
    (
        "G2",
        f"{BACILLI};Bacillales;Bacillaceae_A;Alkalihalobacillus;"
        "Alkalihalobacillus alcalophilus",
    ),
    (
        "G4",
        f"{BACILLI};Lactobacillales;Lactobacillaceae;Lactobacillus;"
        "Lactobacillus delbrueckii",
    ),
]
CARYOPHANALES = (
    "G3",
    f"{BACILLI};Caryophanales;Planococcaceae;Planococcus;Planococcus citreus",
)
# LTP files Bacillaceae under Caryophanales.
QUASIBACILLUS = (
    "AB000009",
    f"{BACILLI};Caryophanales;Bacillaceae;Quasibacillus;Quasibacillus rarus",
)


@pytest.mark.parametrize(
    "gtdb, primary, secondary, logged",
    [
        (
            [*BACILLACEAE_GTDB, CARYOPHANALES],
            "d__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; f__; g__; s__",
            None,
            [
                "taxonomy_secondary: lines left out, GTDB placing their LTP label "
                "elsewhere: 1",
            ],
        ),
        (
            BACILLACEAE_GTDB,
            "d__Bacteria; p__Bacillota; c__Bacilli; o__; f__; g__; s__",
            "d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae; "
            "g__Quasibacillus; s__Quasibacillus rarus",
            [
                "taxonomy_secondary: lines anchored to a GTDB label at family: 1",
                "taxonomy_secondary: lines left out, GTDB placing their LTP label "
                "elsewhere: 0",
            ],
        ),
    ],
    ids=["matched in Caryophanales", "matched in Bacilli"],
)
def test_a_line_contradicting_its_primary_line_is_left_out(
    con, tmp_path, caplog, gtdb, primary, secondary, logged
):
    """AB000009's LTP family, Bacillaceae, is under Bacillales in GTDB. Where its names
    put it in o__Caryophanales, a line with GTDB's lineage for f__Bacillaceae would
    contradict its primary line, and LTP's would put f__Bacillaceae under two orders:
    the line is left out, and the primary line stays. Where its names give only
    c__Bacilli, the line is anchored, and Caryophanales, LTP's alone, gives way to
    GTDB's Bacillales. The anchors, by rank, and the lines left out are logged."""
    caplog.set_level(logging.INFO, logger="miintax")
    run_all_passes(
        con,
        tmp_path,
        "((G1:0.1,G2:0.1):0.1,(AB000009:0.1,G4:0.1):0.1,G3:0.3)root;",
        gtdb,
        [QUASIBACILLUS],
    )
    build_outputs(con)
    assert lineages(con, "taxonomy_primary")["AB000009"] == primary
    assert lineages(con, "taxonomy_secondary").get("AB000009") == secondary
    messages = [r.getMessage() for r in caplog.records]
    for message in logged:
        assert message in messages


def test_a_contradiction_in_a_suffix_alone_leaves_a_line_out(con, tmp_path):
    """The tree places L1 in fF_A, a piece of LTP's family fF, and GTDB's gG, the genus
    LTP gives L1, is in fF. The two lineages differ only in the family's suffix, but
    fF and fF_A are different families: a line with GTDB's lineage for g__gG would
    contradict L1's primary line, and one with L1's would give g__gG a second parent.
    So the line is left out."""
    run_all_passes(
        con,
        tmp_path,
        "((L1:0.1,G2:0.1):0.1,(G1:0.1,G3:0.1):0.1)root;",
        [
            ("G1", "dA;pA;cA;oF;fF;gG;gG sG"),
            ("G2", "dA;pA;cA;oF;fF_A;gH;gH sH"),
            ("G3", "dA;pA;cA;oF;fF_A;gG_B;gG_B sB"),
        ],
        [("L1", "dA;pA;cA;oF;fF;gG;gG sN")],
    )
    build_outputs(con)
    assert lineages(con, "taxonomy_primary")["L1"] == (
        "d__dA; p__pA; c__cA; o__oF; f__fF_A; g__; s__"
    )
    assert "L1" not in lineages(con, "taxonomy_secondary")


# GTDB splits gK into gK_A, in fG, and gK_B, in fH. G4 is a third genome, set per test;
# only in the last test is it a plain gK. G3, L1's nearest genome, carries none of these
# labels.
PIECES_GTDB = [
    ("G1", "dA;pA;cA;oG;fG;gK_A;gK_A sA"),
    ("G2", "dA;pA;cA;oG;fH;gK_B;gK_B sB"),
    ("G3", "dA;pA;cQ;oQ;fQ;gQ;gQ sQ"),
]
PIECES_TREE = "((L1:0.1,G3:0.1):0.1,(G1:0.1,G2:0.1,G4:0.1):0.1)root;"
IN_FF = "dA;pA;cA;oG;fF;gF;gF sF"


@pytest.mark.parametrize(
    "family, g4, line, anchor, taken, kept",
    [
        ("fG", IN_FF, "f__fG; g__gK_A; s__gK_A sN", ("genus", True, True), 1, 0),
        (
            "fG",
            "dA;pA;cA;oG;fG;gK_C;gK_C sC",
            "f__fG; g__gK; s__gK sN",
            (None, False, True),
            0,
            1,
        ),
        ("fF", IN_FF, "f__fF; g__gK; s__gK sN", (None, False, True), 0, 1),
        (
            "fG",
            "dA;pA;cA;oG;fG;gK;gK sK",
            "f__fG; g__gK; s__gK sN",
            ("genus", False, False),
            0,
            0,
        ),
    ],
    ids=[
        "one piece allowed",
        "two pieces allowed",
        "no piece allowed",
        "GTDB uses gK as written",
    ],
)
def test_a_genus_gtdb_has_only_in_pieces_takes_the_one_its_lineage_allows(
    con, tmp_path, caplog, family, g4, line, anchor, taken, kept
):
    """LTP gives L1 the genus gK, which GTDB has only in pieces. L1's names match at
    its family, and the tree places it nowhere, so the secondary file fills its genus
    from LTP. A plain g__gK would be a genus no GTDB genome carries, so the line takes
    the one piece L1's final lineage allows: in fG, gK_A, with GTDB's lineage down to
    it, and the species written with it. Where the lineage allows two pieces (gK_A and
    gK_C, both in fG) or none (L1 in fF), nothing says which piece L1 is in, and the
    line keeps LTP's plain name rather than lose LTP's genus and species; it isn't left
    out. Where GTDB also uses gK as written, the plain label anchors the line, as any
    label GTDB uses does, and no piece is considered or counted. secondary_fill keeps
    the anchor, whether it is a piece, and whether the genus is one GTDB has only in
    pieces, and the pieces taken and the plain names kept are logged."""
    caplog.set_level(logging.INFO, logger="miintax")
    run_all_passes(
        con,
        tmp_path,
        PIECES_TREE,
        [*PIECES_GTDB, ("G4", g4)],
        [("L1", f"dA;pA;cA;oG;{family};gK;gK sN")],
    )
    build_outputs(con)
    above = "d__dA; p__pA; c__cA; o__oG; "
    assert lineages(con, "taxonomy_primary")["L1"] == f"{above}f__{family}; g__; s__"
    assert lineages(con, "taxonomy_secondary") == {"L1": above + line}
    assert (
        con.execute(
            "SELECT anchor, piece, in_pieces FROM secondary_fill WHERE id = 'L1'"
        ).fetchone()
        == anchor
    )
    messages = [r.getMessage() for r in caplog.records]
    assert (
        "taxonomy_secondary: lines whose genus takes the one GTDB piece their lineage "
        f"allows: {taken}"
    ) in messages
    assert (
        f"taxonomy_secondary: lines keeping an LTP genus GTDB has only in pieces: {kept}"
    ) in messages


def test_a_piece_the_tree_gives_is_neither_taken_nor_kept(con, tmp_path, caplog):
    """The tree places L1 beside G1, in gK_A, so its final lineage has the genus, and
    the secondary file fills only its species, written with gK_A. The rule for a genus
    GTDB has only in pieces concerns a genus the line takes from LTP, so this line
    neither takes a piece nor keeps a plain name, and the log counts it in neither: on
    the reference inputs, 16 lines are placed so."""
    caplog.set_level(logging.INFO, logger="miintax")
    run_all_passes(
        con,
        tmp_path,
        "((L1:0.1,G1:0.1):0.1,(G2:0.1,G3:0.1,G4:0.1):0.1)root;",
        [*PIECES_GTDB, ("G4", IN_FF)],
        [("L1", "dA;pA;cA;oG;fG;gK;gK sN")],
    )
    build_outputs(con)
    assert lineages(con, "taxonomy_secondary") == {
        "L1": "d__dA; p__pA; c__cA; o__oG; f__fG; g__gK_A; s__gK_A sN"
    }
    assert con.execute(
        "SELECT anchor, piece, in_pieces FROM secondary_fill WHERE id = 'L1'"
    ).fetchone() == (None, False, False)
    messages = [r.getMessage() for r in caplog.records]
    assert (
        "taxonomy_secondary: lines whose genus takes the one GTDB piece their lineage "
        "allows: 0"
    ) in messages
    assert (
        "taxonomy_secondary: lines keeping an LTP genus GTDB has only in pieces: 0"
    ) in messages


def test_gtdbs_labels_are_kept_with_the_lineage_above_them(outputs):
    """gtdb_labels holds each label GTDB uses, at each rank, as a line writes it (the
    suffix kept; at species, genus and epithet), with GTDB's lineage cut below it: what
    the secondary file anchors to."""
    columns = outputs.execute(
        "SELECT column_name FROM information_schema.columns "
        "WHERE table_name = 'gtdb_labels' ORDER BY ordinal_position"
    ).fetchall()
    assert [row[0] for row in columns] == ["rank", "label", "lin"]
    rows = outputs.execute(
        "SELECT rank, label, lin FROM gtdb_labels "
        "WHERE label IN ('gB_A', 'gB_A sB') ORDER BY rank"
    ).fetchall()
    assert rows == [
        ("genus", "gB_A", lin("dA;pXB;cB;oB;fB;gB_A")),
        ("species", "gB_A sB", lin("dA;pXB;cB;oB;fB;gB_A;gB_A sB")),
    ]


def test_a_gtdb_label_with_two_lineages_above_it_raises(con, tmp_path):
    """GTDB gives each label one lineage above it, and the secondary file's anchor
    relies on that. Inputs where it doesn't hold would anchor a line to an arbitrary
    one, so the build fails instead, naming the labels."""
    run_all_passes(
        con,
        tmp_path,
        "((LA:0.1,G1:0.1):0.1,G2:0.1)root;",
        [("G1", "dA;pA;cA;oA;fA;gA;gA sA"), ("G2", "dA;pA;cA;oB;fA;gB;gB sB")],
        [("LA", "dA;pA;cA;oA;fA;gA;gA sA")],
    )
    with pytest.raises(ValueError, match=r"lineage.*f__fA"):
        build_outputs(con)


# --- the taxonomy tables ---------------------------------------------------------------


@pytest.mark.parametrize("table", ["taxonomy_primary", "taxonomy_secondary"])
def test_the_taxonomy_tables_have_miints_lineage_columns(outputs, table):
    """The rank columns are those of miint's read_ncbi_lineage and taxonomy_lineage,
    all VARCHAR, so the tables can be compared with other taxonomies there, followed
    by the GG2 lineage string."""
    described = outputs.execute(f"DESCRIBE {table}").fetchall()
    assert [(row[0], row[1]) for row in described] == [
        (name, "VARCHAR") for name in TAXONOMY_COLUMNS
    ]


def test_a_taxonomy_row_holds_bare_names(outputs):
    """Each rank holds its label without the tag, GTDB's suffix kept, the species as a
    binomial, and NULL where the lineage stops. strain is always NULL. lineage is the
    line's GG2 string."""
    rows = outputs.execute(
        "SELECT * FROM taxonomy_primary WHERE id IN ('GB', 'LE') ORDER BY id"
    ).fetchall()
    assert rows == [
        ("GB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB", None, PRIMARY["GB"]),
        ("LE", "dA", "pXB", "cB", "oB", None, None, None, None, PRIMARY["LE"]),
    ]
    secondary = outputs.execute(
        "SELECT * FROM taxonomy_secondary WHERE id = 'LD'"
    ).fetchall()
    assert secondary == [
        ("LD", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sD", None, SECONDARY["LD"]),
    ]


# --- provenance ------------------------------------------------------------------------


def test_provenance_says_how_each_primary_record_got_its_lineage(outputs):
    """One row per primary record: for an LTP record, the method, the rank it matched
    at, how many lineages the choice was made from, and for a placement, the genome
    it was placed by; for a GTDB genome, only its source."""
    described = outputs.execute("DESCRIBE provenance").fetchall()
    assert [row[0] for row in described] == [
        "id",
        "source",
        "method",
        "rank",
        "n_alternatives",
        "matched_gtdb_id",
    ]
    rows = {
        row[0]: row[1:]
        for row in outputs.execute("SELECT * FROM provenance").fetchall()
    }
    assert rows.keys() == PRIMARY.keys()
    assert rows["LC"] == ("ltp", "phylogenetic", "species", 2, "GD")
    assert rows["LD"] == ("ltp", "exact", "genus", 1, None)
    assert rows["GA"] == ("gtdb", None, None, None, None)


# --- the files -------------------------------------------------------------------------


def test_the_files_are_written_as_pltax_wrote_them(outputs, tmp_path):
    """Each line is id, a tab and the lineage, with no header and no quoting, sorted
    by lineage and then by id: tied lineages (GA and LA, GB and LB, GD and LC) come in
    id order, where pltax's order was arbitrary."""
    prefix = tmp_path / "out"
    write_outputs(outputs, str(prefix))
    assert (tmp_path / "out.primary.tsv").read_bytes() == PRIMARY_TSV.encode()
    assert (tmp_path / "out.secondary.tsv").read_bytes() == SECONDARY_TSV.encode()


def test_tied_lineages_are_written_in_id_order(con, tmp_path):
    """The order of the rows in the table doesn't decide the order of tied lines."""
    con.execute(
        "CREATE TABLE t AS SELECT * FROM (VALUES ('B', 'x'), ('A', 'x'), ('C', 'w')) v(id, lineage)"
    )
    path = tmp_path / "t.tsv"
    write_tsv(con, "t", str(path))
    assert path.read_bytes() == b"C\tw\nA\tx\nB\tx\n"


def test_an_empty_table_gives_an_empty_file(con, tmp_path):
    """No header even when there are no rows: an empty secondary file is valid."""
    con.execute("CREATE TABLE t (id VARCHAR, lineage VARCHAR)")
    path = tmp_path / "t.tsv"
    write_tsv(con, "t", str(path))
    assert path.read_bytes() == b""


@pytest.mark.parametrize(
    "id, lineage",
    [
        ("X1\t", "d__a"),
        ("X1", "d__a\tb"),
        ("X1", "d__a\nb"),
        ("X1", "d__a\rb"),
        ("X1", 'd__"a"'),
    ],
)
def test_a_field_tax2tree_cannot_read_raises(con, tmp_path, id, lineage):
    """A tab, a line break or a '"' in an id or lineage would make the writer quote
    the field, and tax2tree doesn't unquote: it would read another id or lineage.
    The ids at fault are named instead."""
    con.execute("CREATE TABLE t (id VARCHAR, lineage VARCHAR)")
    con.execute("INSERT INTO t VALUES (?, ?)", [id, lineage])
    with pytest.raises(ValueError, match="X1"):
        write_tsv(con, "t", str(tmp_path / "t.tsv"))
    assert not (tmp_path / "t.tsv").exists()


@pytest.mark.parametrize(
    "id, lineage", [("", "d__a"), (None, "d__a"), ("X1", ""), ("X1", None)]
)
def test_an_empty_or_null_field_raises(con, tmp_path, id, lineage):
    """The writer quotes an empty field ('""') and writes NULL as an empty one, and
    tax2tree would read either as data. Neither can come from the passes, whose ids
    are tree tips and whose lineages always hold the rank tags."""
    con.execute("CREATE TABLE t (id VARCHAR, lineage VARCHAR)")
    con.execute("INSERT INTO t VALUES (?, ?)", [id, lineage])
    with pytest.raises(ValueError, match="empty or NULL"):
        write_tsv(con, "t", str(tmp_path / "t.tsv"))
    assert not (tmp_path / "t.tsv").exists()


def test_no_file_is_written_unless_both_can_be(outputs, tmp_path):
    """A field that can't be written in the secondary table stops the primary file
    being written too, so the two files on disk always come from one build."""
    outputs.execute(
        "UPDATE taxonomy_secondary SET lineage = lineage || '\t' WHERE id = 'LE'"
    )
    with pytest.raises(ValueError, match="LE"):
        write_outputs(outputs, str(tmp_path / "out"))
    assert not list(tmp_path.glob("out.*"))


# --- reading the files -----------------------------------------------------------------


def test_the_files_read_back_as_the_lines_written(outputs, tmp_path):
    """read_outputs reads an output's two files into (file, id, lineage) rows, the
    lines miintax check and diff work on. What a build writes reads back as the lines
    it checked."""
    prefix = str(tmp_path / "out")
    write_outputs(outputs, prefix)
    read_outputs(outputs, prefix, "read_back")
    query = "SELECT file, id, lineage FROM {} ORDER BY ALL"
    assert outputs.execute(query.format("read_back")).fetchall() == (
        outputs.execute(query.format("lines")).fetchall()
    )


def test_an_empty_secondary_file_reads_as_no_lines(con, tmp_path):
    """An output whose secondary file is empty is valid, and has primary lines only."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV)
    (tmp_path / "out.secondary.tsv").write_text("")
    read_outputs(con, str(tmp_path / "out"), "lines")
    rows = con.execute("SELECT file, id, lineage FROM lines").fetchall()
    assert sorted(rows) == sorted(("primary", *item) for item in PRIMARY.items())


def test_a_missing_file_raises_naming_it(con, tmp_path):
    """Both files make an output; one alone can't be checked or compared."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV)
    with pytest.raises(ValueError, match=r"out\.secondary\.tsv"):
        read_outputs(con, str(tmp_path / "out"), "lines")


@pytest.mark.parametrize(
    "line", ["X1\td__dA\textra\n", "X1\n"], ids=["three fields", "one field"]
)
def test_a_line_without_two_fields_raises_naming_the_file(con, tmp_path, line):
    """tax2tree reads id, a tab and the lineage. A line with another number of fields
    is not one it can read, so reading fails, naming the file."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV + line)
    (tmp_path / "out.secondary.tsv").write_text(SECONDARY_TSV)
    with pytest.raises(ValueError, match=r"out\.primary\.tsv"):
        read_outputs(con, str(tmp_path / "out"), "lines")


def test_a_malformed_lineage_raises_naming_the_id(con, tmp_path):
    """A lineage that isn't seven tagged ranks is refused, naming its id. Fields are
    read exactly as written: a '"' is not a quote."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV)
    (tmp_path / "out.secondary.tsv").write_text(
        'X1\t"d__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sD"\n'
    )
    with pytest.raises(ValueError, match="malformed.*X1"):
        read_outputs(con, str(tmp_path / "out"), "lines")


# --- the secondary file's species names ------------------------------------------------

# L1's type genomes, T1 and T2, are both in gB but in different species, so its type
# strain gives it gB, and the secondary file fills its species from LTP's gA sN: a
# binomial in another genus than the line's.
NAMES_GTDB = [
    ("T1", "dA;pA;cA;oA;fA;gB;gB sX"),
    ("T2", "dA;pA;cA;oA;fA;gB;gB sY"),
]
NAMES_TYPES = {"T1": (1, "type strain of species"), "T2": (1, "type strain of species")}
NAMES_TREE = "((L1:0.1,T1:0.1):0.1,(T2:0.2,T3:0.5):0.1)root;"
NAMED = (1, "gA sN", "scientific name", "species")
OTHER = ("T3", "dA;pA;cQ;oQ;fQ;gQ;gQ sQ")


def names_written(con):
    """secondary_names as {id: (written, line_genus, source, name)}."""
    rows = con.execute(
        "SELECT id, written, line_genus, source, name FROM secondary_names"
    ).fetchall()
    return {row[0]: tuple(row[1:]) for row in rows}


def test_the_secondary_writes_ltps_binomial_in_its_own_genus(outputs):
    """A secondary line's species is LTP's binomial where its genus is the line's,
    a GTDB suffix aside: LD's gC sD and LE's gX sX. secondary_names says so."""
    assert names_written(outputs) == {
        "LD": ("gC sD", "gC", "LTP", "gC sD"),
        "LE": ("gX sX", "gX", "LTP", "gX sX"),
    }


@pytest.mark.parametrize(
    "ncbi, gtdb, line, named",
    [
        # NCBI has a name of the record's taxon in the line's genus.
        (
            [NAMED, (1, "gB sN", "synonym", "species")],
            [OTHER],
            "g__gB; s__gB sN",
            ("NCBI", "gB sN"),
        ),
        # Its scientific name comes first: the record links through a synonym, and
        # NCBI's current name corrects the epithet's ending (Sejongia antarctica,
        # Chryseobacterium antarcticum).
        (
            [
                (1, "gA sN", "synonym", "species"),
                (1, "gB sNum", "scientific name", "species"),
                (1, "gB sN", "synonym", "species"),
            ],
            [OTHER],
            "g__gB; s__gB sNum",
            ("NCBI", "gB sNum"),
        ),
        # NCBI has none, but GTDB names a species in the line's genus with the
        # record's epithet.
        (
            [NAMED],
            [("T3", "dA;pA;cA;oA;fA;gB;gB sN")],
            "g__gB; s__gB sN",
            ("GTDB", "gB sN"),
        ),
        # GTDB's species carries a suffix: a piece of a species the record may not be
        # in, so it isn't a name for it.
        ([NAMED], [("T3", "dA;pA;cA;oA;fA;gB;gB sN_A")], None, ("none", None)),
        # Nobody published a name for the record in the line's genus.
        ([NAMED], [OTHER], None, ("none", None)),
    ],
    ids=["NCBI", "NCBI's scientific name", "GTDB", "GTDB with a suffix", "none"],
)
def test_a_secondary_species_is_a_published_name_or_none(
    con, tmp_path, ncbi, gtdb, line, named
):
    """A secondary line's species is a published name in the line's genus: LTP's
    binomial, else the species GTDB names there with the record's epithet, else a name
    NCBI has for the record's taxon there (its scientific name first). With none, the
    record has no secondary line: writing gB sN would coin a binomial, as writing
    LTP's epithet under the line's genus coined Enterobacter adecarboxylata for
    Leclercia adecarboxylata."""
    run_all_passes(
        con,
        tmp_path,
        NAMES_TREE,
        [*NAMES_GTDB, *gtdb],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sN")],
        ncbi,
        NAMES_TYPES,
    )
    build_outputs(con)
    above = "d__dA; p__pA; c__cA; o__oA; f__fA; "
    assert lineages(con, "taxonomy_primary")["L1"] == f"{above}g__gB; s__"
    expected = {} if line is None else {"L1": above + line}
    assert lineages(con, "taxonomy_secondary") == expected
    assert names_written(con) == {"L1": ("gA sN", "gB", *named)}


@pytest.mark.parametrize(
    "name_class",
    ["includes", "in-part", "misspelling", "equivalent name"],
)
def test_a_secondary_species_takes_only_ncbis_published_names(
    con, tmp_path, name_class
):
    """NCBI's names of a taxon include names of the taxa it includes, names it has
    only in part, misspellings and variant spellings. None is a published name for
    the record, so none is written, and L1, with no other name in gB, has no
    secondary line."""
    ncbi = [NAMED, (1, "gB sM", name_class, "species")]
    run_all_passes(
        con,
        tmp_path,
        NAMES_TREE,
        [*NAMES_GTDB, OTHER],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sN")],
        ncbi,
        NAMES_TYPES,
    )
    build_outputs(con)
    assert lineages(con, "taxonomy_secondary") == {}
    assert names_written(con) == {"L1": ("gA sN", "gB", "none", None)}


def test_a_secondary_species_takes_no_name_miint_cannot_read(con, tmp_path):
    """NCBI's synonym gB baér is in the line's genus, but miint can't read it as a
    species name, so it would be written as a bare s__: it isn't taken."""
    ncbi = [NAMED, (1, "gB baér", "synonym", "species")]
    run_all_passes(
        con,
        tmp_path,
        NAMES_TREE,
        [*NAMES_GTDB, OTHER],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sN")],
        ncbi,
        NAMES_TYPES,
    )
    build_outputs(con)
    assert lineages(con, "taxonomy_secondary") == {}
    assert names_written(con) == {"L1": ("gA sN", "gB", "none", None)}


def test_a_gtdb_species_names_a_line_only_in_its_own_genus(con, tmp_path):
    """L1's type genomes put it in gB_A, one piece of gB. GTDB names gB_C sN, in
    another piece: writing gB_A sN would put the epithet in a piece GTDB doesn't, so
    L1 has no secondary line."""
    gtdb = [
        ("T1", "dA;pA;cA;oA;fA;gB_A;gB_A sX"),
        ("T2", "dA;pA;cA;oA;fA;gB_A;gB_A sY"),
        ("T3", "dA;pA;cA;oA;fA;gB_C;gB_C sN"),
    ]
    run_all_passes(
        con,
        tmp_path,
        NAMES_TREE,
        gtdb,
        [("L1", "dA;pA;cA;oA;fA;gA;gA sN")],
        [NAMED],
        NAMES_TYPES,
    )
    build_outputs(con)
    above = "d__dA; p__pA; c__cA; o__oA; f__fA; "
    assert lineages(con, "taxonomy_primary")["L1"] == f"{above}g__gB_A; s__"
    assert lineages(con, "taxonomy_secondary") == {}
    assert names_written(con) == {"L1": ("gA sN", "gB", "none", None)}


def test_gtdbs_species_in_the_lines_genus_comes_before_ncbis_name(con, tmp_path):
    """GTDB names gB sN, in L1's line's genus, and NCBI's scientific name for L1's
    taxon is gB sNum. The line keeps GTDB's species, so its tip and GTDB's genomes of
    that species carry one name."""
    ncbi = [
        (1, "gA sN", "synonym", "species"),
        (1, "gB sNum", "scientific name", "species"),
    ]
    run_all_passes(
        con,
        tmp_path,
        NAMES_TREE,
        [*NAMES_GTDB, ("T3", "dA;pA;cA;oA;fA;gB;gB sN")],
        [("L1", "dA;pA;cA;oA;fA;gA;gA sN")],
        ncbi,
        NAMES_TYPES,
    )
    build_outputs(con)
    above = "d__dA; p__pA; c__cA; o__oA; f__fA; "
    assert lineages(con, "taxonomy_secondary") == {"L1": f"{above}g__gB; s__gB sN"}
    assert names_written(con) == {"L1": ("gA sN", "gB", "GTDB", "gB sN")}
