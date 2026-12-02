"""The invariants of an output, checked over the lines of both files:

I1  each label has exactly one parent, over primary and secondary together: tax2tree
    reads both, and a label under two parents is two taxa to it;
I2  each id appears once per file: a second line is a second lineage for one tip;
I3  every id is a tree tip: tax2tree decorates the tree, and finds records by tip name;
I4  no gaps between ranks: an empty rank above a set one breaks the lineage's chain;
I6  every name is one tax2tree accepts: a name with whitespace at an end, or starting
    with a rank prefix, looks like another label but isn't.

I1, I2, I4 and I6 are miint's taxonomy_violations. A build checks the rank columns of
its taxonomy tables, and writes no file while an invariant is violated unless told to.
The same checks read any output's files with miint's parse_lineage, so pltax's can be
checked too.
"""

import logging

import pytest
from input_files import (
    BUILD_PRIMARY,
    BUILD_SECONDARY,
    CONFLICT_PRIMARY,
    CONFLICT_SECONDARY,
    gg2,
    write_build_inputs,
    write_conflict_inputs,
)

import miintax.output
from miintax.constants import LINEAGE_FIELDS, RANKS, TAGS
from miintax.invariants import (
    InvariantViolations,
    check_invariants,
    enforce_invariants,
    report,
    summary,
)
from miintax.output import write_outputs
from miintax.pipeline import build
from miintax.tree import load_tree

G1 = gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sA")
# A record in both files, one whose lineage stops at genus, and an unassigned one
# with every rank empty: none violates anything.
CLEAN = [
    ("primary", "G1", G1),
    ("primary", "L1", gg2("dA", "pA", "cA", "oA", "fA", "gA")),
    ("primary", "L2", gg2()),
    ("secondary", "L1", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sB")),
]
# X9 names an internal node, not a tip.
TREE = "((G1:0.1,L1:0.1,L3:0.1):0.1,(G2:0.1,L2:0.1)X9:0.1)root;"


def check(con, tmp_path, rows, newick=TREE):
    """Check rows, (file, id, lineage) lines, against newick, and return the
    violations as sorted (invariant, file, id, label, detail) tuples."""
    con.execute("CREATE TABLE lines (file VARCHAR, id VARCHAR, lineage VARCHAR)")
    con.executemany("INSERT INTO lines VALUES (?, ?, ?)", rows)
    path = tmp_path / "tree.nwk"
    path.write_text(newick + "\n")
    load_tree(con, str(path))
    check_invariants(con)
    return violations(con)


def named(*names):
    """A lineage's names by rank, domain down."""
    return dict(zip(RANKS, names, strict=False))


def write_tree(con, tmp_path, newick=TREE):
    path = tmp_path / "tree.nwk"
    path.write_text(newick + "\n")
    load_tree(con, str(path))


def columns(con, tmp_path, rows, lines=None):
    """Check rows given as rank columns, (file, id, names by rank), as a build checks
    its taxonomy tables, and return the violations. Each row's line is its names with
    their tags, unless lines, (file, id, lineage) rows, gives the lines."""
    con.execute(
        "CREATE TABLE taxa (file VARCHAR, id VARCHAR, lineage VARCHAR, "
        + ", ".join(f'"{name}" VARCHAR' for name in LINEAGE_FIELDS)
        + ")"
    )
    for file, id, names in rows:
        lineage = "; ".join(TAGS[rank] + (names.get(rank) or "") for rank in RANKS)
        values = [file, id, lineage, *(names.get(name) for name in LINEAGE_FIELDS)]
        con.execute(f"INSERT INTO taxa VALUES ({', '.join('?' * len(values))})", values)
    if lines is None:
        con.execute("CREATE VIEW lines AS SELECT file, id, lineage FROM taxa")
    else:
        con.execute("CREATE TABLE lines (file VARCHAR, id VARCHAR, lineage VARCHAR)")
        con.executemany("INSERT INTO lines VALUES (?, ?, ?)", lines)
    write_tree(con, tmp_path)
    check_invariants(con, "taxa")
    return violations(con)


def violations(con):
    rows = con.execute(
        "SELECT invariant, file, id, label, detail FROM invariant_violations"
    ).fetchall()
    return sorted(rows, key=str)


def replaced(rows, file, id, lineage):
    """rows with the line for (file, id) given lineage."""
    return [(f, i, lineage if (f, i) == (file, id) else line) for f, i, line in rows]


# --- each invariant --------------------------------------------------------------------


def test_clean_lines_have_no_violations(con, tmp_path):
    """A record may be in both files, stop above species, or have every rank empty.
    invariant_violations exists all the same, with no rows, so a build that holds
    every invariant can be told from one that wasn't checked."""
    assert check(con, tmp_path, CLEAN) == []
    described = con.execute("DESCRIBE invariant_violations").fetchall()
    assert [(row[0], row[1]) for row in described] == [
        ("invariant", "VARCHAR"),
        ("file", "VARCHAR"),
        ("id", "VARCHAR"),
        ("label", "VARCHAR"),
        ("detail", "VARCHAR"),
    ]


def test_i1_a_label_under_two_parents(con, tmp_path):
    """f__fA is under o__oA and o__oB. The violation names the label once, with each
    parent and how many lines in each file put it there, so the lines at fault can be
    found."""
    rows = [*CLEAN, ("primary", "G2", gg2("dA", "pA", "cA", "oB", "fA", "gB", "gB sC"))]
    assert check(con, tmp_path, rows) == [
        (
            "I1",
            None,
            None,
            "f__fA",
            "o__oA (primary 2, secondary 1); o__oB (primary 1)",
        ),
    ]


def test_i1_spans_both_files(con, tmp_path):
    """tax2tree reads both files, so a label under one parent in the primary file and
    another in the secondary violates I1, though each file alone is consistent. This is
    how the secondary fill breaks it, completing an LTP record under a parent GTDB
    doesn't give the label."""
    rows = replaced(
        CLEAN, "secondary", "L1", gg2("dA", "pA", "cA", "oB", "fA", "gA", "gA sB")
    )
    assert check(con, tmp_path, rows) == [
        ("I1", None, None, "f__fA", "o__oA (primary 2); o__oB (secondary 1)"),
    ]


def test_i1_counts_an_empty_rank_as_a_parent(con, tmp_path):
    """g__gA under f__ in one line and f__fA in others is a label under two parents:
    the empty family is a parent too. (The empty family also leaves a gap, I4.)"""
    rows = replaced(
        CLEAN, "secondary", "L1", gg2("dA", "pA", "cA", "oA", "", "gA", "gA sB")
    )
    assert [v for v in check(con, tmp_path, rows) if v[0] == "I1"] == [
        ("I1", None, None, "g__gA", "f__ (secondary 1); f__fA (primary 2)"),
    ]


def test_i1_covers_species(con, tmp_path):
    """A species label's parent is its genus: s__gA sA under g__gA and g__gB."""
    rows = replaced(
        CLEAN, "secondary", "L1", gg2("dA", "pA", "cA", "oA", "fA", "gB", "gA sA")
    )
    assert check(con, tmp_path, rows) == [
        ("I1", None, None, "s__gA sA", "g__gA (primary 1); g__gB (secondary 1)"),
    ]


def test_i2_an_id_twice_in_one_file(con, tmp_path):
    """G1 has two lines in the primary file, so two lineages for one tip, even though
    they are equal. L1, once in each file, is not a violation."""
    rows = [*CLEAN, ("primary", "G1", G1)]
    assert check(con, tmp_path, rows) == [("I2", "primary", "G1", None, "2 lines")]


def test_i3_an_id_that_is_not_a_tip(con, tmp_path):
    """X8 isn't in the tree, and X9 names an internal node, not a tip: tax2tree
    can't place either."""
    rows = [
        *CLEAN,
        ("primary", "X9", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sC")),
        ("secondary", "X8", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sD")),
    ]
    assert check(con, tmp_path, rows) == [
        ("I3", "primary", "X9", None, None),
        ("I3", "secondary", "X8", None, None),
    ]


@pytest.mark.parametrize(
    "lineage, empty",
    [
        (gg2("dA", "pA", "", "oZ", "fZ", "gZ", "gZ sZ"), "c__"),
        (gg2("dA", "", "cZ", "", "fZ"), "p__"),
    ],
)
def test_i4_an_empty_rank_above_a_set_one(con, tmp_path, lineage, empty):
    """An empty rank followed by a set one is a gap; the violation names the first
    empty rank and gives the lineage. Empty ranks at the end, as in CLEAN, are not
    gaps."""
    rows = [*CLEAN, ("secondary", "L2", lineage)]
    assert check(con, tmp_path, rows) == [("I4", "secondary", "L2", empty, lineage)]


def test_i4_counts_an_id_once_per_file(con, tmp_path):
    """An id twice in a file (I2), with a gap in both lines, is one I4 violation, not
    two, so I4 counts ids. It shows the lineage that sorts first."""
    first = gg2("dA", "", "cY", "", "fY")
    rows = [
        *CLEAN,
        ("secondary", "L2", gg2("dA", "pA", "", "oZ", "fZ", "gZ", "gZ sZ")),
        ("secondary", "L2", first),
    ]
    assert check(con, tmp_path, rows) == [
        ("I2", "secondary", "L2", None, "2 lines"),
        ("I4", "secondary", "L2", "p__", first),
    ]


@pytest.mark.parametrize(
    "id, lineage",
    [
        ("X1", "d__dA; p__pA; c__cA; o__oA; f__fA; g__gA"),
        ("X1", "d__dA; p__pA; c__cA; o__oA; f__fA; g__gA; s__gA sA; t__x"),
        ("X1", "p__pA; d__dA; c__cA; o__oA; f__fA; g__gA; s__gA sA"),
        ("X1", "d__dA;p__pA;c__cA;o__oA;f__fA;g__gA;s__gA sA"),
        ("X1", None),
        (None, G1),
        ("", G1),
    ],
)
def test_malformed_lines_raise(con, tmp_path, id, lineage):
    """A lineage must be seven parts, separated by '; ', each starting with its rank's
    tag in order, and every line needs an id. Anything else isn't an output the
    invariants can be checked on, so the check fails, naming the ids, rather than
    report violations that aren't there."""
    with pytest.raises(ValueError, match=f"malformed.*{id or ''}"):
        check(con, tmp_path, [*CLEAN, ("primary", id, lineage)])


def test_check_refuses_a_line_parse_lineage_cant_read(con, tmp_path):
    """miintax check reads lines as miint's parse_lineage does. A line it can't read,
    with whitespace after a tag (a species with no genus is written 's__ bar') or a
    second tag, isn't an output's line: the check fails naming every such id, with
    miint's reason for the first, rather than report violations that aren't there."""
    unreadable = [
        ("primary", "X1", gg2("dA", "pA", "cA", "oA", "fA", "", " bar")),
        ("primary", "X2", gg2("dA", "pA", "cA", "oA", "fA", " gA", "gA sA")),
        ("secondary", "X3", gg2("dA", "pA", "cA", "oA", "fA", "gA", "g__gA sA")),
    ]
    with pytest.raises(ValueError, match="malformed") as raised:
        check(con, tmp_path, [*CLEAN, *unreadable])
    message = str(raised.value)
    for part in ("X1", "X2", "X3", "whitespace after its rank prefix"):
        assert part in message


def test_check_reads_a_line_as_parse_lineage_does(con, tmp_path):
    """parse_lineage ignores whitespace around a field, so 'g__gA ; s__gA sA' names
    the genus gA: one label with 'g__gA; s__gA sA', not a second parent of the
    species. miintax never writes such a line; this pins how check reads one."""
    line = G1.replace("g__gA;", "g__gA ;")
    assert check(con, tmp_path, [*CLEAN, ("secondary", "G1", line)]) == []


# --- I6, and the rank columns a build checks ---------------------------------------------


def test_i6_a_name_tax2tree_would_refuse(con, tmp_path):
    """tax2tree refuses a name with whitespace at either end, or one starting with a
    rank prefix: as written, each is another label than the name it looks like. Each
    (file, id) with such a name is one violation, its most general such name, with its
    tag, the label, and miint's reason the detail."""
    rows = [
        ("primary", "L1", named("dA", "pA", "cA", "oA", "fZ ", "gZ", "gZ sZ")),
        ("secondary", "L3", named("dA", "pA", "cA", "oA", "fY", "g__gY", "g__gY sY")),
    ]
    assert columns(con, tmp_path, rows) == [
        ("I6", "primary", "L1", "f__fZ ", "starts or ends with whitespace"),
        (
            "I6",
            "secondary",
            "L3",
            "g__g__gY",
            "starts with a rank prefix such as 'p__'",
        ),
    ]


def test_i6_is_reported_and_stops_a_build(con, tmp_path):
    """I6 is an invariant like the others: the summary counts its ids by file, the
    report states it with its violations, and while it is violated no file is
    written."""
    columns(
        con,
        tmp_path,
        [("primary", "L1", named("dA", "pA", "cA", "oA", "fZ ", "gZ", "gZ sZ"))],
    )
    assert summary(con)[-1] == (
        "I6",
        "every name is one tax2tree accepts",
        1,
        [("primary", 1)],
    )
    assert report(con).splitlines()[-2:] == [
        "I6 every name is one tax2tree accepts: violated by 1 id (primary 1)",
        "  primary L1: starts or ends with whitespace",
    ]
    message = r"1 invariant violation \(I6: 1 id\)"
    with pytest.raises(InvariantViolations, match=message):
        enforce_invariants(con)


def test_a_build_checks_its_taxonomy_tables(con, tmp_path):
    """A build checks the eight rank columns it would give tax2tree, not its lines
    read back. A species with no genus, which its line writes as 's__ bar', is a gap
    and a name tax2tree refuses; reading the line would fail instead."""
    lineage = "d__dA; p__pA; c__cA; o__oA; f__fA; g__; s__ bar"
    for name in ("primary", "secondary"):
        con.execute(
            f"CREATE TABLE taxonomy_{name} (id VARCHAR, "
            + ", ".join(f'"{field}" VARCHAR' for field in LINEAGE_FIELDS)
            + ", lineage VARCHAR)"
        )
    con.execute(
        "INSERT INTO taxonomy_primary VALUES "
        "('L1', 'dA', 'pA', 'cA', 'oA', 'fA', NULL, ' bar', NULL, ?)",
        [lineage],
    )
    write_tree(con, tmp_path)
    miintax.output.check_outputs(con)
    assert violations(con) == [
        ("I4", "primary", "L1", "g__", lineage),
        ("I6", "primary", "L1", "s__ bar", "starts or ends with whitespace"),
    ]


def test_a_violation_kind_the_check_doesnt_know_raises(con, tmp_path):
    """Every kind of problem miint reports is one of the invariants, or the check fails
    naming it: a kind miint adds later, or an id empty in the taxonomy but not in the
    lines, is never dropped silently."""
    with pytest.raises(ValueError, match="invalid_id"):
        columns(con, tmp_path, [("primary", "", named("dA"))], lines=CLEAN)


# --- the report ------------------------------------------------------------------------

# Two labels under two parents, at family and species, and an id twice in a file.
MIXED = [
    *CLEAN,
    ("primary", "G1", G1),
    ("primary", "G2", gg2("dA", "pA", "cA", "oB", "fA", "gB", "gB sC")),
    ("secondary", "L3", gg2("dA", "pA", "cA", "oB", "fA", "gC", "gB sC")),
]


def test_summary_counts_each_invariant(con, tmp_path):
    """Per invariant: what it says, how many violations, and where they are: I1's
    labels by rank, domain first, and the other invariants' ids by file."""
    check(con, tmp_path, MIXED)
    assert summary(con) == [
        ("I1", "each label has one parent", 2, [("family", 1), ("species", 1)]),
        ("I2", "each id appears once per file", 1, [("primary", 1)]),
        ("I3", "every id is a tree tip", 0, []),
        ("I4", "no gaps between ranks", 0, []),
        ("I6", "every name is one tax2tree accepts", 0, []),
    ]


def test_the_report_states_each_invariant_with_examples(con, tmp_path):
    """The report has a line per invariant, saying whether it holds, and under each
    violated one its violations, labels in rank order."""
    check(con, tmp_path, MIXED)
    assert report(con) == (
        "I1 each label has one parent: violated by 2 labels (family 1, species 1)\n"
        "  f__fA: o__oA (primary 3, secondary 1); o__oB (primary 1, secondary 1)\n"
        "  s__gB sC: g__gB (primary 1); g__gC (secondary 1)\n"
        "I2 each id appears once per file: violated by 1 id (primary 1)\n"
        "  primary G1: 2 lines\n"
        "I3 every id is a tree tip: holds\n"
        "I4 no gaps between ranks: holds\n"
        "I6 every name is one tax2tree accepts: holds"
    )


def test_the_report_shows_five_examples_per_invariant(con, tmp_path):
    """The reference build violates I1 41 times; the report stays readable by showing
    five of each invariant's violations and counting the rest. Every one is in
    invariant_violations."""
    missing = [
        ("primary", f"X{n}", gg2("dA", "pA", "cA", "oA", "fA", "gA", f"gA s{n}"))
        for n in range(7)
    ]
    check(con, tmp_path, [*CLEAN, *missing])
    assert report(con).splitlines()[2:9] == [
        "I3 every id is a tree tip: violated by 7 ids (primary 7)",
        "  primary X0",
        "  primary X1",
        "  primary X2",
        "  primary X3",
        "  primary X4",
        "  and 2 more",
    ]


# --- a build ---------------------------------------------------------------------------


def test_a_build_checks_its_own_lines(con, tmp_path):
    """A build checks the lines it will write, from both taxonomy tables, so the
    files on disk are the ones checked. The tiny build holds every invariant."""
    build(con, **write_build_inputs(tmp_path))
    expected = [
        (file, *line.split("\t"))
        for file, text in (("primary", BUILD_PRIMARY), ("secondary", BUILD_SECONDARY))
        for line in text.splitlines()
    ]
    rows = con.execute("SELECT file, id, lineage FROM lines").fetchall()
    assert sorted(rows) == sorted(expected)
    assert violations(con) == []


def test_a_build_that_violates_an_invariant_writes_no_file(con, tmp_path):
    """The conflicting build's secondary file puts g__Quasibacillus, a genus GTDB
    lacks, under f__Bacillaceae for one record and f__Planococcaceae for another, as
    LTP files them. The build keeps the violation in invariant_violations, and writing fails before either file
    is written, saying where to look and how to write them anyway."""
    build(con, **write_conflict_inputs(tmp_path))
    assert violations(con) == [
        (
            "I1",
            None,
            None,
            "g__Quasibacillus",
            "f__Bacillaceae (secondary 1); f__Planococcaceae (secondary 1)",
        ),
    ]
    assert issubclass(InvariantViolations, ValueError)
    message = (
        r"1 invariant violation \(I1: 1 label\): see invariant_violations in the "
        r"database; --allow-violations writes the files anyway"
    )
    with pytest.raises(InvariantViolations, match=message):
        write_outputs(con, str(tmp_path / "out"))
    assert not list(tmp_path.glob("out.*"))


def test_allow_violations_writes_the_files_and_logs_each_invariant(
    con, tmp_path, caplog
):
    """Measuring a build that violates an invariant needs its files: with
    allow_violations they are written as usual, and each violated invariant is logged
    as a warning."""
    build(con, **write_conflict_inputs(tmp_path))
    caplog.set_level(logging.WARNING, logger="miintax")
    caplog.clear()
    write_outputs(con, str(tmp_path / "out"), allow_violations=True)
    assert (tmp_path / "out.primary.tsv").read_bytes() == CONFLICT_PRIMARY.encode()
    assert (tmp_path / "out.secondary.tsv").read_bytes() == CONFLICT_SECONDARY.encode()
    warnings = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert warnings == [
        "I1 each label has one parent: violated by 1 label (genus 1)",
    ]
