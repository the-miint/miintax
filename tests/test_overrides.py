"""Overrides: curated lineages for tree tips, from a file with one JSON object per
line, one line per tip. An override sets the lineage a tip has in the primary file, in
place of the one the build would give it, and stands only if the final taxonomy holds
every invariant with it and the tree agrees with it. This is how a clade that neither
GTDB nor LTP names, such as chloroplasts or mitochondria, gets a seed for tax2tree,
with no special case for any clade.

The build here has a Bacillus clade (G000000001, AB000001, AB000002), a Rickettsia
genome (G000000002), a genome with only a domain (G000000003), and three tips with no
record (X1, X2, X3), as the tree's placed reads and organelle sequences are.
"""

import gzip
import json

import pytest
from input_files import recorded, write_build_inputs, write_inputs

from miintax.cli import main
from miintax.db import connect
from miintax.invariants import InvariantViolations
from miintax.ledger import NAMES, write_ledger
from miintax.output import write_outputs
from miintax.pipeline import build

FAM = "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae"
GTDB = [
    (1, f"{FAM};Bacillus;Bacillus subtilis", None, None),
    (
        2,
        "Bacteria;Pseudomonadota;Alphaproteobacteria;Rickettsiales;Rickettsiaceae;"
        "Rickettsia;Rickettsia prowazekii",
        None,
        None,
    ),
    (3, "Bacteria", None, None),
]
LTP = [
    ("AB000001", "Bacillus subtilis", f"{FAM};Bacillus"),
    ("AB000002", "Bacillus novus", f"{FAM};Bacillus"),
]
# The Bacillus clade, opening the tree.
BACILLUS = "((G000000001:0.1,AB000001:0.1,AB000002:0.1):0.1,"
# The tree: the Bacillus clade; Rickettsia with the genome with only a domain; and the
# three tips with no record, in a clade of their own.
TREE = BACILLUS + "(G000000002:0.1,G000000003:0.1):0.1,(X1:0.1,X2:0.1,X3:0.1):0.1)root;"
# X1 in the Bacillus clade and X2 beside Rickettsia: two clades, with genomes between
# them.
SPLIT = (
    "((G000000001:0.1,AB000001:0.1,AB000002:0.1,X1:0.1):0.1,"
    "(G000000002:0.1,G000000003:0.1,X2:0.1):0.1,X3:0.1)root;"
)

GENUS = (
    "d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Bacillus"
)
SUBTILIS = f"{GENUS}; s__Bacillus subtilis"
NOVUS = f"{GENUS}; s__Bacillus novus"
# AB000002's line without overrides: matched at genus.
AB2 = f"{GENUS}; s__"
MITO = "d__Bacteria; p__Pseudomonadota; c__Alphaproteobacteria; o__Mitochondria"
MITO_LINE = f"{MITO}; f__; g__; s__"
EVIDENCE = "a test."


def override(tip, lineage, replaces=None, evidence=EVIDENCE):
    """An overrides file line, as an object."""
    return {"tip": tip, "lineage": lineage, "replaces": replaces, "evidence": evidence}


def inputs(directory, overrides, tree=TREE, ltp=LTP):
    """The build's inputs written into directory, as build() keyword arguments, with
    overrides (objects, or lines as written) as its overrides file."""
    directory.mkdir(exist_ok=True)
    kwargs = write_inputs(directory, GTDB, ltp, (), tree)
    path = directory / "overrides.ndjson"
    path.write_text(
        "".join(
            (line if isinstance(line, str) else json.dumps(line)) + "\n"
            for line in overrides
        )
    )
    return kwargs | {"overrides": str(path)}


def lines(con, table="taxonomy_primary"):
    """{id: lineage} of a taxonomy table."""
    return dict(con.execute(f"SELECT id, lineage FROM {table}").fetchall())


def row(con, id):
    """The ledger table's row for id, as a dict of its columns."""
    cursor = con.execute("SELECT * FROM ledger WHERE id = ?", [id])
    names = [d[0] for d in cursor.description]
    found = cursor.fetchall()
    assert len(found) == 1, f"{id} has {len(found)} rows"
    return dict(zip(names, found[0], strict=True))


def provenance(con, id):
    return con.execute(
        "SELECT source, method, rank, n_alternatives, matched_gtdb_id "
        "FROM provenance WHERE id = ?",
        [id],
    ).fetchall()


# --- applying an override -------------------------------------------------------------


def test_a_tip_with_no_record_takes_its_override(con, tmp_path):
    """A tip that is neither an LTP record nor a GTDB genome, as an organelle's 16S
    is, has no line unless an override gives it one. With one, it is in the primary
    file with the override's lineage, so tax2tree has a seed in a clade GTDB and LTP
    don't name. Its provenance and ledger row say where the lineage came from: the
    ledger's source for such a tip is the tree, the only input that has it, and its
    row comes after GTDB's genomes."""
    build(con, **inputs(tmp_path, [override("X1", MITO), override("X2", MITO)]))
    primary = lines(con)
    assert primary["X1"] == MITO_LINE
    assert primary["X2"] == MITO_LINE
    assert "X3" not in primary
    assert provenance(con, "X1") == [("tree", "override", "order", None, None)]
    assert row(con, "X1") == dict.fromkeys(NAMES) | {
        "id": "X1",
        "source": "tree",
        "in_tree": "yes",
        "primary": MITO_LINE,
        "method": "override",
        "rank": "order",
        "decision": "Written to the primary file by line 1 of the overrides file: "
        "a test.",
    }
    assert con.execute("SELECT id FROM ledger").fetchall() == [
        ("AB000001",),
        ("AB000002",),
        ("G000000001",),
        ("G000000002",),
        ("G000000003",),
        ("X1",),
        ("X2",),
    ]


def test_a_tips_override_is_written_to_the_files_and_the_ledger(con, tmp_path):
    """An overridden tip's line is written to the primary file, and its row to the
    ledger, whose header names the overrides file among the build's inputs."""
    kwargs = inputs(tmp_path, [override("X1", MITO)])
    build(con, **kwargs)
    prefix = str(tmp_path / "out")
    write_outputs(con, prefix)
    write_ledger(con, prefix)
    assert f"X1\t{MITO_LINE}\n" in (tmp_path / "out.primary.tsv").read_text()
    with gzip.open(f"{prefix}.ledger.tsv.gz", "rt", encoding="utf-8") as f:
        text = f.read()
    assert f"# input: overrides; source: {kwargs['overrides']};" in text
    assert f"\nX1\ttree\t\t\t\tyes\t{MITO_LINE}\t\toverride\torder\t" in text


def test_a_gtdb_genome_takes_its_override_in_place_of_its_lineage(con, tmp_path):
    """An override may replace a GTDB genome's lineage, not only give a tip with no
    record one, if it states the lineage it replaces. The ledger row keeps the genome's evidence and says which
    lineage the override replaced, and why."""
    build(con, **inputs(tmp_path, [override("G000000001", NOVUS, SUBTILIS)]))
    assert lines(con)["G000000001"] == NOVUS
    assert provenance(con, "G000000001") == [
        ("gtdb", "override", "species", None, None)
    ]
    assert row(con, "G000000001") == dict.fromkeys(NAMES) | {
        "id": "G000000001",
        "source": "GTDB",
        "accession": "RS_GCF_000000001.1",
        "name": "Bacillus subtilis",
        "input_lineage": "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;"
        "f__Bacillaceae;g__Bacillus;s__Bacillus subtilis",
        "in_tree": "yes",
        "primary": NOVUS,
        "method": "override",
        "rank": "species",
        "decision": "Written to the primary file by line 1 of the overrides file, "
        f"in place of {SUBTILIS}: a test.",
        "used_by": "nearest genome of AB000001, AB000002",
    }


def test_an_override_is_evidence_for_no_other_record(con, tmp_path):
    """Overrides apply last, and only to their own tips: a genome overridden is still
    the nearest genome of the LTP records around it, with its GTDB lineage, so an
    override's effect is all in its own row."""
    build(con, **inputs(tmp_path, [override("G000000001", NOVUS, SUBTILIS)]))
    primary = lines(con)
    assert primary["AB000001"] == SUBTILIS
    assert primary["AB000002"] == AB2
    assert row(con, "AB000002")["nearest_genome"] == (
        "RS_GCF_000000001.1, g__Bacillus, s__Bacillus subtilis, distance 0.2"
    )


def test_an_overridden_ltp_record_leaves_the_secondary_file(con, tmp_path):
    """An overridden LTP record has the override's lineage in the primary file, and
    no secondary line: the secondary file completes the build's own lineage, which
    the override replaced. Its ledger row keeps the evidence the build found, and its
    decision keeps what the build decided, up to the lines, which the override's
    sentence replaces."""
    build(con, **inputs(tmp_path, [override("AB000002", NOVUS, AB2)]))
    assert lines(con)["AB000002"] == NOVUS
    assert lines(con, "taxonomy_secondary") == {}
    assert provenance(con, "AB000002") == [("ltp", "override", "species", None, None)]
    with connect() as without:
        build(without, **inputs(tmp_path / "without", []))
        assert lines(without, "taxonomy_secondary") == {"AB000002": NOVUS}
        before = row(without, "AB000002")
    assert row(con, "AB000002") == before | {
        "primary": NOVUS,
        "secondary": None,
        "method": "override",
        "rank": "species",
        "n_alternatives": None,
        "secondary_name": None,
        "decision": "Its species isn't in GTDB; its genus, Bacillus, is. Its nearest "
        "genome, RS_GCF_000000001.1, is in Bacillus too. Written to the primary file "
        f"by line 1 of the overrides file, in place of {AB2}: a test.",
    }


def test_a_genome_with_only_a_domain_can_take_an_override(con, tmp_path):
    """A GTDB genome with only a domain is written to neither file, so an override
    of it replaces nothing: replaces is null. It is still not searched, since the
    passes ran before the override."""
    build(con, **inputs(tmp_path, [override("G000000003", MITO)]))
    assert lines(con)["G000000003"] == MITO_LINE
    got = row(con, "G000000003")
    assert (got["source"], got["method"], got["rank"]) == ("GTDB", "override", "order")
    assert got["decision"] == (
        "GTDB gives it only a domain, so it isn't searched. Written to the primary "
        "file by line 1 of the overrides file: a test."
    )


def test_an_empty_overrides_file_changes_nothing(con, tmp_path):
    """An empty overrides file overrides nothing: the build's tables are those of a
    build without one, so overrides change a build only through their lines."""
    build(con, **inputs(tmp_path, []))
    with connect() as without:
        kwargs = inputs(tmp_path / "without", [])
        del kwargs["overrides"]
        build(without, **kwargs)
        for table in ("taxonomy_primary", "taxonomy_secondary", "provenance", "ledger"):
            query = f"SELECT * FROM {table} ORDER BY ALL"
            assert con.execute(query).fetchall() == without.execute(query).fetchall(), (
                table
            )


def test_an_overrides_file_is_an_input(con, tmp_path):
    """A build with overrides records the file among its inputs, with its checksum,
    so the ledger says exactly which overrides a build used."""
    kwargs = inputs(tmp_path, [override("X1", MITO)])
    build(con, **kwargs)
    got = con.execute(
        "SELECT role, source, release, path, bytes, sha256 FROM build_inputs "
        "WHERE role = 'overrides'"
    ).fetchall()
    path = kwargs["overrides"]
    assert got == [recorded("overrides", path, path)]


# --- the checks -----------------------------------------------------------------------


# Each override that fails the build, and what the error names.
FAILURES = {
    "not JSON": (['{"tip": "X1",'], r"line 1: not a JSON object"),
    "a missing key": (
        [{"tip": "X1", "lineage": MITO, "evidence": EVIDENCE}],
        r"line 1: .*keys",
    ),
    "an extra key": ([override("X1", MITO) | {"rank": "order"}], r"line 1: .*keys"),
    "no evidence": (
        [override("X1", MITO, evidence="")],
        r"line 1: tip X1: no evidence",
    ),
    # The ledger's reader would end the row at '#'.
    "a # in the evidence": (
        [override("X1", MITO, evidence="see #3")],
        r"line 1: tip X1: .*evidence",
    ),
    # The primary file would give the tip an empty line, a seed with no name.
    "a lineage that names no taxon": (
        [override("X1", "d__")],
        r"line 1: tip X1: its lineage names no taxon",
    ),
    "a replaces that names no taxon": (
        [override("X1", MITO, replaces="d__; p__; c__")],
        r"line 1: tip X1: replaces names no taxon",
    ),
    # The ledger's reader would end the row at '#', and read '"' as a quote.
    "a # in the lineage": (
        [override("X1", "d__Bacteria; p__Foo#1")],
        r"line 1: tip X1: its lineage holds .*ledger",
    ),
    'a " in the lineage': (
        [override("X1", 'd__Bacteria; p__Ba"r')],
        r"line 1: tip X1: its lineage holds .*ledger",
    ),
    "a # in replaces": (
        [override("G000000001", MITO, replaces=f"{SUBTILIS}#")],
        r"line 1: tip G000000001: replaces holds .*ledger",
    ),
    "an unreadable lineage": (
        [override("X1", "d__Bacteria; c__Alphaproteobacteria")],
        r"line 1: tip X1: .*lineage",
    ),
    "a gap": (
        [override("X1", "d__Bacteria; p__; c__Alphaproteobacteria")],
        r"line 1: tip X1: .*gap",
    ),
    "a strain": ([override("X1", f"{MITO_LINE}; t__x")], r"line 1: tip X1: .*strain"),
    "a name tax2tree refuses": (
        [override("X1", f"{MITO[: -len('o__Mitochondria')]}o__f__Mitochondria")],
        r"line 1: tip X1: .*f__Mitochondria",
    ),
    "a tip on two lines": (
        [override("X1", MITO), override("X1", MITO)],
        r"tip X1 is on lines 1 and 2",
    ),
    "a tip not in the tree": (
        [override("Y1", MITO)],
        r"line 1: tip Y1: not a tip of the tree",
    ),
    "replaces null where the tip has a lineage": (
        [override("G000000001", NOVUS)],
        r"line 1: tip G000000001: .*replaces",
    ),
    "replaces another lineage than the tip's": (
        [override("G000000001", NOVUS, f"{GENUS}; s__Bacillus cereus")],
        r"line 1: tip G000000001: .*replaces",
    ),
    "replaces set where the tip has no lineage": (
        [override("X1", MITO, SUBTILIS)],
        r"line 1: tip X1: .*replaces",
    ),
    "an override equal to what it replaces": (
        [override("G000000001", SUBTILIS, SUBTILIS)],
        r"line 1: tip G000000001: .*overrides nothing",
    ),
    "a misspelt name above the deepest": (
        [
            override(
                "X1",
                "d__Bacteria; p__Pseudomonadota; c__Alphaproteobacterium; "
                "o__Mitochondria",
            )
        ],
        r"line 1: tip X1: .*c__Alphaproteobacterium.* not in the taxonomy",
    ),
    "two new names": (
        [override("X1", f"{MITO}; f__Mitochondria")],
        r"line 1: tip X1: .*o__Mitochondria.* not in the taxonomy",
    ),
    "a name above under another parent": (
        [
            override(
                "X1",
                "d__Bacteria; p__Bacillota; c__Alphaproteobacteria; o__Mitochondria",
            )
        ],
        r"line 1: tip X1: .*c__Alphaproteobacteria.* not in the taxonomy",
    ),
}


@pytest.mark.parametrize(
    "overrides, message", FAILURES.values(), ids=list(FAILURES.keys())
)
def test_an_override_that_fails_a_check_fails_the_build(
    con, tmp_path, overrides, message
):
    """Each check fails the build, naming the line and the tip, so a broken, stale or
    contradicted override is fixed by its curator, never skipped. An override's
    record is checked against what the build would write without it, so a change to
    GTDB, LTP or the passes fails it until its curator looks again. An override
    introduces at most one name, its deepest: a name above it must already be in the
    taxonomy, under the same names, so a misspelling, or Cyanobacteriia under another
    phylum, fails here."""
    with pytest.raises(ValueError, match=message):
        build(con, **inputs(tmp_path, overrides))


@pytest.mark.parametrize(
    "tree, intruder",
    [
        (SPLIT, "G000000001"),
        # One clade, with a genome inside it.
        (
            BACILLUS + "(X1:0.1,(X2:0.1,G000000002:0.1):0.1):0.1,"
            "G000000003:0.1,X3:0.1)root;",
            "G000000002",
        ),
        # One clade, with an LTP record inside it.
        (
            "((G000000001:0.1,AB000002:0.1):0.1,(X1:0.1,(X2:0.1,AB000001:0.1):0.1):0.1,"
            "(G000000002:0.1,G000000003:0.1):0.1,X3:0.1)root;",
            "AB000001",
        ),
    ],
    ids=["two clades", "a genome inside", "an LTP record inside"],
)
def test_a_new_name_the_tree_contradicts_fails_the_build(con, tmp_path, tree, intruder):
    """A new name's tips must form a clade that holds no other tip with a lineage.
    Otherwise tax2tree would put the name on one clade and misname the other
    tips, or take a genome or type strain into it; the build fails, naming the name
    and a tip that contradicts it."""
    overrides = [override("X1", MITO), override("X2", MITO)]
    with pytest.raises(ValueError, match=rf"o__Mitochondria.*{intruder}"):
        build(con, **inputs(tmp_path, overrides, tree))


def test_a_line_that_stops_above_a_new_names_rank_contradicts_it(con, tmp_path):
    """A tip whose line stops above a new name's rank lacks the name, so the name's
    clade may not hold it: AB000002, the type strain of Bacillus novus, whose line
    stops at its genus, inside the clade of a new Bacillus foo fails the build, and
    the curator looks at it."""
    tree = (
        "((G000000001:0.1,AB000001:0.1):0.1,(X1:0.1,(X2:0.1,AB000002:0.1):0.1):0.1,"
        "(G000000002:0.1,G000000003:0.1):0.1,X3:0.1)root;"
    )
    foo = f"{GENUS}; s__Bacillus foo"
    overrides = [override("X1", foo), override("X2", foo)]
    with pytest.raises(ValueError, match=r"s__Bacillus foo .*AB000002"):
        build(con, **inputs(tmp_path, overrides, tree))


def test_a_name_only_the_secondary_file_has_is_checked_against_the_tree(con, tmp_path):
    """tax2tree's secondary taxonomy only fills in a tip's ranks below its node's
    name, so a name only the secondary file has has no seed, and an override makes
    the first. Its tips must form a clade, as a name new to both files must: Bacillus
    novus, which only AB000002's secondary line has, on two clades with genomes
    between them fails the build."""
    overrides = [override("X1", NOVUS), override("X2", NOVUS)]
    with pytest.raises(ValueError, match=r"s__Bacillus novus .*G000000001"):
        build(con, **inputs(tmp_path, overrides, SPLIT))


def test_a_parent_only_the_secondary_file_has_is_checked_against_the_tree(
    con, tmp_path
):
    """An override brings every name of its lineage into the primary file, so a name
    above its deepest that only the secondary file has is checked against the tree
    too: Fooella, which only AB000003's secondary line has, above two new species, one
    on each of two clades, fails the build, though each species is a clade of one
    tip."""
    ltp = [*LTP, ("AB000003", "Fooella bar", f"{FAM};Fooella")]
    tree = SPLIT.replace("X3:0.1)", "X3:0.1,AB000003:0.1)")
    fooella = f"{GENUS.removesuffix('g__Bacillus')}g__Fooella"
    overrides = [
        override("X1", f"{fooella}; s__Fooella baz"),
        override("X2", f"{fooella}; s__Fooella qux"),
    ]
    with pytest.raises(ValueError, match=r"g__Fooella \(lines 1 and 2\).*G000000001"):
        build(con, **inputs(tmp_path, overrides, tree, ltp))


def test_tips_without_a_lineage_dont_contradict_a_new_name(con, tmp_path):
    """Tips with no lineage, such as placed reads, and a genome with only a domain,
    say nothing about a clade's name, so a new name's clade may hold them."""
    tree = BACILLUS + (
        "G000000002:0.1,(X1:0.1,(X2:0.1,X3:0.1,G000000003:0.1):0.1):0.1)root;"
    )
    build(con, **inputs(tmp_path, [override("X1", MITO), override("X2", MITO)], tree))
    assert lines(con)["X2"] == MITO_LINE


def test_an_override_into_an_existing_taxon_has_no_tree_check(con, tmp_path):
    """An override that introduces no name puts its tip in a taxon the build already
    has, whose other tips are wherever tax2tree finds them, so the tree isn't
    checked: X1 joins Bacillus from outside its clade."""
    build(con, **inputs(tmp_path, [override("X1", GENUS)]))
    assert lines(con)["X1"] == AB2


def test_one_new_name_under_two_parents_violates_i1(con, tmp_path):
    """Two overrides giving one new name different parents pass the overrides'
    checks, each name above being in the taxonomy, but violate I1 in the final
    taxonomy, so no file is written."""
    overrides = [
        override("X1", MITO),
        override("X2", "d__Bacteria; p__Bacillota; c__Bacilli; o__Mitochondria"),
    ]
    build(con, **inputs(tmp_path, overrides))
    assert con.execute(
        "SELECT label FROM invariant_violations WHERE invariant = 'I1'"
    ).fetchall() == [("o__Mitochondria",)]
    with pytest.raises(InvariantViolations):
        write_outputs(con, str(tmp_path / "out"))


# --- the command line -----------------------------------------------------------------
# These are here rather than in test_cli.py, whose builds already make it the longest
# file of the unit tier, which runs a file's tests on one worker.


@pytest.fixture
def cli_inputs(tmp_path):
    """The tiny build's input files (input_files.py), as build() keyword arguments."""
    directory = tmp_path / "inputs"
    directory.mkdir()
    return write_build_inputs(directory)


def arguments(inputs, output, *extra):
    """The build command for build() keyword arguments inputs, writing to output."""
    argv = ["build"]
    for path in inputs["gtdb_metadata"]:
        argv += ["--gtdb-metadata", path]
    for option, key in (("--ltp", "ltp"), ("--taxdump", "taxdump"), ("--tree", "tree")):
        argv += [option, inputs[key]]
    return [*argv, "--output", str(output), *extra]


# The tiny build's genome with only a domain, which has no line, put in Bacillus.
G4_OVERRIDE = (
    '{"tip": "G000000004", "lineage": "d__Bacteria; p__Bacillota; c__Bacilli; '
    'o__Bacillales; f__Bacillaceae; g__Bacillus", "replaces": null, '
    '"evidence": "a test."}\n'
)


def test_overrides_names_the_overrides_file(cli_inputs, tmp_path):
    """--overrides gives tips the lineages its file states: here the genome with only
    a domain, which otherwise has no line, is written in Bacillus."""
    path = tmp_path / "overrides.ndjson"
    path.write_text(G4_OVERRIDE)
    assert main(arguments(cli_inputs, tmp_path / "out", "--overrides", str(path))) == 0
    assert (
        "G000000004\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
        "f__Bacillaceae; g__Bacillus; s__\n"
    ) in (tmp_path / "out.primary.tsv").read_text()


def test_a_missing_overrides_file_exits_2(cli_inputs, tmp_path, capsys):
    """An overrides file that doesn't exist is a usage error, reported before
    anything is created."""
    missing = tmp_path / "missing.ndjson"
    argv = arguments(cli_inputs, tmp_path / "out", "--overrides", str(missing))
    with pytest.raises(SystemExit) as exit:
        main(argv)
    assert exit.value.code == 2
    assert f"--overrides: no file {missing}" in capsys.readouterr().err
    assert not (tmp_path / "out.duckdb").exists()


def test_a_stale_override_exits_1_naming_the_tip(cli_inputs, tmp_path, capsys):
    """An override whose tip would have another lineage than it states fails the
    build: it exits 1, naming the tip, and writes no file."""
    path = tmp_path / "overrides.ndjson"
    path.write_text(G4_OVERRIDE.replace("G000000004", "G000000001"))
    assert main(arguments(cli_inputs, tmp_path / "out", "--overrides", str(path))) == 1
    assert "G000000001" in capsys.readouterr().err
    assert not (tmp_path / "out.primary.tsv").exists()
