"""The invariant baseline on the reference inputs, which fixes to the build are measured
against, and I5: two builds from the same inputs are identical.

The reference build holds every invariant, so its files are written as a release's would
be. pltax's ref1 violates I1, because its secondary fill puts some LTP labels under
parents GTDB doesn't give them.
"""

import pytest

from miintax.db import connect
from miintax.diff import diff_outputs, read_side
from miintax.invariants import check_invariants, summary
from miintax.output import read_outputs, write_outputs
from miintax.pipeline import build
from miintax.tree import load_tree

pytestmark = pytest.mark.parity

HOLDS = [
    ("I2", "each id appears once per file", 0, []),
    ("I3", "every id is a tree tip", 0, []),
    ("I4", "no gaps between ranks", 0, []),
    ("I6", "every name is one tax2tree accepts", 0, []),
]


def build_reference(con, parity_directory, parity_input):
    """Build from the raw reference inputs on con."""
    gtdb = str(parity_directory("../gtdb-r232"))
    build(
        con,
        tree=str(parity_input("tree")),
        gtdb_metadata=[gtdb],
        ltp=str(parity_input("ltp_csv")),
        taxdump=str(parity_input("ncbi_taxdump")),
    )


def violations(con):
    return sorted(con.execute("SELECT * FROM invariant_violations").fetchall(), key=str)


def within(con):
    """The I1 labels with more than one parent within the secondary file alone, and
    within the primary file alone, read from their details: each parent's entry
    counts its lines per file."""

    def parents_in(file):
        return (
            f"len(list_filter(string_split(detail, '; '), "
            f"lambda p: contains(p, '{file} ')))"
        )

    return con.execute(
        f"""SELECT count(*) FILTER ({parents_in("secondary")} > 1),
                   count(*) FILTER ({parents_in("primary")} > 1)
            FROM invariant_violations WHERE invariant = 'I1'"""
    ).fetchone()


def test_the_reference_build_holds_every_invariant(
    con, tmp_path, parity_directory, parity_input
):
    """Every label has one parent over both files, each id appears once per file, every
    id is a tree tip, no rank is empty above a set one, and every name is one tax2tree
    accepts, so the files are written without allow_violations. Checking the written files, as miintax check does, finds
    no violation either. Before the consensus parent and the secondary file's anchor,
    the secondary file put 24 labels under a second parent."""
    build_reference(con, parity_directory, parity_input)
    assert summary(con) == [("I1", "each label has one parent", 0, []), *HOLDS]

    prefix = str(tmp_path / "build")
    write_outputs(con, prefix)
    with connect() as files:
        read_outputs(files, prefix, "lines")
        load_tree(files, str(parity_input("tree")))
        check_invariants(files)
        assert violations(files) == []


def test_pltaxs_baseline(con, parity_file, parity_input):
    """pltax's ref1 violates I1 for 18 labels (order 1, genus 17): 9 have two parents
    within the secondary file alone, and 1 within the primary. I2-I4 hold."""
    primary = str(parity_file("ref1.primary.tsv"))
    parity_file("ref1.secondary.tsv")
    read_outputs(con, primary.removesuffix(".primary.tsv"), "lines")
    load_tree(con, str(parity_input("tree")))
    check_invariants(con)
    assert summary(con) == [
        ("I1", "each label has one parent", 18, [("order", 1), ("genus", 17)]),
        *HOLDS,
    ]
    assert within(con) == (9, 1)


def test_two_builds_are_identical(tmp_path, parity_directory, parity_input):
    """I5: two builds from the same inputs write the same bytes, and diff finds no
    change between them. Every choice is a deterministic function of the inputs."""
    for name in ("a", "b"):
        with connect() as con:
            build_reference(con, parity_directory, parity_input)
            write_outputs(con, str(tmp_path / name))
    for file in ("primary", "secondary"):
        a = (tmp_path / f"a.{file}.tsv").read_bytes()
        assert a == (tmp_path / f"b.{file}.tsv").read_bytes()
    with connect() as con:
        read_side(con, "old", str(tmp_path / "a"))
        read_side(con, "new", str(tmp_path / "b"))
        diff_outputs(con)
        assert con.execute("SELECT count(*) FROM output_diff").fetchone()[0] == 0
