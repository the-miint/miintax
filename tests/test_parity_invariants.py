"""The invariant baseline on the reference inputs, which fixes to the build are measured
against, and I5: two builds from the same inputs are identical.

The reference build violates I1, because the secondary fill puts some LTP labels under
parents GTDB doesn't give them, so its files are written with allow_violations. pltax's
ref1 violates I1 for the same reason.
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
]


def build_reference(con, parity_directory, parity_input):
    """Build from the raw reference inputs on con."""
    gtdb = str(parity_directory("../gtdb-r232"))
    build(
        con,
        tree=str(parity_input("tree")),
        gtdb_metadata=[gtdb],
        gtdb_qc_failed=gtdb,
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


def test_the_reference_builds_baseline(con, tmp_path, parity_directory, parity_input):
    """The build violates I1 for 25 labels (family 1, genus 24), every one involving
    the secondary file: 11 have two parents within the secondary file alone, none
    within the primary. One is f__Bacillaceae, under o__Bacillales in GTDB and under
    o__Caryophanales in 24 records the secondary file completes from LTP. I2-I4
    hold. Type strains complete most records in the primary file, so few reach the
    secondary file. Checking the written files, as miintax check does, finds the same
    violations."""
    build_reference(con, parity_directory, parity_input)
    assert summary(con) == [
        ("I1", "each label has one parent", 25, [("family", 1), ("genus", 24)]),
        *HOLDS,
    ]
    involving = con.execute(
        "SELECT count(*) FROM invariant_violations WHERE contains(detail, 'secondary')"
    ).fetchone()[0]
    assert involving == 25
    assert within(con) == (11, 0)
    detail = con.execute(
        "SELECT detail FROM invariant_violations WHERE label = 'f__Bacillaceae'"
    ).fetchone()[0]
    assert detail == (
        "o__Bacillales (primary 69, secondary 1); o__Caryophanales (secondary 24)"
    )

    prefix = str(tmp_path / "build")
    write_outputs(con, prefix, allow_violations=True)
    with connect() as files:
        read_outputs(files, prefix, "lines")
        load_tree(files, str(parity_input("tree")))
        check_invariants(files)
        assert violations(files) == violations(con)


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
            write_outputs(con, str(tmp_path / name), allow_violations=True)
    for file in ("primary", "secondary"):
        a = (tmp_path / f"a.{file}.tsv").read_bytes()
        assert a == (tmp_path / f"b.{file}.tsv").read_bytes()
    with connect() as con:
        read_side(con, "old", str(tmp_path / "a"))
        read_side(con, "new", str(tmp_path / "b"))
        diff_outputs(con)
        assert con.execute("SELECT count(*) FROM output_diff").fetchone()[0] == 0
