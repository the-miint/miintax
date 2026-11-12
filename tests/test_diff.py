"""miintax diff: what changed between two outputs, line by line, joined with each
side's provenance, so that every change a fix makes can be explained. Two builds from
the same inputs must not differ at all (I5)."""

import pytest
from input_files import gg2

from miintax.db import connect
from miintax.diff import diff_outputs, read_side, report, summary

PROVENANCE = (
    "id VARCHAR, source VARCHAR, method VARCHAR, rank VARCHAR, "
    "n_alternatives BIGINT, matched_gtdb_id VARCHAR"
)

SPECIES_A = gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sA")
# G1 is unchanged. L1 changes at species and L2 at genus; L3 is removed and L4 added.
# L2 leaves the secondary file, since it is now complete.
OLD_LINES = [
    ("primary", "G1", SPECIES_A),
    ("primary", "L1", SPECIES_A),
    ("primary", "L2", gg2("dA", "pA", "cA", "oA", "fA", "gA")),
    ("primary", "L3", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sC")),
    ("secondary", "L2", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sZ")),
]
NEW_LINES = [
    ("primary", "G1", SPECIES_A),
    ("primary", "L1", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sB")),
    ("primary", "L2", gg2("dA", "pA", "cA", "oA", "fA", "gB", "gB sC")),
    ("primary", "L4", gg2("dA", "pA", "cA", "oA", "fA", "gA", "gA sD")),
]
OLD_PROVENANCE = [
    ("G1", "gtdb", None, None, None, None),
    ("L1", "ltp", "exact", "species", 1, None),
    ("L2", "ltp", "exact", "genus", 1, None),
    ("L3", "ltp", "exact", "species", 1, None),
]
NEW_PROVENANCE = [
    ("G1", "gtdb", None, None, None, None),
    ("L1", "ltp", "phylogenetic", "species", 2, "G1"),
    ("L2", "ltp", "phylogenetic", "species", 1, "G1"),
    ("L4", "ltp", "exact", "species", 1, None),
]

COLUMNS = [
    "file",
    "id",
    "change",
    "source",
    "rank",
    "old_lineage",
    "new_lineage",
    "old_method",
    "old_rank",
    "new_method",
    "new_rank",
    "new_n_alternatives",
    "new_matched_gtdb_id",
]


def side(con, name, lines, provenance=()):
    """Create name_lines and name_provenance from rows."""
    con.execute(
        f"CREATE TABLE {name}_lines (file VARCHAR, id VARCHAR, lineage VARCHAR)"
    )
    if lines:
        con.executemany(f"INSERT INTO {name}_lines VALUES (?, ?, ?)", list(lines))
    con.execute(f"CREATE TABLE {name}_provenance ({PROVENANCE})")
    if provenance:
        con.executemany(
            f"INSERT INTO {name}_provenance VALUES (?, ?, ?, ?, ?, ?)", list(provenance)
        )


def diff_rows(con):
    rows = con.execute("SELECT * FROM output_diff").fetchall()
    return sorted(rows, key=str)


@pytest.fixture
def changes(con):
    """A connection after diffing OLD_LINES against NEW_LINES, with provenance."""
    side(con, "old", OLD_LINES, OLD_PROVENANCE)
    side(con, "new", NEW_LINES, NEW_PROVENANCE)
    diff_outputs(con)
    return con


def test_each_changed_line_has_its_rank_and_provenance(changes):
    """A line is added, removed, or changed, and a changed line has the most general
    rank whose label changed. Each side's provenance explains it: L1 was an exact
    match and is now placed by the tree, by G1, out of two pieces. Provenance is per
    record, so L2's secondary line, which is removed, still shows how L2 is now
    assigned. Unchanged lines are left out."""
    described = changes.execute("DESCRIBE output_diff").fetchall()
    assert [row[0] for row in described] == COLUMNS
    assert diff_rows(changes) == [
        (
            "primary",
            "L1",
            "changed",
            "ltp",
            "species",
            SPECIES_A,
            NEW_LINES[1][2],
            "exact",
            "species",
            "phylogenetic",
            "species",
            2,
            "G1",
        ),
        (
            "primary",
            "L2",
            "changed",
            "ltp",
            "genus",
            OLD_LINES[2][2],
            NEW_LINES[2][2],
            "exact",
            "genus",
            "phylogenetic",
            "species",
            1,
            "G1",
        ),
        (
            "primary",
            "L3",
            "removed",
            "ltp",
            None,
            OLD_LINES[3][2],
            None,
            "exact",
            "species",
            None,
            None,
            None,
            None,
        ),
        (
            "primary",
            "L4",
            "added",
            "ltp",
            None,
            None,
            NEW_LINES[3][2],
            None,
            None,
            "exact",
            "species",
            1,
            None,
        ),
        (
            "secondary",
            "L2",
            "removed",
            "ltp",
            None,
            OLD_LINES[4][2],
            None,
            "exact",
            "genus",
            "phylogenetic",
            "species",
            1,
            "G1",
        ),
    ]


def test_identical_outputs_have_no_rows(con):
    """Two builds from the same inputs must not differ (I5): the diff is empty."""
    side(con, "old", OLD_LINES, OLD_PROVENANCE)
    side(con, "new", OLD_LINES, NEW_PROVENANCE)
    diff_outputs(con)
    assert diff_rows(con) == []
    assert report(con) == (
        "primary: 4 lines -> 4 lines; identical\nsecondary: 1 line -> 1 line; identical"
    )


def test_an_id_twice_in_one_file_raises(con):
    """Lines are paired by file and id, so an id twice in one file (an I2 violation)
    can't be paired; the diff fails, naming it, rather than pair it arbitrarily."""
    side(con, "old", [*OLD_LINES, ("primary", "G1", SPECIES_A)])
    side(con, "new", NEW_LINES)
    with pytest.raises(ValueError, match="G1"):
        diff_outputs(con)


def test_the_summary_counts_changes_per_file(changes):
    """Per file: the lines on each side; the lines added, removed and changed; the
    changed lines by rank, domain first; and the changed LTP lines by their old and
    new method."""
    assert summary(changes) == {
        "primary": {
            "old": 4,
            "new": 4,
            "added": 1,
            "removed": 1,
            "changed": 2,
            "by_rank": [("genus", 1), ("species", 1)],
            "by_method": [("exact", "phylogenetic", 2)],
        },
        "secondary": {
            "old": 1,
            "new": 0,
            "added": 0,
            "removed": 1,
            "changed": 0,
            "by_rank": [],
            "by_method": [],
        },
    }


def test_the_report_states_the_summary(changes):
    """The report is the summary as text, one paragraph per file."""
    assert report(changes) == (
        "primary: 4 lines -> 4 lines; 1 added, 1 removed, 2 changed\n"
        "  changed by rank: genus 1, species 1\n"
        "  changed LTP lines by method: exact -> phylogenetic 2\n"
        "secondary: 1 line -> 0 lines; 0 added, 1 removed, 0 changed"
    )


# --- reading a side from its files -----------------------------------------------------


def write_output(directory, name, lines, provenance=None, built=None):
    """Write lines as an output's two files under prefix directory/name; return the
    prefix. If provenance is given, also write a build's database beside them, holding
    provenance and the taxonomy tables the build wrote its files from: built's lines,
    by default lines."""
    prefix = directory / name
    for file in ("primary", "secondary"):
        text = "".join(f"{id}\t{lineage}\n" for f, id, lineage in lines if f == file)
        (directory / f"{name}.{file}.tsv").write_text(text)
    if provenance is not None:
        with connect(f"{prefix}.duckdb") as database:
            database.execute(f"CREATE TABLE provenance ({PROVENANCE})")
            database.executemany(
                "INSERT INTO provenance VALUES (?, ?, ?, ?, ?, ?)", list(provenance)
            )
            for file in ("primary", "secondary"):
                table = f"taxonomy_{file}"
                database.execute(f"CREATE TABLE {table} (id VARCHAR, lineage VARCHAR)")
                rows = [(i, line) for f, i, line in built or lines if f == file]
                if rows:
                    database.executemany(f"INSERT INTO {table} VALUES (?, ?)", rows)
    return str(prefix)


def test_a_side_takes_provenance_from_its_database_if_it_has_one(con, tmp_path):
    """A build keeps PREFIX.duckdb, and its provenance explains its lines. pltax's
    output has no database, so that side has no provenance, and read_side says so by
    returning None instead of the database it read."""
    old = write_output(tmp_path, "old", OLD_LINES)
    new = write_output(tmp_path, "new", NEW_LINES, NEW_PROVENANCE)
    assert read_side(con, "old", old) is None
    assert read_side(con, "new", new) == f"{new}.duckdb"
    assert con.execute("SELECT count(*) FROM old_provenance").fetchone()[0] == 0
    diff_outputs(con)
    row = con.execute("SELECT * FROM output_diff WHERE id = 'L1'").fetchone()
    assert row == (
        "primary",
        "L1",
        "changed",
        "ltp",
        "species",
        SPECIES_A,
        NEW_LINES[1][2],
        None,
        None,
        "phylogenetic",
        "species",
        2,
        "G1",
    )


def test_a_side_reads_the_database_it_is_given(con, tmp_path):
    """A build's database can be elsewhere (--database), so it can be named. It holds
    the files' lines, in both files."""
    new = write_output(tmp_path, "new", OLD_LINES)
    elsewhere = write_output(tmp_path, "elsewhere", OLD_LINES, OLD_PROVENANCE)
    database = f"{elsewhere}.duckdb"
    assert read_side(con, "new", new, database=database) == database
    assert con.execute("SELECT count(*) FROM new_provenance").fetchone()[0] == 4


def test_a_database_of_other_files_raises(con, tmp_path):
    """Provenance is joined by id, so a database left from another build would explain
    the lines with the wrong build's methods, silently. A database whose taxonomy
    tables don't hold exactly the files' lines is refused, naming it."""
    new = write_output(tmp_path, "new", NEW_LINES, NEW_PROVENANCE, built=OLD_LINES)
    with pytest.raises(ValueError, match=r"new\.duckdb doesn't hold the lines"):
        read_side(con, "new", new)


def test_a_database_that_does_not_exist_raises(con, tmp_path):
    """A database named but missing is a mistake, not a side without provenance."""
    new = write_output(tmp_path, "new", NEW_LINES)
    missing = tmp_path / "missing.duckdb"
    with pytest.raises(ValueError, match="missing.duckdb"):
        read_side(con, "new", new, database=str(missing))
