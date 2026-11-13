"""End-to-end parity: a build from the raw reference inputs (GTDB r232's files, LTP
10_2024's csv, the taxdump and the tree) against pltax's output, ref1.

Four sets of ids are left out of the comparison:
- U, pltax's unstable ids: their lines differ between pltax's two runs;
- A, the ids miintax flags as ambiguous, with n_alternatives > 1 in the exact pass or
  in the name-and-tree assignment: pltax chose among their candidates arbitrarily;
- P, the LTP ids outside A whose name-and-tree lineage, rank or method differs from
  pltax's final state: the polyphyletic pass differs from pltax by decision, and each
  difference is explained in test_parity_phylo;
- T, the LTP ids whose type strain changes their lineage: GTDB's lineage for a
  record's type-strain genome comes before its names and the tree, by decision.
Every other line must be byte-identical to ref1's, in both files, and every unstable id
must be one miintax flags as ambiguous: otherwise the source of pltax's instability
hasn't been found.
"""

import pytest
from reference import pltax_final

from miintax.output import write_outputs
from miintax.pipeline import build
from miintax.sql import literal

pytestmark = pytest.mark.parity

AMBIGUOUS = """
    SELECT id FROM exact_assignment WHERE n_alternatives > 1
    UNION SELECT id FROM name_assignment WHERE n_alternatives > 1"""

# The records whose type strain changes their lineage.
BY_TYPE_STRAIN = """
    SELECT a.id FROM ltp_assignment a JOIN name_assignment n USING (id)
    WHERE a.lin IS DISTINCT FROM n.lin"""


@pytest.fixture
def built(con, tmp_path, parity_directory, parity_input):
    """A connection after a build from the raw reference inputs, and the prefix its
    two files were written to. The build violates I1, since the secondary fill puts
    some LTP labels under parents GTDB doesn't give them, so its files are written with
    allow_violations."""
    gtdb = str(parity_directory("../gtdb-r232"))
    build(
        con,
        tree=str(parity_input("tree")),
        gtdb_metadata=[gtdb],
        gtdb_qc_failed=gtdb,
        ltp=str(parity_input("ltp_csv")),
        taxdump=str(parity_input("ncbi_taxdump")),
    )
    prefix = tmp_path / "miintax"
    write_outputs(con, str(prefix), allow_violations=True)
    return con, prefix


def _lines(path):
    """The lines of the file at path, each with its id, without the final newline."""
    return f"""
        SELECT line, split_part(line, chr(9), 1) AS id
        FROM (SELECT unnest(string_split(content, chr(10))) AS line
              FROM read_text({literal(path)}))
        WHERE line <> ''"""


def _compare(con, ours, theirs, unstable):
    """For our file and ref1's: (our lines, ref1's lines, our excluded ids, ref1's
    excluded ids, our kept lines, kept lines only we have, kept lines only ref1 has,
    unstable ids not flagged ambiguous, whether our file is well formed)."""
    return con.execute(
        f"""WITH
        unstable AS (
            SELECT id FROM read_csv({literal(unstable)}, header = false,
                                    columns = {{'id': 'VARCHAR'}})
        ),
        excluded AS (
            SELECT id FROM unstable UNION SELECT id FROM ambiguous
            UNION SELECT id FROM by_decision
        ),
        ours AS ({_lines(ours)}),
        theirs AS ({_lines(theirs)}),
        ours_kept AS (SELECT line FROM ours WHERE id NOT IN (SELECT id FROM excluded)),
        theirs_kept AS (
            SELECT line FROM theirs WHERE id NOT IN (SELECT id FROM excluded)
        )
        SELECT
            (SELECT count(*) FROM ours),
            (SELECT count(*) FROM theirs),
            (SELECT count(DISTINCT id) FROM ours WHERE id IN (SELECT id FROM excluded)),
            (SELECT count(DISTINCT id) FROM theirs
             WHERE id IN (SELECT id FROM excluded)),
            (SELECT count(*) FROM ours_kept),
            (SELECT count(*) FROM (FROM ours_kept EXCEPT ALL FROM theirs_kept)),
            (SELECT count(*) FROM (FROM theirs_kept EXCEPT ALL FROM ours_kept)),
            (SELECT count(*) FROM unstable WHERE id NOT IN (SELECT id FROM ambiguous)),
            (SELECT ends_with(content, chr(10))
                    AND NOT contains(content, chr(10) || chr(10))
                    AND NOT contains(content, '"')
                    AND NOT contains(content, chr(13))
             FROM read_text({literal(ours)}))"""
    ).fetchone()


def test_the_build_matches_pltax_outside_the_excluded_ids(built, parity_file):
    """Outside U, A, P and T, both files equal ref1's line for line, and every unstable
    id is flagged ambiguous. Per file: our lines, ref1's, the excluded ids in ours and
    in ref1's, the kept lines, the kept lines only one side has (none), the unstable
    ids not flagged (none), and whether our file is well formed: every line ends in a
    newline, none is empty, and none holds a '"' or a carriage return.

    The primary files have the same 29,625 lines, one for each tree tip that is a GTDB
    genome or an LTP record. The secondary file has 2,306 lines fewer than ref1's, all
    for excluded ids: a record whose type strain gives it a species is complete in the
    primary file, and needs no secondary line."""
    con, prefix = built
    theirs = pltax_final(parity_file("components/ltp_after_polyphyletic.parquet"))
    con.execute(f"CREATE TABLE ambiguous AS {AMBIGUOUS}")
    con.execute(
        f"""CREATE TABLE polyphyletic AS
        SELECT o.id
        FROM name_assignment o JOIN ({theirs}) t ON t.id = o.id
        WHERE o.id NOT IN (SELECT id FROM ambiguous)
          AND NOT (o.lin IS NOT DISTINCT FROM t.lin
                   AND o.rank IS NOT DISTINCT FROM t.rank
                   AND o.method IS NOT DISTINCT FROM t.method)"""
    )
    con.execute(f"CREATE TABLE type_strains AS {BY_TYPE_STRAIN}")
    con.execute(
        "CREATE TABLE by_decision AS "
        "SELECT id FROM polyphyletic UNION SELECT id FROM type_strains"
    )
    sizes = con.execute(
        "SELECT (SELECT count(*) FROM ambiguous), (SELECT count(*) FROM polyphyletic), "
        "(SELECT count(*) FROM type_strains)"
    ).fetchone()
    assert sizes == (351, 569, 2_908)

    results = {
        name: _compare(
            con,
            f"{prefix}.{name}.tsv",
            parity_file(f"ref1.{name}.tsv"),
            parity_file(f"unstable.{name}.ids"),
        )
        for name in ("primary", "secondary")
    }
    assert results == {
        "primary": (29_625, 29_625, 2_791, 2_791, 26_834, 0, 0, 0, True),
        "secondary": (2_591, 4_897, 322, 2_628, 2_269, 0, 0, 0, True),
    }


def test_provenance_covers_the_primary_file(built):
    """Provenance has one row per primary line: 12,002 GTDB genomes and 17,623 LTP
    records, every LTP record in the tree."""
    con, _ = built
    rows = con.execute(
        "SELECT source, count(*), count(DISTINCT id) FROM provenance GROUP BY source"
    ).fetchall()
    assert sorted(rows) == [("gtdb", 12_002, 12_002), ("ltp", 17_623, 17_623)]
    lines = con.execute("SELECT count(*) FROM taxonomy_primary").fetchone()[0]
    assert lines == 29_625


def test_type_strains_decide_most_records(built):
    """Of the 17,097 LTP records with a type-strain genome in GTDB, 16,962 take its
    lineage. 120 keep their name-and-tree lineage, which agrees with their type genomes
    and goes deeper; 15 keep it because their name and the tree agree against their
    type genome at phylum, class or order. Every record has one final row. The tree is
    otherwise a check: its conflicts are recorded, at species mostly, where 16S resolves
    least."""
    con, _ = built
    outcomes = con.execute(
        "SELECT outcome, count(*) FROM type_strain_assignment GROUP BY ALL"
    ).fetchall()
    assert dict(outcomes) == {"used": 16_962, "name_deeper": 120, "contradicted": 15}
    by_method = con.execute(
        "SELECT method, count(*) FROM ltp_assignment GROUP BY ALL"
    ).fetchall()
    assert dict(by_method) == {
        "type_strain": 16_962,
        "exact": 2_552,
        "ncbi_synonym": 133,
        "phylogenetic": 635,
        None: 4,
    }
    conflicts = con.execute(
        "SELECT tree_conflict, count(*) FROM type_strain_assignment "
        "WHERE tree_conflict IS NOT NULL GROUP BY ALL"
    ).fetchall()
    assert dict(conflicts) == {
        "phylum": 12,
        "class": 5,
        "order": 29,
        "family": 64,
        "genus": 1_329,
        "species": 8_216,
    }
