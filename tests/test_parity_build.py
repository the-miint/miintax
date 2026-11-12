"""End-to-end parity: a build from the raw reference inputs (GTDB r232's files, LTP
10_2024's csv, the taxdump and the tree) against pltax's output, ref1.

Three sets of ids are left out of the comparison:
- U, pltax's unstable ids: their lines differ between pltax's two runs;
- A, the ids miintax flags as ambiguous, with n_alternatives > 1 in the exact pass or
  in the final assignment: pltax chose among their candidates arbitrarily;
- P, the LTP ids outside A whose final lineage, rank or method differs from pltax's:
  the polyphyletic pass differs from pltax by decision, and each difference is
  explained in test_parity_phylo.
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
    UNION SELECT id FROM ltp_assignment WHERE n_alternatives > 1"""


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
    """Outside U, A and P, both files equal ref1's line for line, and every unstable
    id is flagged ambiguous. Per file: our lines, ref1's, the excluded ids in ours and
    in ref1's, the kept lines, the kept lines only one side has (none), the unstable
    ids not flagged (none), and whether our file is well formed: every line ends in a
    newline, none is empty, and none holds a '"' or a carriage return.

    The primary files have the same 29,625 lines, one for each tree tip that is a GTDB
    genome or an LTP record. The secondary file has 47 lines more than ref1's, all for
    ids in P: where the tree conflicts with a record's name, miintax cuts its lineage
    above genus, and the secondary file completes it from LTP."""
    con, prefix = built
    theirs = pltax_final(parity_file("components/ltp_after_polyphyletic.parquet"))
    con.execute(f"CREATE TABLE ambiguous AS {AMBIGUOUS}")
    con.execute(
        f"""CREATE TABLE by_decision AS
        SELECT o.id
        FROM ltp_assignment o JOIN ({theirs}) t ON t.id = o.id
        WHERE o.id NOT IN (SELECT id FROM ambiguous)
          AND NOT (o.lin IS NOT DISTINCT FROM t.lin
                   AND o.rank IS NOT DISTINCT FROM t.rank
                   AND o.method IS NOT DISTINCT FROM t.method)"""
    )
    sizes = con.execute(
        "SELECT (SELECT count(*) FROM ambiguous), (SELECT count(*) FROM by_decision)"
    ).fetchone()
    assert sizes == (351, 569)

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
        "primary": (29_625, 29_625, 836, 836, 28_789, 0, 0, 0, True),
        "secondary": (4_944, 4_897, 821, 774, 4_123, 0, 0, 0, True),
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
