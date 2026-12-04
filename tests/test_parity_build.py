"""End-to-end parity: a build from the raw reference inputs (GTDB r232's files, LTP
10_2024's csv, the taxdump and the tree) against pltax's output, ref1.

Eight sets of ids are left out of the comparison:
- U, pltax's unstable ids: their lines differ between pltax's two runs;
- A, the ids miintax flags as ambiguous, with n_alternatives > 1 in the exact pass or
  in the name-and-tree assignment: pltax chose among their candidates arbitrarily;
- P, the LTP ids outside A whose name-and-tree lineage, rank or method differs from
  pltax's final state: the polyphyletic pass, with its placements and the consensus
  parent, differs from pltax by decision, and each difference is explained in
  test_parity_phylo;
- T, the LTP ids whose type strain changes their lineage: GTDB's lineage for a
  record's type-strain genome comes before its names and the tree, by decision;
- Q, the GTDB ids miintax leaves out by decision: qc_failed's genomes, which GTDB
  failed and no longer classifies, and records with only a domain;
- S, the LTP ids whose secondary line takes the one piece of a split genus that their
  lineage allows, where GTDB doesn't use LTP's genus as written: pltax wrote LTP's
  genus, and miintax writes GTDB's piece, by decision. Only their secondary lines
  change, so S is left out of the secondary file's comparison alone;
- N, the LTP ids whose secondary species isn't LTP's binomial in the line's genus:
  pltax wrote LTP's epithet under the line's genus, a binomial nobody may have
  published, and miintax writes a published name in that genus, or leaves the line
  out, by decision. N, too, is left out of the secondary file's comparison alone;
- C, the LTP ids whose parsed lineage differs from pltax's: the records the
  corrections and the whitespace normalization change, by decision. P and T are taken
  outside C, so they stay the polyphyletic pass's and the type strain's differences.
Every other line must be byte-identical to ref1's, in both files, and every unstable id
must be one miintax flags as ambiguous: otherwise the source of pltax's instability
hasn't been found.
"""

import pytest
from reference import left_out, pltax_final, pltax_struct, to_pltax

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

# The records whose secondary line takes a piece of their split genus, or whose
# secondary species is renamed or left out.
BY_PIECE = "SELECT id FROM secondary_fill WHERE piece"
BY_NAME = "SELECT id FROM secondary_names WHERE source <> 'LTP'"


def by_correction(theirs):
    """SQL for the LTP ids whose parsed lineage differs from pltax's, in the
    ltp_lineage component at path theirs."""
    return f"""
        SELECT o.id FROM ltp_lineage o
        JOIN (SELECT accession_greengenes2 AS id,
                     {pltax_struct("lineage_ltp_struct")} AS lin
              FROM read_parquet({literal(theirs)})) t USING (id)
        WHERE {to_pltax("o.lin")} IS DISTINCT FROM t.lin"""


@pytest.fixture
def built(con, tmp_path, parity_directory, parity_input):
    """A connection after a build from the raw reference inputs, and the prefix its
    two files were written to. The build holds every invariant, so its files are
    written as a release's would be. The connection also holds left_out, the set
    Q."""
    gtdb = str(parity_directory("../gtdb-r232"))
    build(
        con,
        tree=str(parity_input("tree")),
        gtdb_metadata=[gtdb],
        ltp=str(parity_input("ltp_csv")),
        taxdump=str(parity_input("ncbi_taxdump")),
    )
    con.execute(f"CREATE TABLE left_out AS {left_out(gtdb)}")
    prefix = tmp_path / "miintax"
    write_outputs(con, str(prefix))
    return con, prefix


def _lines(path):
    """The lines of the file at path, each with its id, without the final newline."""
    return f"""
        SELECT line, split_part(line, chr(9), 1) AS id
        FROM (SELECT unnest(string_split(content, chr(10))) AS line
              FROM read_text({literal(path)}))
        WHERE line <> ''"""


def _compare(con, ours, theirs, unstable, here=None):
    """For our file and ref1's: (our lines, ref1's lines, our excluded ids, ref1's
    excluded ids, our kept lines, kept lines only we have, kept lines only ref1 has,
    unstable ids not flagged ambiguous, whether our file is well formed). The ids in
    the table here, if any, are left out of this file's comparison too."""
    here = f"UNION SELECT id FROM {here}" if here else ""
    return con.execute(
        f"""WITH
        unstable AS (
            SELECT id FROM read_csv({literal(unstable)}, header = false,
                                    columns = {{'id': 'VARCHAR'}})
        ),
        excluded AS (
            SELECT id FROM unstable UNION SELECT id FROM ambiguous
            UNION SELECT id FROM by_decision {here}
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
    """Outside U, A, P, T, Q and C, and in the secondary file S and N, both files equal
    ref1's line for line, and every unstable id is flagged ambiguous. Per file: our
    lines, ref1's, the excluded ids in ours and in ref1's, the kept lines, the kept
    lines only one side has (none), the unstable ids not flagged (none), and whether
    our file is well formed: every line ends in a newline, none is empty, and none
    holds a '"' or a carriage return.

    Our primary file has 825 lines fewer than ref1's: the qc_failed genomes that are
    tree tips, in Q. The secondary file has 2,344 lines fewer than ref1's, all for
    excluded ids: a record whose type strain gives it a species is complete in the
    primary file, and needs no secondary line."""
    con, prefix = built
    theirs = pltax_final(parity_file("components/ltp_after_polyphyletic.parquet"))
    con.execute(f"CREATE TABLE ambiguous AS {AMBIGUOUS}")
    con.execute(
        "CREATE TABLE corrected AS "
        + by_correction(parity_file("components/ltp_lineage.parquet"))
    )
    con.execute(
        f"""CREATE TABLE polyphyletic AS
        SELECT o.id
        FROM name_assignment o JOIN ({theirs}) t ON t.id = o.id
        WHERE o.id NOT IN (SELECT id FROM ambiguous)
          AND o.id NOT IN (SELECT id FROM corrected)
          AND NOT (o.lin IS NOT DISTINCT FROM t.lin
                   AND o.rank IS NOT DISTINCT FROM t.rank
                   AND o.method IS NOT DISTINCT FROM t.method)"""
    )
    con.execute(
        f"CREATE TABLE type_strains AS SELECT id FROM ({BY_TYPE_STRAIN}) "
        "WHERE id NOT IN (SELECT id FROM corrected)"
    )
    con.execute(f"CREATE TABLE pieces AS {BY_PIECE}")
    con.execute(f"CREATE TABLE renamed AS {BY_NAME}")
    con.execute("CREATE TABLE secondary_only AS FROM pieces UNION FROM renamed")
    con.execute(
        "CREATE TABLE by_decision AS SELECT id FROM polyphyletic "
        "UNION SELECT id FROM type_strains UNION SELECT id FROM left_out "
        "UNION SELECT id FROM corrected"
    )
    sizes = con.execute(
        "SELECT (SELECT count(*) FROM ambiguous), (SELECT count(*) FROM polyphyletic), "
        "(SELECT count(*) FROM type_strains), (SELECT count(*) FROM left_out), "
        "(SELECT count(*) FROM pieces), (SELECT count(*) FROM renamed), "
        "(SELECT count(*) FROM corrected)"
    ).fetchone()
    assert sizes == (355, 1_149, 2_906, 151_024, 1, 34, 78)

    results = {
        name: _compare(
            con,
            f"{prefix}.{name}.tsv",
            parity_file(f"ref1.{name}.tsv"),
            parity_file(f"unstable.{name}.ids"),
            here,
        )
        for name, here in (("primary", None), ("secondary", "secondary_only"))
    }
    assert results == {
        "primary": (28_800, 29_625, 3_089, 3_914, 25_711, 0, 0, 0, True),
        "secondary": (2_553, 4_897, 581, 2_925, 1_972, 0, 0, 0, True),
    }


def test_provenance_covers_the_primary_file(built):
    """Provenance has one row per primary line: 11,177 GTDB genomes and 17,623 LTP
    records, every LTP record in the tree."""
    con, _ = built
    rows = con.execute(
        "SELECT source, count(*), count(DISTINCT id) FROM provenance GROUP BY source"
    ).fetchall()
    assert sorted(rows) == [("gtdb", 11_177, 11_177), ("ltp", 17_623, 17_623)]
    lines = con.execute("SELECT count(*) FROM taxonomy_primary").fetchone()[0]
    assert lines == 28_800


def test_type_strains_decide_most_records(built):
    """Of the 17,159 LTP records with a type-strain genome in GTDB, 17,025 take its
    lineage. 119 keep their name-and-tree lineage, which agrees with their type genomes
    and goes deeper; 15 keep it because their name and the tree agree against their
    type genome at phylum, class or order. Every record has one final row, and 66 end
    with their genus's consensus parent. The tree is otherwise a check: its conflicts
    are recorded, at species mostly, where 16S resolves least."""
    con, _ = built
    outcomes = con.execute(
        "SELECT outcome, count(*) FROM type_strain_assignment GROUP BY ALL"
    ).fetchall()
    assert dict(outcomes) == {"used": 17_025, "name_deeper": 119, "contradicted": 15}
    by_method = con.execute(
        "SELECT method, count(*) FROM ltp_assignment GROUP BY ALL"
    ).fetchall()
    assert dict(by_method) == {
        "type_strain": 17_025,
        "exact": 2_435,
        "ncbi_synonym": 122,
        "phylogenetic": 634,
        "consensus": 66,
        None: 4,
    }
    conflicts = con.execute(
        "SELECT tree_conflict, count(*) FROM type_strain_assignment "
        "WHERE tree_conflict IS NOT NULL GROUP BY ALL"
    ).fetchall()
    assert dict(conflicts) == {
        "phylum": 12,
        "class": 5,
        "order": 30,
        "family": 70,
        "genus": 1_369,
        "species": 8_310,
    }


def test_every_packaged_correction_applies_to_the_reference_inputs(built):
    """miintax's own corrections were checked against LTP 10_2024, the reference
    taxdump and GTDB r232: each of the 28 finds the value it expects, and its
    evidence."""
    con, _ = built
    outcomes = con.execute(
        "SELECT outcome, count(*) FROM ltp_corrections GROUP BY outcome"
    ).fetchall()
    assert outcomes == [("applied", 28)]
