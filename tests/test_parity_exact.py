"""Component parity for the exact pass, run on pltax's own GTDB and LTP structs and the
reference taxdump, so that differences in reading the sources can't show up here.

pltax chose arbitrarily wherever a record had several candidate lineages, and its
runs differ on 228 such records. miintax flags these with n_alternatives > 1. Every
other record must get pltax's lineage, rank and method.
"""

import pytest
from reference import assert_same_rows, from_pltax

from miintax.db import connect
from miintax.exact import exact_pass
from miintax.sources import load_ncbi
from miintax.sql import literal

pytestmark = [pytest.mark.parity, pytest.mark.miint]

# The records miintax found more than one candidate lineage for.
AMBIGUOUS = "SELECT id FROM exact_assignment WHERE n_alternatives > 1"


@pytest.fixture
def exact(miint_extension, parity_file, parity_input):
    """A connection after the exact pass on pltax's GTDB and LTP structs (r232 and
    10_2024) and the reference taxdump."""
    with connect(extension=miint_extension) as con:
        for table, struct in (
            ("gtdb_lineage", "lineage_gtdb_struct"),
            ("ltp_lineage", "lineage_ltp_struct"),
        ):
            path = parity_file(f"components/{table}.parquet")
            con.execute(
                f"""CREATE TABLE {table} AS
                    SELECT accession_greengenes2 AS id, {from_pltax(struct)} AS lin
                    FROM read_parquet({literal(path)})"""
            )
        load_ncbi(con, str(parity_input("ncbi_taxdump")))
        exact_pass(con)
        yield con


def pltax_exact(path):
    """pltax's state after its exact pass as (id, lin, rank, method).

    An unmatched record has an all-NULL struct, here NULL. The last processing message
    of a matched record is 'Exact <rank> match to GTDB', followed by 'using the same
    NCBI tax ID' for a synonym match; a message from loading LTP may come before it."""
    message = r"Exact (\w+) match"
    return f"""
        SELECT id,
               CASE WHEN s['domain'] IS NOT NULL THEN {from_pltax("s")} END AS lin,
               nullif(regexp_extract(msg, {literal(message)}, 1), '') AS rank,
               CASE WHEN rank IS NULL THEN NULL
                    WHEN ends_with(msg, 'using the same NCBI tax ID')
                    THEN 'ncbi_synonym' ELSE 'exact' END AS method
        FROM (SELECT accession_ltp AS id, lineage_greengenes2_struct AS s,
                     processing_messages[-1] AS msg
              FROM read_parquet({literal(path)}))"""


def test_the_exact_pass_matches_pltax_outside_the_ambiguous_records(exact, parity_file):
    """Every LTP record with at most one candidate lineage gets the lineage, rank and
    method pltax gave it, or stays unassigned as in pltax."""
    theirs = pltax_exact(parity_file("components/ltp_after_exact.parquet"))
    ours = """
        SELECT l.id, a.lin, a.rank, a.method
        FROM ltp_lineage l LEFT JOIN exact_assignment a USING (id)"""
    outside = f"WHERE id NOT IN ({AMBIGUOUS})"
    compared = f"SELECT count(*) FROM ({ours}) {outside}"
    assert exact.execute(compared).fetchone()[0] == 20_286 - 315
    assert_same_rows(
        exact,
        f"SELECT * FROM ({ours}) {outside}",
        f"SELECT * FROM ({theirs}) {outside}",
    )


def test_the_ambiguous_records_include_every_unstable_one(exact, parity_file):
    """The 228 records whose primary lineage differs between pltax runs are all
    flagged as ambiguous. The counts pin how many records each method assigns, and
    where the ambiguity is: almost all of it is in genus-level synonyms."""
    by_method = exact.execute(
        "SELECT method, count(*) FROM exact_assignment GROUP BY ALL"
    ).fetchall()
    assert dict(by_method) == {"exact": 18_928, "ncbi_synonym": 1_354}
    unassigned = exact.execute(
        "SELECT count(*) FROM ltp_lineage "
        "WHERE id NOT IN (SELECT id FROM exact_assignment)"
    ).fetchone()[0]
    assert unassigned == 4
    ambiguous = exact.execute(
        "SELECT rank, method, count(*) FROM exact_assignment "
        "WHERE n_alternatives > 1 GROUP BY ALL"
    ).fetchall()
    assert {(rank, method): n for rank, method, n in ambiguous} == {
        ("genus", "ncbi_synonym"): 311,
        ("genus", "exact"): 2,
        ("species", "exact"): 1,
        ("species", "ncbi_synonym"): 1,
    }

    unstable = parity_file("unstable.primary.ids")
    exact.execute(
        f"""CREATE TABLE unstable AS SELECT id FROM read_csv({literal(unstable)},
            header = false, columns = {{'id': 'VARCHAR'}})"""
    )
    assert exact.execute("SELECT count(*) FROM unstable").fetchone()[0] == 228
    missed = exact.execute(
        f"SELECT id FROM unstable WHERE id NOT IN ({AMBIGUOUS}) ORDER BY id"
    ).fetchall()
    assert missed == []
