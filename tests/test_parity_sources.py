"""Component parity for the sources: miintax's GTDB and LTP tables equal pltax's on the
reference inputs, and the reference tree and taxdump load."""

import pytest
from reference import assert_same_rows, from_pltax, left_out

from miintax.sources import load_gtdb, load_ltp, load_ncbi
from miintax.sql import literal
from miintax.tree import load_tree

pytestmark = pytest.mark.parity


def test_gtdb_lineage_matches_pltax(con, parity_directory, parity_file):
    """Every GTDB r232 metadata record (ar53, bac120) gets pltax's G-id, lineage string
    and struct. The raw release files are read, as GTDB serves them, rather than
    pltax's parquet caches of them. pltax also kept qc_failed's 151,024 genomes, which
    miintax doesn't read; the metadata has no record with only a domain."""
    release = str(parity_directory("../gtdb-r232"))
    load_gtdb(con, [release])
    con.execute(f"CREATE TABLE left_out AS {left_out(release)}")
    theirs = parity_file("components/gtdb_lineage.parquet")
    assert con.execute("SELECT count(*) FROM gtdb_lineage").fetchone()[0] == 901_341
    assert_same_rows(
        con,
        "SELECT id, lineage, lin FROM gtdb_lineage",
        f"""SELECT accession_greengenes2, lineage_gtdb,
                   {from_pltax("lineage_gtdb_struct")}
            FROM read_parquet({literal(theirs)})
            WHERE accession_greengenes2 NOT IN
                  (SELECT id FROM left_out WHERE id IS NOT NULL)""",
    )


@pytest.mark.parametrize("name", ["ltp_csv", "ltp_parquet"])
def test_ltp_lineage_matches_pltax(con, parity_input, parity_file, name):
    """Every LTP 10_2024 record gets pltax's corrected lineage string and struct, read
    from LTP's csv or from pltax's parquet cache of it."""
    load_ltp(con, str(parity_input(name)))
    theirs = parity_file("components/ltp_lineage.parquet")
    assert con.execute("SELECT count(*) FROM ltp_lineage").fetchone()[0] == 20_286
    assert_same_rows(
        con,
        "SELECT id, lineage, lin FROM ltp_lineage",
        f"""SELECT accession_greengenes2, lineage_ltp,
                   {from_pltax("lineage_ltp_struct")}
            FROM read_parquet({literal(theirs)})""",
    )


def test_the_reference_tree_loads(con, parity_input):
    """The 2026.04.01 placement tree passes the checks the search relies on."""
    load_tree(con, str(parity_input("tree")))
    counts = con.execute("SELECT count(*), count(*) FILTER (is_tip) FROM tree")
    assert counts.fetchone() == (662_539, 331_270)


def test_the_reference_taxdump_gives_pltax_names_table(con, parity_input):
    """pltax joined every name to its node; on the reference taxdump that table had
    4,121,680 rows, and so does miintax's."""
    load_ncbi(con, str(parity_input("ncbi_taxdump")))
    assert con.execute("SELECT count(*) FROM ncbi_names").fetchone()[0] == 4_121_680
