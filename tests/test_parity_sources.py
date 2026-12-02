"""Component parity for the sources: miintax's GTDB and LTP tables equal pltax's on the
reference inputs, and the reference tree and taxdump load."""

import pytest
from reference import assert_same_rows, left_out, pltax_struct, to_pltax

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
        f"SELECT id, lineage, {to_pltax('lin')} FROM gtdb_lineage",
        f"""SELECT accession_greengenes2, lineage_gtdb,
                   {pltax_struct("lineage_gtdb_struct")}
            FROM read_parquet({literal(theirs)})
            WHERE accession_greengenes2 NOT IN
                  (SELECT id FROM left_out WHERE id IS NOT NULL)""",
    )


# The LTP 10_2024 records whose parsed lineage load_ltp changes from pltax's on
# purpose: AJ288899 and HQ223108, whose lineage fixes pltax made in its code and
# miintax makes as corrections, after load_ltp; KF303137, whose species pltax's
# replacement deleted; and OP696622 and LC314802, whose species a mis-decoded
# non-breaking space nulled.
CHANGED = ("AJ288899", "HQ223108", "KF303137", "LC314802", "OP696622")
_CHANGED = "(" + ", ".join(literal(id) for id in CHANGED) + ")"

# pltax's lineage string with LTP's whitespace normalized: each non-breaking space, or
# 'Â' and one, a space, and each rank trimmed.
_NORMALIZED = (
    "array_to_string(list_transform(string_split(regexp_replace(lineage, "
    r"'\x{C2}\x{A0}|\x{A0}', ' ', 'g'), ';'), lambda part: trim(part)), ';')"
)


@pytest.mark.parametrize("name", ["ltp_csv", "ltp_parquet"])
def test_ltp_lineage_matches_pltax(con, parity_input, parity_file, name):
    """Every LTP 10_2024 record, read from LTP's csv or from pltax's parquet cache of
    it, gets pltax's lineage struct, except the 5 changed on purpose. Its lineage
    string is pltax's with the whitespace normalized: 66 differ from pltax's in
    whitespace alone."""
    load_ltp(con, str(parity_input(name)))
    theirs = parity_file("components/ltp_lineage.parquet")
    assert con.execute("SELECT count(*) FROM ltp_lineage").fetchone()[0] == 20_286
    con.execute(
        f"""CREATE TABLE theirs AS
        SELECT accession_greengenes2 AS id, lineage_ltp AS lineage,
               {pltax_struct("lineage_ltp_struct")} AS lin
        FROM read_parquet({literal(theirs)})"""
    )
    kept = f"WHERE id NOT IN {_CHANGED}"
    assert_same_rows(
        con,
        f"SELECT id, lineage, {to_pltax('lin')} FROM ltp_lineage {kept}",
        f"SELECT id, {_NORMALIZED}, lin FROM theirs {kept}",
    )
    differ = con.execute(
        f"""SELECT count(*) FROM ltp_lineage o JOIN theirs t USING (id)
        WHERE o.id NOT IN {_CHANGED} AND o.lineage IS DISTINCT FROM t.lineage"""
    ).fetchone()[0]
    assert differ == 66
    changed = con.execute(
        f"""SELECT list(o.id ORDER BY o.id) FROM ltp_lineage o JOIN theirs t USING (id)
        WHERE {to_pltax("o.lin")} IS DISTINCT FROM t.lin"""
    ).fetchone()[0]
    assert tuple(changed) == CHANGED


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
