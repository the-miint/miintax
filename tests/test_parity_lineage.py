"""Component parity for lineage parsing, formatting and polyphyly.

These tests compare miintax with pltax's intermediate tables on the full inputs
(GTDB r232, LTP 10_2024), so any difference between polars and DuckDB regex or
Unicode behaviour surfaces here rather than in end-to-end parity.
"""

import pytest
from reference import assert_same_rows, from_pltax, pltax_struct, to_pltax

from miintax.lineage import build_polyphyly, format_gg2, parse_lineages
from miintax.sql import literal

pytestmark = pytest.mark.parity


def reference_lineages(con, parity_file, component, lineage, struct, rows):
    """Load a pltax lineage component as `reference(id, lineage, lin, plin)`, with
    the parquet row number as id: lin is pltax's struct as a lineage struct, and plin
    pltax's struct itself, to compare with to_pltax."""
    path = parity_file(f"components/{component}.parquet")
    con.execute(
        f"""CREATE TABLE reference AS
            SELECT file_row_number AS id, {lineage} AS lineage, {from_pltax(struct)} AS lin,
                   {pltax_struct(struct)} AS plin
            FROM read_parquet({literal(path)}, file_row_number = true)"""
    )
    assert con.execute("SELECT count(*) FROM reference").fetchone()[0] == rows


def test_gtdb_lineages_parse_as_pltax_parsed_them(con, parity_file):
    """Every GTDB r232 lineage string (bac120, ar53, qc_failed) gives the struct pltax
    built from it."""
    reference_lineages(
        con,
        parity_file,
        "gtdb_lineage",
        "lineage_gtdb",
        "lineage_gtdb_struct",
        1_052_365,
    )
    parse_lineages(con, "reference", "id", "lineage", "ours")
    assert_same_rows(
        con, f"SELECT id, {to_pltax('lin')} FROM ours", "SELECT id, plin FROM reference"
    )


def test_ltp_lineages_parse_as_pltax_parsed_them(con, parity_file):
    """Every LTP 10_2024 lineage string, after pltax's corrections and with the species
    appended, gives the struct pltax built from it. This includes the rows with
    non-breaking spaces."""
    reference_lineages(
        con, parity_file, "ltp_lineage", "lineage_ltp", "lineage_ltp_struct", 20_286
    )
    parse_lineages(con, "reference", "id", "lineage", "ours")
    assert_same_rows(
        con, f"SELECT id, {to_pltax('lin')} FROM ours", "SELECT id, plin FROM reference"
    )


def test_polyphyly_matches_pltax(con, parity_file):
    """Built from pltax's own GTDB structs, so this checks build_polyphyly alone."""
    reference_lineages(
        con,
        parity_file,
        "gtdb_lineage",
        "lineage_gtdb",
        "lineage_gtdb_struct",
        1_052_365,
    )
    build_polyphyly(con, "reference", "ours")
    theirs = parity_file("components/polyphyly.parquet")
    assert_same_rows(
        con,
        "SELECT rank, taxon, is_poly FROM ours",
        f"SELECT rank, taxon, is_poly FROM read_parquet({literal(theirs)})",
    )


def test_format_reproduces_pltax_primary_output(con, parity_file):
    """Formatting pltax's own final structs (GTDB lineages and the LTP lineages after
    both passes) gives, line for line, the primary file that same pltax run wrote."""
    gtdb = parity_file("components/gtdb_lineage.parquet")
    ltp = parity_file("components/ltp_after_polyphyletic.parquet")
    primary = parity_file("components/ref3.primary.tsv")
    con.execute(
        f"""CREATE TABLE written AS SELECT * FROM read_csv({literal(primary)},
            delim = '\t', header = false, quote = '',
            columns = {{'id': 'VARCHAR', 'lineage': 'VARCHAR'}})"""
    )
    assert con.execute("SELECT count(*) FROM written").fetchone()[0] == 29_625
    structs = f"""
        SELECT accession_greengenes2 AS id, {from_pltax("lineage_gtdb_struct")} AS lin
        FROM read_parquet({literal(gtdb)})
        UNION ALL
        SELECT accession_ltp, {from_pltax("lineage_greengenes2_struct")}
        FROM read_parquet({literal(ltp)})"""
    ours = f"""
        SELECT s.id, {format_gg2("s.lin")} AS lineage
        FROM ({structs}) s SEMI JOIN written w ON w.id = s.id"""
    assert_same_rows(con, ours, "SELECT id, lineage FROM written")
