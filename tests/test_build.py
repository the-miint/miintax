"""build(): every stage, from the input files to the taxonomy tables, on one
connection. The tiny build's inputs (input_files.py) are GTDB metadata files, an LTP
csv, a taxdump and a tree, as the reference build reads them.
"""

import importlib.metadata

import pytest
from input_files import BUILD_PRIMARY, BUILD_SECONDARY, write_build_inputs

import miintax.pipeline
from miintax.output import write_outputs
from miintax.pipeline import build
from miintax.sources import load_gtdb, load_ltp

STAGES = {
    "gtdb_raw",
    "gtdb_lineage",
    "ltp_raw",
    "ltp_lineage",
    "ncbi_names",
    "ltp_corrections",
    "build_info",
    "tree",
    "polyphyly",
    "exact_assignment",
    "nearest_genome",
    "phylo_assignment",
    "name_assignment",
    "type_strain_genomes",
    "type_strain_assignment",
    "ltp_assignment",
    "taxonomy_primary",
    "taxonomy_secondary",
    "provenance",
}


def tables_of(con):
    rows = con.execute("SELECT table_name FROM duckdb_tables()").fetchall()
    return {row[0] for row in rows}


def test_build_runs_every_stage_from_the_input_files(con, tmp_path):
    """build() reads GTDB's files, LTP's csv, a taxdump and the tree, runs both
    passes and creates the outputs, keeping every stage's table for inspection."""
    build(con, **write_build_inputs(tmp_path))
    assert STAGES <= tables_of(con)
    write_outputs(con, str(tmp_path / "out"))
    assert (tmp_path / "out.primary.tsv").read_bytes() == BUILD_PRIMARY.encode()
    assert (tmp_path / "out.secondary.tsv").read_bytes() == BUILD_SECONDARY.encode()


def test_every_lineage_of_a_build_is_miints_shared_schema(con, tmp_path):
    """Every stage's lin has the type miint's parse_lineage returns, so lineages pass
    between miintax and miint, and on to tax2tree, unchanged."""
    build(con, **write_build_inputs(tmp_path))
    shared = con.execute("SELECT typeof(parse_lineage('d__A'))").fetchone()[0]
    types = dict(
        con.execute(
            "SELECT table_name, data_type FROM duckdb_columns() "
            "WHERE column_name = 'lin'"
        ).fetchall()
    )
    assert {"gtdb_lineage", "ltp_lineage", "ltp_assignment"} <= set(types)
    assert {table: t for table, t in types.items() if t != shared} == {}


def test_a_build_records_the_versions_it_ran_with(con, tmp_path):
    """build_info names the miintax, DuckDB and miint a build ran with, so an output
    can be traced to them: a miint with other label rules could give other
    lineages."""
    build(con, **write_build_inputs(tmp_path))
    duckdb_version, miint = con.execute(
        "SELECT library_version, extension_version "
        "FROM pragma_version(), duckdb_extensions() WHERE extension_name = 'miint'"
    ).fetchone()
    assert dict(con.execute("SELECT item, version FROM build_info").fetchall()) == {
        "miintax": importlib.metadata.version("miintax"),
        "duckdb": duckdb_version,
        "miint": miint,
    }


def test_build_checks_miintax_corrections_by_default(con, tmp_path):
    """Without a corrections file, build() checks miintax's own against LTP. None of
    their records is in the tiny build's LTP, so none applies."""
    build(con, **write_build_inputs(tmp_path))
    got = con.execute(
        "SELECT outcome, count(*) FROM ltp_corrections GROUP BY outcome"
    ).fetchall()
    assert got == [("not in input", 28)]


def test_build_applies_a_given_corrections_file(con, tmp_path):
    """A corrections file given to build() is applied in place of miintax's own. Here
    AB000002, Bacillus novus, is corrected to Bacillus subtilis, which GTDB confirms, so
    it matches the genome's species and needs no secondary line."""
    path = tmp_path / "corrections.ndjson"
    path.write_text(
        '{"accession": "AB000002", "kind": "spelling", "original": "Bacillus novus", '
        '"corrected": "Bacillus subtilis", "ncbi_taxid": 1423, "evidence": "a test"}\n'
    )
    build(con, **write_build_inputs(tmp_path), ltp_corrections=str(path))
    assert con.execute("SELECT count(*) FROM ltp_corrections").fetchone()[0] == 1
    write_outputs(con, str(tmp_path / "out"))
    primary = (tmp_path / "out.primary.tsv").read_text()
    assert (
        "AB000002\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
        "f__Bacillaceae; g__Bacillus; s__Bacillus subtilis\n"
    ) in primary
    assert (tmp_path / "out.secondary.tsv").read_text() == ""


def test_a_genome_with_only_a_domain_is_neither_written_nor_searched(con, tmp_path):
    """The tiny build's G000000004 has only a domain: it would tell tax2tree nothing,
    and it has no label for an LTP record's name to agree with. So it gets no primary
    line, and though it is AB000002's sister in the tree, AB000002's nearest genome is
    G000000003, in the next clade out."""
    build(con, **write_build_inputs(tmp_path))
    ids = {row[0] for row in con.execute("SELECT id FROM taxonomy_primary").fetchall()}
    assert ids == {"AB000001", "AB000002", "G000000001", "G000000003"}
    nearest = con.execute(
        "SELECT gtdb_id FROM nearest_genome WHERE id = 'AB000002'"
    ).fetchone()[0]
    assert nearest == "G000000003"


def test_build_reads_releases_through_the_shortcuts(con, tmp_path, monkeypatch):
    """A GTDB or LTP release goes to its release shortcut, with the cache directory."""
    inputs = write_build_inputs(tmp_path)
    calls = []

    def gtdb_release(con, release, cache_dir=None):
        calls.append(("gtdb", release, cache_dir))
        load_gtdb(con, inputs["gtdb_metadata"])

    def ltp_release(con, release, cache_dir=None):
        calls.append(("ltp", release, cache_dir))
        load_ltp(con, inputs["ltp"])

    monkeypatch.setattr(miintax.pipeline, "load_gtdb_release", gtdb_release)
    monkeypatch.setattr(miintax.pipeline, "load_ltp_release", ltp_release)
    cache = str(tmp_path / "cache")
    build(
        con,
        tree=inputs["tree"],
        gtdb_release="232",
        ltp_release="LTP_10_2024",
        taxdump=inputs["taxdump"],
        cache_dir=cache,
    )
    assert calls == [("gtdb", "232", cache), ("ltp", "LTP_10_2024", cache)]
    assert STAGES <= tables_of(con)


@pytest.mark.parametrize(
    "change, message",
    [
        ({"gtdb_metadata": ()}, "exactly one of gtdb_metadata and gtdb_release"),
        ({"gtdb_release": "232"}, "exactly one of gtdb_metadata and gtdb_release"),
        ({"ltp": None}, "exactly one of ltp and ltp_release"),
        ({"ltp_release": "LTP_10_2024"}, "exactly one of ltp and ltp_release"),
    ],
)
def test_build_needs_one_source_of_each(con, tmp_path, change, message):
    """GTDB comes from files or a release, and LTP from a file or a release: exactly
    one of each. Anything else raises before any input is read."""
    inputs = write_build_inputs(tmp_path) | change
    with pytest.raises(ValueError, match=message):
        build(con, **inputs)
    assert "gtdb_raw" not in tables_of(con)
