"""build(): every stage, from the input files to the taxonomy tables, on one
connection. The tiny build's inputs (input_files.py) are GTDB metadata files, an LTP
csv, a taxdump and a tree, as the reference build reads them.
"""

import importlib.metadata
import shutil
import tarfile
from collections import Counter
from pathlib import Path

import pytest
from input_files import BUILD_PRIMARY, BUILD_SECONDARY, recorded, write_build_inputs

import miintax.corrections
import miintax.pipeline
import miintax.sources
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


# --- the inputs and the ledger ---------------------------------------------------------


def test_a_build_records_its_inputs_with_their_checksums(con, tmp_path):
    """build_inputs names each file a build read, by role, with the source it was
    given, its size and its SHA-256, so the ledger can say exactly what a build was
    made from. A taxdump directory is the two files miint reads from it; without a
    corrections file, miintax's own is an input too."""
    inputs = write_build_inputs(tmp_path)
    build(con, **inputs)
    got = con.execute(
        "SELECT role, source, release, path, bytes, sha256 FROM build_inputs"
    ).fetchall()
    taxdump = inputs["taxdump"]
    corrections = miintax.corrections.LTP_CORRECTIONS
    assert sorted(got) == sorted(
        [
            recorded(
                "GTDB metadata", inputs["gtdb_metadata"][0], inputs["gtdb_metadata"][0]
            ),
            recorded("LTP", inputs["ltp"], inputs["ltp"]),
            recorded("NCBI taxdump", taxdump, f"{taxdump}/names.dmp"),
            recorded("NCBI taxdump", taxdump, f"{taxdump}/nodes.dmp"),
            recorded("tree", inputs["tree"], inputs["tree"]),
            recorded("LTP corrections", corrections, corrections),
        ]
    )


def test_a_given_corrections_file_is_an_input(con, tmp_path):
    """A build with another corrections file than miintax's own says so: that file is
    the build's corrections input."""
    path = tmp_path / "corrections.ndjson"
    path.write_text("")
    build(con, **write_build_inputs(tmp_path), ltp_corrections=str(path))
    got = con.execute(
        "SELECT role, source, release, path, bytes, sha256 FROM build_inputs "
        "WHERE role = 'LTP corrections'"
    ).fetchall()
    assert got == [recorded("LTP corrections", str(path), path)]


def test_a_build_keeps_its_ledger(con, tmp_path):
    """build() ends with the ledger table, one row per record it read, which the
    database keeps for inspection: the tiny build's two LTP records and three GTDB
    genomes, the genome with only a domain included."""
    build(con, **write_build_inputs(tmp_path))
    got = con.execute("SELECT source, id FROM ledger ORDER BY source, id").fetchall()
    assert got == [
        ("GTDB", "G000000001"),
        ("GTDB", "G000000003"),
        ("GTDB", "G000000004"),
        ("LTP", "AB000001"),
        ("LTP", "AB000002"),
    ]


def test_without_a_taxdump_a_build_reads_ncbis_current_dump_through_the_cache(
    con, tmp_path, monkeypatch
):
    """With no taxdump, build() has load_ncbi download NCBI's current dump into the
    cache directory, so the file read can be checksummed like any other."""
    inputs = write_build_inputs(tmp_path)
    path = inputs.pop("taxdump")
    calls = []

    def load_ncbi(con, taxdump=None, cache_dir=None):
        calls.append((taxdump, cache_dir))
        miintax.sources.load_ncbi(con, path)

    monkeypatch.setattr(miintax.pipeline, "load_ncbi", load_ncbi)
    cache = str(tmp_path / "cache")
    build(con, **inputs, cache_dir=cache)
    assert calls == [(None, cache)]


INPUTS = "SELECT role, source, release, path, bytes, sha256 FROM build_inputs"

# The tiny build's ledger: its two LTP records and its three GTDB genomes.
TINY_IDS = ["AB000001", "AB000002", "G000000001", "G000000003", "G000000004"]


def test_inputs_given_as_urls_are_each_downloaded_once(con, tmp_path, serve):
    """An input given as a URL is downloaded once, and the build reads and checksums
    that copy. A second download for the checksum could get other bytes than the build
    read, if the file changed on the server in between, and would fetch a large GTDB
    file twice. Each served file gets one GET, and build_inputs records the URL with
    the served file's size and SHA-256."""
    inputs = write_build_inputs(tmp_path)
    with tarfile.open(tmp_path / "taxdump.tar.gz", "w:gz") as archive:
        for name in ("names.dmp", "nodes.dmp"):
            archive.add(Path(inputs["taxdump"]) / name, arcname=name)
    shutil.copy(miintax.corrections.LTP_CORRECTIONS, tmp_path / "corrections.ndjson")
    base, server = serve(tmp_path)
    files = {
        "GTDB metadata": "bac120_metadata_r232.tsv",
        "LTP": "ltp.csv",
        "NCBI taxdump": "taxdump.tar.gz",
        "tree": "tree.nwk",
        "LTP corrections": "corrections.ndjson",
    }
    url = {role: f"{base}/{name}" for role, name in files.items()}
    build(
        con,
        gtdb_metadata=[url["GTDB metadata"]],
        ltp=url["LTP"],
        taxdump=url["NCBI taxdump"],
        tree=url["tree"],
        ltp_corrections=url["LTP corrections"],
    )
    expected = []
    for role, name in files.items():
        local = recorded(role, url[role], tmp_path / name)
        expected.append((*local[:3], url[role], *local[4:]))
    assert sorted(con.execute(INPUTS).fetchall()) == sorted(expected)
    gets = Counter(path for method, path in server.requests if method == "GET")
    assert gets == {f"/{name}": 1 for name in files.values()}
    ids = con.execute("SELECT id FROM ledger ORDER BY id").fetchall()
    assert [id for (id,) in ids] == TINY_IDS


@pytest.mark.parametrize("gtdb", ["file", "directory"])
def test_input_paths_with_glob_characters_name_those_files(con, tmp_path, gtdb):
    """DuckDB's readers take a glob, and read a path as it is named only when the glob
    matches nothing, so 'in[1]/ltp.csv' would read 'in1/ltp.csv' where one exists. A
    build reads, and records, the files named: here the inputs are in 'in[1]', and
    'in1' beside it holds other files under the same names, for each input and for a
    GTDB source given as a file or as its directory."""
    real = tmp_path / "in[1]"
    real.mkdir()
    inputs = write_build_inputs(real)
    corrections = real / "corrections.ndjson"
    shutil.copy(miintax.corrections.LTP_CORRECTIONS, corrections)
    taxdump = Path(inputs["taxdump"])
    named = [
        Path(inputs["gtdb_metadata"][0]),
        Path(inputs["ltp"]),
        taxdump / "names.dmp",
        taxdump / "nodes.dmp",
        Path(inputs["tree"]),
        corrections,
    ]
    for path in named:
        decoy = tmp_path / "in1" / path.relative_to(real)
        decoy.parent.mkdir(parents=True, exist_ok=True)
        decoy.write_text("decoy\n")
    source = str(real) if gtdb == "directory" else inputs["gtdb_metadata"][0]
    build(
        con,
        **inputs | {"gtdb_metadata": [source]},
        ltp_corrections=str(corrections),
    )
    assert sorted(con.execute(INPUTS).fetchall()) == sorted(
        [
            recorded("GTDB metadata", source, named[0]),
            recorded("LTP", inputs["ltp"], named[1]),
            recorded("NCBI taxdump", inputs["taxdump"], named[2]),
            recorded("NCBI taxdump", inputs["taxdump"], named[3]),
            recorded("tree", inputs["tree"], named[4]),
            recorded("LTP corrections", str(corrections), corrections),
        ]
    )
    ids = con.execute("SELECT id FROM ledger ORDER BY id").fetchall()
    assert [id for (id,) in ids] == TINY_IDS
