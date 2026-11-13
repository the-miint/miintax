"""The outputs: the taxonomy tables, provenance, and the two files tax2tree reads.

The primary file holds every tree tip with its lineage: LTP records with their final
lineage and GTDB genomes with their own. The secondary file holds the LTP records whose
final lineage stops above species, completed from LTP's own lineage. tax2tree uses
both, so their lines must be exactly what pltax wrote. The taxonomy tables hold the
same records in miint's lineage columns, and provenance says how each record got its
lineage.
"""

import pytest
from input_files import BUILD_PRIMARY, BUILD_SECONDARY, write_build_inputs
from pass_inputs import PLTAX_GTDB, PLTAX_LTP, PLTAX_TREE, run_all_passes

import miintax.pipeline
from miintax.output import build_outputs, read_outputs, write_outputs, write_tsv
from miintax.pipeline import build
from miintax.sources import load_gtdb, load_ltp

# pltax's records after both passes on its tree, with GD nearest LC: LA and LB match
# exactly at species, LC is placed in gC sC_B, LD matches at genus and LE at order.
# Lines are sorted by lineage, then id.
PRIMARY_TSV = (
    "GA\td__dA; p__pXA; c__cA; o__oA; f__fA; g__gA; s__gA sA\n"
    "LA\td__dA; p__pXA; c__cA; o__oA; f__fA; g__gA; s__gA sA\n"
    "LE\td__dA; p__pXB; c__cB; o__oB; f__; g__; s__\n"
    "GB\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gB_A; s__gB_A sB\n"
    "LB\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gB_A; s__gB_A sB\n"
    "LD\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__\n"
    "GC\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_A\n"
    "GD\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_B\n"
    "LC\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_B\n"
    "GE\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sC_C\n"
)
# LD and LE, completed from LTP: LD's species, and LE's family, genus and species.
SECONDARY_TSV = (
    "LD\td__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sD\n"
    "LE\td__dA; p__pXB; c__cB; o__oB; f__fX; g__gX; s__gX sX\n"
)
PRIMARY = dict(line.split("\t") for line in PRIMARY_TSV.splitlines())
SECONDARY = dict(line.split("\t") for line in SECONDARY_TSV.splitlines())

TAXONOMY_COLUMNS = [
    "id",
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "strain",
    "lineage",
]


@pytest.fixture
def outputs(con, tmp_path):
    """A connection after the passes on pltax's records and tree, and the outputs."""
    run_all_passes(con, tmp_path, PLTAX_TREE.format(gd=0.01), PLTAX_GTDB, PLTAX_LTP)
    build_outputs(con)
    return con


def lineages(con, table):
    """table's (id, lineage) rows as a dict, after checking no id repeats."""
    rows = con.execute(f"SELECT id, lineage FROM {table}").fetchall()
    result = dict(rows)
    assert len(result) == len(rows), f"{table} repeats an id"
    return result


# --- primary and secondary -------------------------------------------------------------


def test_primary_holds_every_tip_with_its_lineage(outputs):
    """LTP records carry their final lineage and GTDB genomes their own, as GG2
    strings. A record cut above species keeps its empty tags (LD's 's__', LE's
    'f__; g__; s__'), as pltax wrote them."""
    assert lineages(outputs, "taxonomy_primary") == PRIMARY


def test_the_secondary_completes_records_cut_above_species(outputs):
    """The secondary file holds only the LTP records whose final lineage stops above
    species, each rank it lacks taken from LTP's own lineage: LD gets its species
    from LTP and LE its family, genus and species. GTDB genomes and records already
    complete are absent."""
    assert lineages(outputs, "taxonomy_secondary") == SECONDARY


def test_only_tree_tips_are_written(con, tmp_path):
    """tax2tree decorates the tree, so a record that isn't one of its tips is left
    out of both files, even with a lineage: here GE and LE."""
    newick = (
        "((GA:0.1,LA:0.2):0.3,(GB:0.2,LB:0.1,GC:0.5):0.2,(GD:0.01,LC:0.2):0.2,"
        "LD:0.2)root;"
    )
    run_all_passes(con, tmp_path, newick, PLTAX_GTDB, PLTAX_LTP)
    build_outputs(con)
    absent = {"GE", "LE"}
    assert lineages(con, "taxonomy_primary") == {
        id: lineage for id, lineage in PRIMARY.items() if id not in absent
    }
    assert lineages(con, "taxonomy_secondary") == {"LD": SECONDARY["LD"]}


# Three more LTP records, tips beside LD and LE.
EXTRA_LTP = [
    # Suffixes in LTP's own lineage. GTDB has no family fY, so LF matches at order.
    ("LF", "dA;pB;cB;oB;fY_A;gY_B;gY_B sY_C"),
    # No species in LTP's lineage. LG matches at order.
    ("LG", "dA;pB;cB;oB;fZ;gZ"),
    # No GTDB domain dZ, so LH has no match at all.
    ("LH", "dZ;pZ;cZ;oZ;fZ;gZ;gZ sZ"),
]
EXTRA_TREE = (
    "((GA:0.1,LA:0.2):0.3,(GB:0.2,LB:0.1,GC:0.5):0.2,(GD:0.01,LC:0.2,GE:0.2):0.2,"
    "(LD:0.1,LE:0.1,LF:0.1,LG:0.1,LH:0.1):0.1)root;"
)


@pytest.fixture
def extended(con, tmp_path):
    """outputs, with EXTRA_LTP's records added to pltax's."""
    run_all_passes(con, tmp_path, EXTRA_TREE, PLTAX_GTDB, PLTAX_LTP + EXTRA_LTP)
    build_outputs(con)
    return con


def test_the_secondary_fills_base_names_without_suffixes(extended):
    """pltax filled a missing rank with LTP's base name only, so LF's family, genus
    and species come without LTP's suffixes A, B and C."""
    assert lineages(extended, "taxonomy_secondary").get("LF") == (
        "d__dA; p__pXB; c__cB; o__oB; f__fY; g__gY; s__gY sY"
    )


def test_a_record_ltp_cannot_complete_is_left_out_of_the_secondary(extended):
    """LG's LTP lineage has no species, so even filled, its lineage stops above
    species, and the secondary file leaves it out. It is still in the primary file."""
    assert "LG" not in lineages(extended, "taxonomy_secondary")
    assert lineages(extended, "taxonomy_primary").get("LG") == (
        "d__dA; p__pXB; c__cB; o__oB; f__; g__; s__"
    )


def test_a_record_without_a_match_has_empty_tags_and_ltps_lineage(extended):
    """LH matched nothing. pltax wrote it to the primary file with every tag empty,
    and to the secondary file with LTP's whole lineage."""
    assert lineages(extended, "taxonomy_primary").get("LH") == (
        "d__; p__; c__; o__; f__; g__; s__"
    )
    assert lineages(extended, "taxonomy_secondary").get("LH") == (
        "d__dZ; p__pZ; c__cZ; o__oZ; f__fZ; g__gZ; s__gZ sZ"
    )


# --- the taxonomy tables ---------------------------------------------------------------


@pytest.mark.parametrize("table", ["taxonomy_primary", "taxonomy_secondary"])
def test_the_taxonomy_tables_have_miints_lineage_columns(outputs, table):
    """The rank columns are those of miint's read_ncbi_lineage and taxonomy_lineage,
    all VARCHAR, so the tables can be compared with other taxonomies there, followed
    by the GG2 lineage string."""
    described = outputs.execute(f"DESCRIBE {table}").fetchall()
    assert [(row[0], row[1]) for row in described] == [
        (name, "VARCHAR") for name in TAXONOMY_COLUMNS
    ]


def test_a_taxonomy_row_holds_bare_names(outputs):
    """Each rank holds its label without the tag, GTDB's suffix kept, the species as a
    binomial, and NULL where the lineage stops. strain is always NULL. lineage is the
    line's GG2 string."""
    rows = outputs.execute(
        "SELECT * FROM taxonomy_primary WHERE id IN ('GB', 'LE') ORDER BY id"
    ).fetchall()
    assert rows == [
        ("GB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB", None, PRIMARY["GB"]),
        ("LE", "dA", "pXB", "cB", "oB", None, None, None, None, PRIMARY["LE"]),
    ]
    secondary = outputs.execute(
        "SELECT * FROM taxonomy_secondary WHERE id = 'LD'"
    ).fetchall()
    assert secondary == [
        ("LD", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sD", None, SECONDARY["LD"]),
    ]


# --- provenance ------------------------------------------------------------------------


def test_provenance_says_how_each_primary_record_got_its_lineage(outputs):
    """One row per primary record: for an LTP record, the method, the rank it matched
    at, how many lineages the choice was made from, and for a placement, the genome
    it was placed by; for a GTDB genome, only its source."""
    described = outputs.execute("DESCRIBE provenance").fetchall()
    assert [row[0] for row in described] == [
        "id",
        "source",
        "method",
        "rank",
        "n_alternatives",
        "matched_gtdb_id",
    ]
    rows = {
        row[0]: row[1:]
        for row in outputs.execute("SELECT * FROM provenance").fetchall()
    }
    assert rows.keys() == PRIMARY.keys()
    assert rows["LC"] == ("ltp", "phylogenetic", "species", 2, "GD")
    assert rows["LD"] == ("ltp", "exact", "genus", 1, None)
    assert rows["GA"] == ("gtdb", None, None, None, None)


# --- the files -------------------------------------------------------------------------


def test_the_files_are_written_as_pltax_wrote_them(outputs, tmp_path):
    """Each line is id, a tab and the lineage, with no header and no quoting, sorted
    by lineage and then by id: tied lineages (GA and LA, GB and LB, GD and LC) come in
    id order, where pltax's order was arbitrary."""
    prefix = tmp_path / "out"
    write_outputs(outputs, str(prefix))
    assert (tmp_path / "out.primary.tsv").read_bytes() == PRIMARY_TSV.encode()
    assert (tmp_path / "out.secondary.tsv").read_bytes() == SECONDARY_TSV.encode()


def test_tied_lineages_are_written_in_id_order(con, tmp_path):
    """The order of the rows in the table doesn't decide the order of tied lines."""
    con.execute(
        "CREATE TABLE t AS SELECT * FROM (VALUES ('B', 'x'), ('A', 'x'), ('C', 'w')) v(id, lineage)"
    )
    path = tmp_path / "t.tsv"
    write_tsv(con, "t", str(path))
    assert path.read_bytes() == b"C\tw\nA\tx\nB\tx\n"


def test_an_empty_table_gives_an_empty_file(con, tmp_path):
    """No header even when there are no rows: an empty secondary file is valid."""
    con.execute("CREATE TABLE t (id VARCHAR, lineage VARCHAR)")
    path = tmp_path / "t.tsv"
    write_tsv(con, "t", str(path))
    assert path.read_bytes() == b""


@pytest.mark.parametrize(
    "id, lineage",
    [
        ("X1\t", "d__a"),
        ("X1", "d__a\tb"),
        ("X1", "d__a\nb"),
        ("X1", "d__a\rb"),
        ("X1", 'd__"a"'),
    ],
)
def test_a_field_tax2tree_cannot_read_raises(con, tmp_path, id, lineage):
    """A tab, a line break or a '"' in an id or lineage would make the writer quote
    the field, and tax2tree doesn't unquote: it would read another id or lineage.
    The ids at fault are named instead."""
    con.execute("CREATE TABLE t (id VARCHAR, lineage VARCHAR)")
    con.execute("INSERT INTO t VALUES (?, ?)", [id, lineage])
    with pytest.raises(ValueError, match="X1"):
        write_tsv(con, "t", str(tmp_path / "t.tsv"))
    assert not (tmp_path / "t.tsv").exists()


@pytest.mark.parametrize(
    "id, lineage", [("", "d__a"), (None, "d__a"), ("X1", ""), ("X1", None)]
)
def test_an_empty_or_null_field_raises(con, tmp_path, id, lineage):
    """The writer quotes an empty field ('""') and writes NULL as an empty one, and
    tax2tree would read either as data. Neither can come from the passes, whose ids
    are tree tips and whose lineages always hold the rank tags."""
    con.execute("CREATE TABLE t (id VARCHAR, lineage VARCHAR)")
    con.execute("INSERT INTO t VALUES (?, ?)", [id, lineage])
    with pytest.raises(ValueError, match="empty or NULL"):
        write_tsv(con, "t", str(tmp_path / "t.tsv"))
    assert not (tmp_path / "t.tsv").exists()


def test_no_file_is_written_unless_both_can_be(outputs, tmp_path):
    """A field that can't be written in the secondary table stops the primary file
    being written too, so the two files on disk always come from one build."""
    outputs.execute(
        "UPDATE taxonomy_secondary SET lineage = lineage || '\t' WHERE id = 'LE'"
    )
    with pytest.raises(ValueError, match="LE"):
        write_outputs(outputs, str(tmp_path / "out"))
    assert not list(tmp_path.glob("out.*"))


# --- reading the files -----------------------------------------------------------------


def test_the_files_read_back_as_the_lines_written(outputs, tmp_path):
    """read_outputs reads an output's two files into (file, id, lineage) rows, the
    lines miintax check and diff work on. What a build writes reads back as the lines
    it checked."""
    prefix = str(tmp_path / "out")
    write_outputs(outputs, prefix)
    read_outputs(outputs, prefix, "read_back")
    query = "SELECT file, id, lineage FROM {} ORDER BY ALL"
    assert outputs.execute(query.format("read_back")).fetchall() == (
        outputs.execute(query.format("lines")).fetchall()
    )


def test_an_empty_secondary_file_reads_as_no_lines(con, tmp_path):
    """An output whose secondary file is empty is valid, and has primary lines only."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV)
    (tmp_path / "out.secondary.tsv").write_text("")
    read_outputs(con, str(tmp_path / "out"), "lines")
    rows = con.execute("SELECT file, id, lineage FROM lines").fetchall()
    assert sorted(rows) == sorted(("primary", *item) for item in PRIMARY.items())


def test_a_missing_file_raises_naming_it(con, tmp_path):
    """Both files make an output; one alone can't be checked or compared."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV)
    with pytest.raises(ValueError, match=r"out\.secondary\.tsv"):
        read_outputs(con, str(tmp_path / "out"), "lines")


@pytest.mark.parametrize(
    "line", ["X1\td__dA\textra\n", "X1\n"], ids=["three fields", "one field"]
)
def test_a_line_without_two_fields_raises_naming_the_file(con, tmp_path, line):
    """tax2tree reads id, a tab and the lineage. A line with another number of fields
    is not one it can read, so reading fails, naming the file."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV + line)
    (tmp_path / "out.secondary.tsv").write_text(SECONDARY_TSV)
    with pytest.raises(ValueError, match=r"out\.primary\.tsv"):
        read_outputs(con, str(tmp_path / "out"), "lines")


def test_a_malformed_lineage_raises_naming_the_id(con, tmp_path):
    """A lineage that isn't seven tagged ranks is refused, naming its id. Fields are
    read exactly as written: a '"' is not a quote."""
    (tmp_path / "out.primary.tsv").write_text(PRIMARY_TSV)
    (tmp_path / "out.secondary.tsv").write_text(
        'X1\t"d__dA; p__pXB; c__cB; o__oB; f__fB; g__gC; s__gC sD"\n'
    )
    with pytest.raises(ValueError, match="malformed.*X1"):
        read_outputs(con, str(tmp_path / "out"), "lines")


# --- build -----------------------------------------------------------------------------

STAGES = {
    "gtdb_raw",
    "gtdb_lineage",
    "ltp_raw",
    "ltp_lineage",
    "ncbi_names",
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
