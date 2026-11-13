"""Reading and normalizing the GTDB, LTP and NCBI inputs: a faithful port of pltax's
GTDB and LTP readers. Each test writes its own small input files."""

import logging

import duckdb
import pytest
from input_files import write_dmp, write_ltp, write_metadata, write_tsv

from miintax.db import connect
from miintax.sources import (
    g_accession,
    load_gtdb,
    load_ltp,
    load_ncbi,
    ncbi_names_query,
)

BAC = (
    "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;"
    "s__Bacillus subtilis"
)
ARC = (
    "d__Archaea;p__Thermoproteota;c__Nitrososphaeria;o__Nitrososphaerales;"
    "f__Nitrosopumilaceae;g__Nitrosopumilus;s__Nitrosopumilus maritimus"
)
# Actinomycetia twice, to show that only the first is corrected.
ACTINO = (
    "d__Bacteria;p__Actinomycetota;c__Actinomycetia;o__Actinomycetia_A;f__F;g__G;s__G s"
)


def rows(con, query):
    return con.execute(query).fetchall()


def columns(con, query):
    return [d[0] for d in con.execute(f"SELECT * FROM ({query}) LIMIT 0").description]


# --- G-accessions ----------------------------------------------------------------------


@pytest.mark.parametrize(
    "accession, expected",
    [
        ("RS_GCF_001405615.1", "G001405615"),
        ("GB_GCA_020721425.1", "G020721425"),
        ("GCA_020721425.1", "G020721425"),
        ("foo", None),
        (None, None),
    ],
)
def test_g_accession(con, accession, expected):
    """The GG2 tree names a GTDB genome 'G' plus the nine digits of its assembly
    accession, as pltax derived it; qc_failed's accessions lack the RS_/GB_ prefix but
    give the same id. Without those digits there is no id."""
    sql = f"SELECT {g_accession('x')} FROM (SELECT ?::VARCHAR AS x)"
    assert con.execute(sql, [accession]).fetchone()[0] == expected


# --- GTDB ------------------------------------------------------------------------------


def gtdb_files(tmp_path, bacteria=(("GB_GCA_000000003.1", ACTINO),)):
    """qc_failed (with its own header style), ar53 and bac120 inputs, under GTDB's
    file names: miint tells a metadata file's domain from its name."""
    qc = write_tsv(
        tmp_path / "qc_failed_r232.tsv",
        ["Accession", "GTDB taxonomy", "NCBI species"],
        [["GCA_000000001.1", ACTINO, "s__G s"]],
    )
    ar53 = write_metadata(
        tmp_path / "ar53_metadata_r232.tsv.gz", [("RS_GCF_000000002.1", ARC)]
    )
    bac120 = write_metadata(tmp_path / "bac120_metadata_r232.tsv.gz", bacteria)
    return [str(bac120), str(ar53)], str(qc)


def test_load_gtdb_unions_the_inputs_with_their_subsets(con, tmp_path):
    """GTDB's records are qc_failed plus the archaeal and bacterial metadata. The subset
    is 'failed' for qc_failed rows, and the domain for the others, so a later policy
    for qc_failed's stale taxonomy can find them."""
    metadata, qc_failed = gtdb_files(tmp_path)
    load_gtdb(con, metadata, qc_failed)
    assert sorted(rows(con, "SELECT accession, subset FROM gtdb_raw")) == [
        ("GB_GCA_000000003.1", "bacteria"),
        ("GCA_000000001.1", "failed"),
        ("RS_GCF_000000002.1", "archaea"),
    ]


def test_load_gtdb_without_qc_failed(con, tmp_path):
    """qc_failed is optional."""
    metadata, _ = gtdb_files(tmp_path)
    load_gtdb(con, metadata)
    assert sorted(rows(con, "SELECT subset FROM gtdb_raw")) == [
        ("archaea",),
        ("bacteria",),
    ]


def test_an_unexpected_domain_raises(con, tmp_path):
    """A metadata row outside Archaea and Bacteria means the input is not what it
    claims to be; it is named rather than given a made-up subset."""
    metadata, qc_failed = gtdb_files(
        tmp_path, bacteria=(("RS_GCF_000000004.1", "d__Viruses;p__X"),)
    )
    with pytest.raises(ValueError, match="RS_GCF_000000004.1"):
        load_gtdb(con, metadata, qc_failed)


def test_a_missing_column_raises(con, tmp_path):
    """An input without accession or gtdb_taxonomy fails, naming the file."""
    bad = write_tsv(
        tmp_path / "bac120_metadata_r232.tsv", ["acc", "gtdb_taxonomy"], [["a", BAC]]
    )
    with pytest.raises(ValueError, match=r"bac120_metadata_r232\.tsv.*accession"):
        load_gtdb(con, [str(bad)])


def test_a_metadata_file_not_named_for_a_domain_raises(con, tmp_path):
    """GTDB's metadata comes as bac120_* and ar53_* files, and miint, which reads them,
    tells the domain from the name. Any other name fails, naming the file."""
    other = write_tsv(
        tmp_path / "metadata.tsv", ["accession", "gtdb_taxonomy"], [["a", BAC]]
    )
    with pytest.raises(ValueError, match=r"metadata\.tsv"):
        load_gtdb(con, [str(other)])


def test_a_release_directory_reads_like_its_files(con, tmp_path):
    """A directory holding one release's files, such as a copy of GTDB's release or
    miint's cache of it, can be given for both the metadata and qc_failed. It gives the
    same tables as the files given one by one."""
    metadata, qc_failed = gtdb_files(tmp_path)
    load_gtdb(con, [str(tmp_path)], str(tmp_path))
    by_directory = sorted(rows(con, "SELECT * FROM gtdb_lineage"), key=str)
    with connect() as other:
        load_gtdb(other, metadata, qc_failed)
        assert by_directory == sorted(
            rows(other, "SELECT * FROM gtdb_lineage"), key=str
        )


def test_an_html_page_given_as_metadata_raises(con, tmp_path):
    """A web server can answer a dead download URL with an HTML page and status 200, as
    LTP's old URL now does. Read as GTDB metadata, it fails instead of loading
    nonsense."""
    page = tmp_path / "bac120_metadata_r232.tsv"
    page.write_text("<!doctype html>\n<html lang='en'>\n</html>\n")
    with pytest.raises(ValueError, match=r"bac120_metadata_r232\.tsv"):
        load_gtdb(con, [str(page)])


def test_actinomycetia_is_corrected_once_and_only_in_qc_failed(con, tmp_path):
    """qc_failed's taxonomy is older than the metadata's: pltax renamed the first
    Actinomycetia there to Actinomycetes. gtdb_raw keeps the string as read."""
    metadata, qc_failed = gtdb_files(tmp_path)
    load_gtdb(con, metadata, qc_failed)
    lineage = dict(rows(con, "SELECT accession, lineage FROM gtdb_lineage"))
    assert lineage["GCA_000000001.1"] == ACTINO.replace(
        "Actinomycetia", "Actinomycetes", 1
    )
    assert lineage["GB_GCA_000000003.1"] == ACTINO
    raw = dict(rows(con, "SELECT accession, gtdb_taxonomy FROM gtdb_raw"))
    assert raw["GCA_000000001.1"] == ACTINO


def test_gtdb_lineage_has_ids_and_parsed_lineages(con, tmp_path):
    """gtdb_lineage is what the passes match against: the G-id, the accession and
    subset for provenance, the corrected lineage string, and its struct."""
    metadata, qc_failed = gtdb_files(tmp_path)
    load_gtdb(con, metadata, qc_failed)
    assert columns(con, "SELECT * FROM gtdb_lineage") == [
        "id",
        "accession",
        "subset",
        "ncbi_species_taxid",
        "gtdb_type_designation_ncbi_taxa",
        "lineage",
        "lin",
    ]
    lin = dict(rows(con, "SELECT id, lin FROM gtdb_lineage"))
    assert lin["G000000001"]["class"] == "Actinomycetes"
    assert lin["G000000002"]["genus"] == "Nitrosopumilus"
    assert lin["G000000003"]["order"] == "Actinomycetia"
    assert lin["G000000003"]["order_poly"] == "A"


def test_gtdb_keeps_each_genomes_ncbi_species_and_type_designation(con, tmp_path):
    """A genome's NCBI species taxid and its type designation link LTP records to their
    type strains, so both are kept, the taxid as an integer like ncbi_names'. qc_failed
    has neither column, and its rows get NULL: they are never type material."""
    _, qc_failed = gtdb_files(tmp_path)
    bac120 = write_tsv(
        tmp_path / "bac120_metadata_r232.tsv",
        [
            "accession",
            "gtdb_taxonomy",
            "ncbi_species_taxid",
            "gtdb_type_designation_ncbi_taxa",
        ],
        [["RS_GCF_000000004.1", BAC, "1423", "type strain of species"]],
    )
    load_gtdb(con, [str(bac120)], qc_failed)
    kept = "ncbi_species_taxid, gtdb_type_designation_ncbi_taxa"
    assert sorted(rows(con, f"SELECT id, {kept} FROM gtdb_lineage")) == [
        ("G000000001", None, None),
        ("G000000004", 1423, "type strain of species"),
    ]
    assert sorted(rows(con, f"SELECT accession, {kept} FROM gtdb_raw")) == [
        ("GCA_000000001.1", None, None),
        ("RS_GCF_000000004.1", 1423, "type strain of species"),
    ]


@pytest.mark.parametrize(
    "missing", ["ncbi_species_taxid", "gtdb_type_designation_ncbi_taxa"]
)
def test_metadata_without_a_type_column_raises(con, tmp_path, missing):
    """Without a genome's NCBI species or type designation, no LTP record could find
    its type strain, and the build would silently fall back to names: it fails
    instead, naming the file that lacks the column, and the column."""
    header = ["accession", "gtdb_taxonomy", "ncbi_species_taxid"]
    header += ["gtdb_type_designation_ncbi_taxa"]
    header.remove(missing)
    bad = write_tsv(
        tmp_path / "bac120_metadata_r232.tsv",
        header,
        [["RS_GCF_000000004.1", BAC, "1423"]],
    )
    message = rf"bac120_metadata_r232\.tsv has no column '{missing}'"
    with pytest.raises(ValueError, match=message):
        load_gtdb(con, [str(bad)])


def test_duplicate_ids_raise(con, tmp_path):
    """RS_ and GB_ versions of one assembly share a G-id, as would a genome in both
    qc_failed and the metadata. pltax kept both rows and wrote two primary lines for
    one tree tip. The load fails instead, naming the ids."""
    metadata, qc_failed = gtdb_files(
        tmp_path, bacteria=(("GB_GCA_000000002.1", BAC), ("foo", BAC))
    )
    with pytest.raises(ValueError, match="gtdb_lineage: duplicate ids: G000000002"):
        load_gtdb(con, metadata, qc_failed)


def test_rows_without_an_id_are_kept_and_logged(con, tmp_path, caplog):
    """An accession without nine digits has no G-id, so it can't be a tree tip, but
    its lineage still counts when LTP records are matched by name, as in pltax."""
    metadata, qc_failed = gtdb_files(tmp_path, bacteria=(("foo", BAC),))
    caplog.set_level(logging.WARNING, logger="miintax")
    load_gtdb(con, metadata, qc_failed)
    ids = [row[0] for row in rows(con, "SELECT id FROM gtdb_lineage")]
    assert ids.count(None) == 1
    assert "have no id" in caplog.text


# --- LTP -------------------------------------------------------------------------------

LTP_LINEAGE = "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Bacillus"


def ltp_lineages(con, tmp_path, *records):
    """Load LTP records from a csv and return {id: corrected lineage string}."""
    load_ltp(con, write_ltp(tmp_path / "ltp.csv", records))
    return dict(rows(con, "SELECT id, lineage FROM ltp_lineage"))


def test_a_leading_space_before_bacteria_is_removed_once(con, tmp_path):
    """18 LTP 10_2024 lineages start with ' Bacteria'. pltax's replace fixed the first
    occurrence only, wherever it is."""
    got = ltp_lineages(
        con, tmp_path, ("A1", "Bacillus subtilis", " Bacteria;Bacillota; Bacteria")
    )
    assert got["A1"] == "Bacteria;Bacillota; Bacteria;Bacillus subtilis"


def test_the_species_is_appended_to_the_lineage(con, tmp_path):
    """LTP lineages stop at genus, and the species column completes them. pltax's
    concat_str gave NULL when either part is missing; 3 LTP 10_2024 rows lack each."""
    got = ltp_lineages(
        con,
        tmp_path,
        ("A1", "Bacillus subtilis", LTP_LINEAGE),
        ("A2", None, LTP_LINEAGE),
        ("A3", "Bacillus cereus", None),
    )
    assert got == {"A1": LTP_LINEAGE + ";Bacillus subtilis", "A2": None, "A3": None}


def test_aj288899_duplicated_phylum_is_collapsed(con, tmp_path):
    """AJ288899's lineage repeats Bdellovibrionota, shifting every rank below it."""
    got = ltp_lineages(
        con,
        tmp_path,
        (
            "AJ288899",
            "Bdellovibrio exovorus",
            "Bacteria;Bdellovibrionota;Bdellovibrionota;Bdellovibrionia;"
            "Bdellovibrionales;Bdellovibrionaceae;Bdellovibrio",
        ),
    )
    assert got["AJ288899"] == (
        "Bacteria;Bdellovibrionota;Bdellovibrionia;Bdellovibrionales;"
        "Bdellovibrionaceae;Bdellovibrio;Bdellovibrio exovorus"
    )


def test_hq223108_empty_rank_is_removed(con, tmp_path):
    """HQ223108's lineage has an empty field after Actinomycetota, shifting every rank
    below it."""
    got = ltp_lineages(
        con,
        tmp_path,
        (
            "HQ223108",
            "Solirubrobacter ginsenosidimutans",
            "Bacteria;Actinomycetota;;Thermoleophilia;Solirubrobacterales;"
            "Solirubrobacteraceae;Solirubrobacter",
        ),
    )
    assert got["HQ223108"] == (
        "Bacteria;Actinomycetota;Thermoleophilia;Solirubrobacterales;"
        "Solirubrobacteraceae;Solirubrobacter;Solirubrobacter ginsenosidimutans"
    )


def test_kf303137_lineage_is_replaced_and_loses_its_species(con, tmp_path):
    """KF303137's lineage lacked its genus. pltax set the whole lineage after appending
    the species, so the record ends at genus."""
    # pltax defect D6: changes in M13
    got = ltp_lineages(
        con,
        tmp_path,
        (
            "KF303137",
            "Aestuariibaculum suncheonense",
            "Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae",
        ),
    )
    assert got["KF303137"] == (
        "Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae;"
        "Aestuariibaculum"
    )
    [lin] = [row[0] for row in rows(con, "SELECT lin FROM ltp_lineage")]
    assert lin["genus"] == "Aestuariibaculum"
    assert lin["species"] is None


def test_cp1252_punctuation_is_read_as_pltax_read_it(con, tmp_path):
    """LTP is cp1252, and pltax decoded it as such: bytes 0x80-0x9F are punctuation
    like curly quotes, not latin-1's control characters. A future release using them
    loads as it did in pltax."""
    path = tmp_path / "ltp.csv"
    path.write_bytes(b"A1\tFoo \x93bar\x94\tBacteria;Foo\tx\t\n")
    load_ltp(con, str(path))
    [(species,)] = rows(con, "SELECT species FROM ltp_raw")
    assert species == "Foo \u201cbar\u201d"


def test_bytes_undefined_in_cp1252_raise(con, tmp_path):
    """cp1252 leaves five bytes undefined (0x81, 0x8D, 0x8F, 0x90, 0x9D). pltax's
    decoder refused them, and so does miintax, naming the file."""
    path = tmp_path / "ltp.csv"
    path.write_bytes(b"A1\tFoo \x81bar\tBacteria;Foo\tx\t\n")
    with pytest.raises(ValueError, match=r"ltp\.csv"):
        load_ltp(con, str(path))


def test_parquet_control_characters_raise(con, tmp_path):
    """cp1252 never decodes to the control characters U+0080-U+009F, so a parquet
    input holding them was not decoded as LTP's csv should be. It fails, naming the
    accessions."""
    path = tmp_path / "ltp.parquet"
    con.execute(
        f"""COPY (SELECT 'A1' AS accession_ltp, 'Foo ' || chr(147) || 'bar'
                         AS lineage_ltp_species, 'Bacteria;Foo' AS lineage_ltp,
                         'x' AS _unused1, NULL::VARCHAR AS _unused2)
            TO '{path}' (FORMAT parquet)"""
    )
    with pytest.raises(ValueError, match="A1"):
        load_ltp(con, str(path))


def test_a_non_breaking_space_is_read_as_u00a0(con, tmp_path):
    """60 LTP 10_2024 rows hold a non-breaking space (byte 0xA0), which cp1252 reads
    as U+00A0."""
    load_ltp(
        con,
        write_ltp(
            tmp_path / "ltp.csv",
            [("ACDP02000000", "Oxalobacter paraformigenes ", LTP_LINEAGE)],
        ),
    )
    [(species,)] = rows(con, "SELECT species FROM ltp_raw")
    assert species == "Oxalobacter paraformigenes "


def test_an_html_page_given_as_ltp_raises(con, tmp_path):
    """LTP's old download URL now serves an HTML page with status 200. Read as LTP, it
    fails, naming the file."""
    page = tmp_path / "page.csv"
    page.write_text("<!doctype html>\n<html lang='en'>\n</html>\n")
    with pytest.raises(ValueError, match=r"page\.csv"):
        load_ltp(con, str(page))


def test_ltp_tables_have_their_columns(con, tmp_path):
    """ltp_raw holds the file as read; ltp_lineage the corrected string and its struct."""
    ltp_lineages(con, tmp_path, ("A1", "Bacillus subtilis", LTP_LINEAGE))
    assert columns(con, "SELECT * FROM ltp_raw") == ["accession", "species", "lineage"]
    assert columns(con, "SELECT * FROM ltp_lineage") == ["id", "lineage", "lin"]


def test_pltax_parquet_cache_reads_like_the_csv(tmp_path):
    """pltax cached LTP as parquet (accession_ltp, lineage_ltp_species, lineage_ltp,
    _unused1, _unused2), and miintax's release cache uses the same layout. Both inputs
    give the same tables."""
    records = [
        (
            "A1",
            "Bacillus subtilis",
            " Bacteria;Bacillota;Bacilli;Bacillales;B;Bacillus",
        ),
        ("KF303137", "Aestuariibaculum suncheonense", "Bacteria;Bacteroidota"),
        ("A3", None, LTP_LINEAGE),
    ]
    csv = write_ltp(tmp_path / "ltp.csv", records)
    parquet = tmp_path / "ltp.parquet"
    values = ", ".join(
        "(" + ", ".join("NULL" if v is None else f"'{v}'" for v in r) + ", 'x', NULL)"
        for r in records
    )
    with duckdb.connect() as a, duckdb.connect() as b:
        a.execute(
            f"""COPY (SELECT * FROM (VALUES {values})
                      t(accession_ltp, lineage_ltp_species, lineage_ltp, _unused1,
                        _unused2))
                TO '{parquet}' (FORMAT parquet)"""
        )
        load_ltp(a, csv)
        load_ltp(b, str(parquet))
        for table in ("ltp_raw", "ltp_lineage"):
            query = f"SELECT * FROM {table} ORDER BY 1"
            assert rows(a, query) == rows(b, query), table


# --- NCBI ------------------------------------------------------------------------------


def test_ncbi_names_query_without_a_taxdump_uses_mints_download():
    """With no taxdump, miint downloads the current dump and caches it itself. This
    checks the generated SQL only, so no test touches the network."""
    query = ncbi_names_query(None)
    assert "read_ncbi_taxdump_names()" in query
    assert "read_ncbi_taxdump()" in query


def test_ncbi_names_query_with_a_taxdump():
    """A given taxdump (archive or directory) is passed to both readers."""
    query = ncbi_names_query("/x/taxdump.tar.gz")
    assert "read_ncbi_taxdump_names('/x/taxdump.tar.gz')" in query
    assert "read_ncbi_taxdump('/x/taxdump.tar.gz')" in query


def test_load_ncbi_reads_every_name_with_its_rank(con, tmp_path):
    """The synonym pass looks up every name class (synonyms included) by rank, as
    pltax's names-joined-to-nodes table did."""
    node = ["", "0", "0", "11", "0", "0", "0", "0", "0", ""]
    write_dmp(
        tmp_path / "nodes.dmp",
        [
            ["1", "1", "no rank", *node],
            ["2", "1", "superkingdom", *node],
            ["1224", "2", "phylum", *node],
        ],
    )
    write_dmp(
        tmp_path / "names.dmp",
        [
            ["1", "all", "", "synonym"],
            ["1", "root", "", "scientific name"],
            ["2", "Bacteria", "Bacteria <bacteria>", "scientific name"],
            ["1224", "Pseudomonadota", "", "scientific name"],
            ["1224", "Proteobacteria", "", "synonym"],
        ],
    )
    load_ncbi(con, str(tmp_path))
    got = rows(con, "SELECT taxid, name, name_class, rank FROM ncbi_names")
    assert sorted(got) == [
        (1, "all", "synonym", "no rank"),
        (1, "root", "scientific name", "no rank"),
        (2, "Bacteria", "scientific name", "superkingdom"),
        (1224, "Proteobacteria", "synonym", "phylum"),
        (1224, "Pseudomonadota", "scientific name", "phylum"),
    ]
