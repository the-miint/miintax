"""Reading and normalizing the GTDB, LTP and NCBI inputs: a faithful port of pltax's
GTDB and LTP readers. Each test writes its own small input files."""

import datetime
import logging
import tarfile

import duckdb
import pytest
from input_files import recorded, write_dmp, write_ltp, write_metadata, write_tsv
from reference import to_pltax

import miintax.sources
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
# Actinomycetia twice, which the metadata's lineage keeps as written.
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
    accession, as pltax derived it. An accession without the RS_/GB_ prefix, as in
    GTDB's qc_failed file, gives the same id. Without those digits there is no id."""
    sql = f"SELECT {g_accession('x')} FROM (SELECT ?::VARCHAR AS x)"
    assert con.execute(sql, [accession]).fetchone()[0] == expected


# --- GTDB ------------------------------------------------------------------------------


def gtdb_files(tmp_path, bacteria=(("GB_GCA_000000003.1", ACTINO),)):
    """The ar53 and bac120 metadata, under GTDB's file names: miint tells a metadata
    file's domain from its name. Beside them, as in a GTDB release, is a qc_failed
    file, which miintax doesn't read."""
    write_tsv(
        tmp_path / "qc_failed_r232.tsv",
        ["Accession", "GTDB taxonomy", "NCBI species"],
        [["GCA_000000001.1", ACTINO, "s__G s"]],
    )
    ar53 = write_metadata(
        tmp_path / "ar53_metadata_r232.tsv.gz", [("RS_GCF_000000002.1", ARC)]
    )
    bac120 = write_metadata(tmp_path / "bac120_metadata_r232.tsv.gz", bacteria)
    return [str(bac120), str(ar53)]


def test_load_gtdb_unions_the_inputs_with_their_subsets(con, tmp_path):
    """GTDB's records are the archaeal and bacterial metadata, and each row's subset is
    its domain."""
    load_gtdb(con, gtdb_files(tmp_path))
    assert sorted(rows(con, "SELECT accession, subset FROM gtdb_raw")) == [
        ("GB_GCA_000000003.1", "bacteria"),
        ("RS_GCF_000000002.1", "archaea"),
    ]


@pytest.mark.parametrize(
    "lineage", ["d__Bacteria", "d__Bacteria;p__;c__;o__;f__;g__;s__"]
)
def test_a_record_with_only_a_domain_is_left_out_and_logged(
    con, tmp_path, caplog, lineage
):
    """A GTDB record with only a domain, written bare or with empty tags, would tell
    tax2tree nothing beyond the domain, and has no label for an LTP record's name to
    agree with. It stays in gtdb_raw, as read, but not in gtdb_lineage, so no pass
    and no output sees it; the number left out is logged."""
    metadata = gtdb_files(
        tmp_path,
        bacteria=(("GB_GCA_000000003.1", ACTINO), ("RS_GCF_000000004.1", lineage)),
    )
    caplog.set_level(logging.INFO, logger="miintax")
    load_gtdb(con, metadata)
    raw = [row[0] for row in rows(con, "SELECT accession FROM gtdb_raw")]
    assert "RS_GCF_000000004.1" in raw
    ids = {row[0] for row in rows(con, "SELECT id FROM gtdb_lineage")}
    assert ids == {"G000000002", "G000000003"}
    assert "records with only a domain, left out: 1" in caplog.text


def test_a_record_with_any_label_below_the_domain_is_kept(con, tmp_path):
    """Only a record with no label below the domain is left out. One with an empty
    phylum but a species, as qc_failed's Elulimicrobium humile had in r232, is kept: if
    it is a tree tip, the gap in its line is I4's to report."""
    lineage = "d__Bacteria;p__;c__;o__;f__;g__;s__Elulimicrobium humile"
    load_gtdb(con, gtdb_files(tmp_path, bacteria=(("RS_GCF_000000004.1", lineage),)))
    ids = {row[0] for row in rows(con, "SELECT id FROM gtdb_lineage")}
    assert ids == {"G000000002", "G000000004"}


def test_a_record_whose_labels_dont_parse_fails(con, tmp_path):
    """GTDB gives this record a phylum and a class, but miint can't split either: a
    label with a space fails the label pattern. Dropping them would leave a record
    with only a domain, so the build stops, counting both names and naming each."""
    lineage = "d__Bacteria;p__Foo bar;c__Baz qux"
    bacteria = (("RS_GCF_000000004.1", lineage),)
    with pytest.raises(ValueError, match=r"GTDB \(.*\): 2 names") as raised:
        load_gtdb(con, gtdb_files(tmp_path, bacteria=bacteria))
    for part in ("RS_GCF_000000004.1 Foo bar", "RS_GCF_000000004.1 Baz qux"):
        assert part in str(raised.value)


def test_an_unexpected_domain_raises(con, tmp_path):
    """A metadata row outside Archaea and Bacteria means the input is not what it
    claims to be; it is named rather than given a made-up subset."""
    metadata = gtdb_files(
        tmp_path, bacteria=(("RS_GCF_000000004.1", "d__Viruses;p__X"),)
    )
    with pytest.raises(ValueError, match="RS_GCF_000000004.1"):
        load_gtdb(con, metadata)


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
    miint's cache of it, can be given for the metadata. It gives the same tables as the
    files given one by one: the release's qc_failed file isn't read."""
    metadata = gtdb_files(tmp_path)
    load_gtdb(con, [str(tmp_path)])
    by_directory = sorted(rows(con, "SELECT * FROM gtdb_lineage"), key=str)
    with connect() as other:
        load_gtdb(other, metadata)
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


def test_gtdb_lineage_has_ids_and_parsed_lineages(con, tmp_path):
    """gtdb_lineage is what the passes match against: the G-id, the accession and
    subset for provenance, the corrected lineage string, and its struct."""
    load_gtdb(con, gtdb_files(tmp_path))
    assert columns(con, "SELECT * FROM gtdb_lineage") == [
        "id",
        "accession",
        "subset",
        "ncbi_species_taxid",
        "gtdb_type_designation_ncbi_taxa",
        "lineage",
        "lin",
    ]
    lin = dict(rows(con, f"SELECT id, {to_pltax('lin')} FROM gtdb_lineage"))
    assert lin["G000000002"]["genus"] == "Nitrosopumilus"
    assert lin["G000000003"]["order"] == "Actinomycetia"
    assert lin["G000000003"]["order_poly"] == "A"


@pytest.mark.parametrize(
    "lineage",
    [
        "d__Bacteria;c__Bacilli",
        "d__Bacteria;p__p__Bacillota",
        "d__Bacteria;;c__Bacilli",
    ],
)
def test_a_gtdb_lineage_miint_cant_read_raises_naming_it(con, tmp_path, lineage):
    """GTDB's lineages are read with miint's parse_lineage, which refuses a skipped
    rank, a doubled tag or an empty field rather than shifting names into the wrong
    ranks or dropping them. A build stops, naming GTDB and the lineage."""
    files = gtdb_files(tmp_path, bacteria=(("GB_GCA_000000009.1", lineage),))
    with pytest.raises(ValueError, match="GTDB") as raised:
        load_gtdb(con, files)
    assert lineage in str(raised.value)


def test_every_gtdb_lineage_miint_cant_read_is_counted_and_named(con, tmp_path):
    """Every unreadable lineage is found before the build stops, so a release with
    several is fixed in one pass: the error counts them and names their accessions,
    with miint's reason for the first."""
    bacteria = (
        ("GB_GCA_000000009.1", "d__Bacteria;p__p__Bacillota"),
        ("GB_GCA_000000010.1", "d__Bacteria;;c__Bacilli"),
    )
    with pytest.raises(ValueError, match=r"GTDB \(.*\): 2 ") as raised:
        load_gtdb(con, gtdb_files(tmp_path, bacteria=bacteria))
    for part in ("GB_GCA_000000009.1", "GB_GCA_000000010.1", "p__p__Bacillota"):
        assert part in str(raised.value)


def test_other_errors_reading_gtdb_are_not_called_unreadable_lineages(
    con, tmp_path, monkeypatch
):
    """Only a lineage miint can't read is reported as one. Any other failure while
    GTDB's lineages are parsed, running out of memory or an interrupt, is raised as
    it is, so it isn't mistaken for a problem in GTDB's data."""

    def out_of_memory(*args, **kwargs):
        raise duckdb.OutOfMemoryException("out of memory")

    monkeypatch.setattr(miintax.sources, "parse_gtdb_lineages", out_of_memory)
    with pytest.raises(duckdb.OutOfMemoryException):
        load_gtdb(con, gtdb_files(tmp_path))


def test_a_gtdb_name_miint_cant_split_raises_naming_it(con, tmp_path):
    """GTDB defines the label rules miint's gtdb_label applies, so a GTDB name it
    can't split into a base and a suffix means a reading problem, not a name to drop:
    the build stops, naming the accession and the name. (LTP's names that miint can't
    split are left out, as pltax left them.)"""
    lineage = (
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;"
        "g__Foo_A_;s__Foo_A_ bar"
    )
    bacteria = (("GB_GCA_000000009.1", lineage),)
    with pytest.raises(ValueError, match="GTDB") as raised:
        load_gtdb(con, gtdb_files(tmp_path, bacteria=bacteria))
    for part in ("GB_GCA_000000009.1", "Foo_A_"):
        assert part in str(raised.value)


def test_gtdb_keeps_each_genomes_ncbi_species_and_type_designation(con, tmp_path):
    """A genome's NCBI species taxid and its type designation link LTP records to their
    type strains, so both are kept, the taxid as an integer like ncbi_names'."""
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
    load_gtdb(con, [str(bac120)])
    kept = "ncbi_species_taxid, gtdb_type_designation_ncbi_taxa"
    assert rows(con, f"SELECT id, {kept} FROM gtdb_lineage") == [
        ("G000000004", 1423, "type strain of species"),
    ]
    assert rows(con, f"SELECT accession, {kept} FROM gtdb_raw") == [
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
    """RS_ and GB_ versions of one assembly share a G-id. pltax kept both rows and
    wrote two primary lines for one tree tip. The load fails instead, naming the
    ids."""
    metadata = gtdb_files(
        tmp_path, bacteria=(("GB_GCA_000000002.1", BAC), ("foo", BAC))
    )
    with pytest.raises(ValueError, match="gtdb_lineage: duplicate ids: G000000002"):
        load_gtdb(con, metadata)


def test_a_duplicate_id_raises_even_when_one_copy_has_only_a_domain(con, tmp_path):
    """Two records for one assembly are an error in the input whatever they hold, so
    the check sees every record, before those with only a domain are left out."""
    metadata = gtdb_files(tmp_path, bacteria=(("GB_GCA_000000002.1", "d__Bacteria"),))
    with pytest.raises(ValueError, match="gtdb_lineage: duplicate ids: G000000002"):
        load_gtdb(con, metadata)


def test_rows_without_an_id_are_kept_and_logged(con, tmp_path, caplog):
    """An accession without nine digits has no G-id, so it can't be a tree tip, but
    its lineage still counts when LTP records are matched by name, as in pltax."""
    metadata = gtdb_files(tmp_path, bacteria=(("foo", BAC),))
    caplog.set_level(logging.WARNING, logger="miintax")
    load_gtdb(con, metadata)
    ids = [row[0] for row in rows(con, "SELECT id FROM gtdb_lineage")]
    assert ids.count(None) == 1
    assert "have no id" in caplog.text


INPUTS = "SELECT role, source, release, path, bytes, sha256 FROM build_inputs"


def test_load_gtdb_records_each_metadata_file_it_reads(con, tmp_path):
    """build_inputs names each GTDB metadata file read, with its SHA-256, for the
    ledger. Given files are recorded as given."""
    metadata = gtdb_files(tmp_path)
    load_gtdb(con, metadata)
    assert sorted(rows(con, INPUTS)) == sorted(
        recorded("GTDB metadata", path, path) for path in metadata
    )


def test_a_gtdb_directory_is_the_metadata_files_miint_reads_from_it(con, tmp_path):
    """A directory given as GTDB's metadata is recorded as the metadata files miint
    reads from it, each with the directory as its source: not the qc_failed file or
    the checksums GTDB ships beside them, which aren't read."""
    directory = tmp_path / "gtdb"
    directory.mkdir()
    gtdb_files(directory)
    (directory / "SHA256SUMS").write_text("not read\n")
    load_gtdb(con, [str(directory)])
    assert sorted(rows(con, INPUTS)) == [
        recorded("GTDB metadata", directory, directory / name)
        for name in ("ar53_metadata_r232.tsv.gz", "bac120_metadata_r232.tsv.gz")
    ]


def test_a_gtdb_source_that_gives_no_genome_raises(con, tmp_path):
    """GTDB's metadata files are never empty, so a source that gives no genome was
    misread or isn't GTDB's. When miint read another file than the one named, the
    build went on without a single GTDB genome and wrote a ledger of LTP records. The
    build fails, naming the source, even beside another that gives genomes."""
    full = write_metadata(
        tmp_path / "bac120_metadata_r232.tsv", [("RS_GCF_000000001.1", BAC)]
    )
    empty = write_metadata(tmp_path / "ar53_metadata_r232.tsv", [])
    with pytest.raises(ValueError, match="gave no genome") as error:
        load_gtdb(con, [str(full), str(empty)])
    message = str(error.value)
    assert str(empty) in message
    assert str(full) not in message


def test_a_gtdb_directory_without_a_metadata_file_named_raises(
    con, tmp_path, monkeypatch
):
    """miintax names the metadata files in a GTDB directory by miint's rule, which it
    copies, since miint doesn't say which files it read. Should the copy fall behind,
    so that miint reads a directory in which miintax names no file, the build fails,
    naming the directory, rather than record no GTDB input. miint's read is stubbed
    here: today it would refuse such a directory itself."""
    directory = tmp_path / "gtdb"
    directory.mkdir()
    (directory / "bac120_metadata.tsv").write_text("")
    monkeypatch.setattr(miintax.sources, "_load_gtdb", lambda con, inputs, what: None)
    with pytest.raises(ValueError) as error:
        load_gtdb(con, [str(directory)])
    assert str(directory) in str(error.value)


# --- LTP -------------------------------------------------------------------------------

LTP_LINEAGE = "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Bacillus"


def ltp_lineages(con, tmp_path, *records):
    """Load LTP records from a csv and return {id: normalized lineage string}."""
    load_ltp(con, write_ltp(tmp_path / "ltp.csv", records))
    return dict(rows(con, "SELECT id, lineage FROM ltp_lineage"))


def test_load_ltp_records_the_file_it_reads(con, tmp_path):
    """build_inputs names LTP's csv, with its SHA-256, for the ledger."""
    path = write_ltp(tmp_path / "ltp.csv", [("A1", "Bacillus subtilis", LTP_LINEAGE)])
    load_ltp(con, path)
    assert rows(con, INPUTS) == [recorded("LTP", path, path)]


def test_every_rank_of_an_ltp_lineage_is_trimmed(con, tmp_path):
    """18 LTP 10_2024 lineages start with ' Bacteria', and MK554532's genus ends in a
    space. Every rank is trimmed, so the lineage string holds the labels the parser
    reads. pltax removed only the first ' Bacteria'."""
    got = ltp_lineages(
        con, tmp_path, ("A1", "Bacillus subtilis", " Bacteria;Bacillota; Bacteria")
    )
    assert got["A1"] == "Bacteria;Bacillota;Bacteria;Bacillus subtilis"


@pytest.mark.parametrize(
    "species, expected",
    [
        ("Oxalobacter paraformigenes\u00a0", "Oxalobacter paraformigenes"),
        ("Croceivirga litoralis ", "Croceivirga litoralis"),
        (
            "Bifidobacterium longum\u00c2\u00a0subsp.\u00c2\u00a0Iuvenis",
            "Bifidobacterium longum subsp. Iuvenis",
        ),
        ("Bacillus\u00a0subtilis", "Bacillus subtilis"),
        ("Bacillus \u00c2bc", "Bacillus \u00c2bc"),
    ],
    ids=["trailing nbsp", "trailing space", "mis-decoded nbsp", "inner nbsp", "letter"],
)
def test_ltp_species_whitespace_is_normalized(con, tmp_path, species, expected):
    """60 LTP 10_2024 species hold a non-breaking space: 58 at the end, and 2 inside a
    subspecies name as UTF-8's bytes read as cp1252, 'Â' and a non-breaking space,
    which nulled the species (OP696622). Each becomes a space, and the species is
    trimmed. An 'Â' before anything else is a letter, and stays."""
    got = ltp_lineages(con, tmp_path, ("A1", species, LTP_LINEAGE))
    assert got["A1"] == f"{LTP_LINEAGE};{expected}"


def test_a_mis_decoded_space_no_longer_nulls_a_subspecies(con, tmp_path):
    """OP696622's subspecies name parses once its mis-decoded spaces are spaces."""
    ltp_lineages(
        con,
        tmp_path,
        (
            "OP696622",
            "Bifidobacterium longum\u00c2\u00a0subsp.\u00c2\u00a0Iuvenis",
            "Bacteria;Actinomycetota;Actinomycetes;Bifidobacteriales;"
            "Bifidobacteriaceae;Bifidobacterium",
        ),
    )
    [lin] = [row[0] for row in rows(con, f"SELECT {to_pltax('lin')} FROM ltp_lineage")]
    assert (lin["genus"], lin["species"]) == (
        "Bifidobacterium",
        "longum subsp. Iuvenis",
    )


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


def test_kf303137_keeps_its_species(con, tmp_path):
    """An earlier LTP release left KF303137's lineage without its genus, and pltax
    replaced the whole lineage after appending the species, which deleted the species.
    LTP 10_2024 has the genus, so nothing replaces it, and the species stays."""
    got = ltp_lineages(
        con,
        tmp_path,
        (
            "KF303137",
            "Aestuariibaculum suncheonense",
            "Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae;"
            "Aestuariibaculum",
        ),
    )
    assert got["KF303137"] == (
        "Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae;"
        "Aestuariibaculum;Aestuariibaculum suncheonense"
    )
    [lin] = [row[0] for row in rows(con, f"SELECT {to_pltax('lin')} FROM ltp_lineage")]
    assert lin["genus"] == "Aestuariibaculum"
    assert lin["species"] == "suncheonense"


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
    """ltp_raw holds the file as read; ltp_lineage the normalized string and its
    struct."""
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
    with connect() as a, connect() as b:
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


def test_ncbis_current_taxdump_is_on_ncbis_ftp_server():
    """With no taxdump, miintax downloads NCBI's current dump from NCBI's own server.
    The tests point load_ncbi at a local file instead."""
    assert (
        miintax.sources.NCBI_TAXDUMP
        == "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
    )


def test_ncbi_names_query_needs_a_taxdump():
    """The NCBI names are always read from a file miintax names, never from miint's
    own download, whose file miint doesn't expose: so the file read has a checksum."""
    with pytest.raises(TypeError):
        ncbi_names_query()


def write_taxdump_archive(path, species):
    """A taxdump .tar.gz at path, as NCBI serves it: names.dmp and nodes.dmp, holding
    the root and each (taxid, name) of species, a species."""
    directory = path.parent / f"{path.name}.files"
    directory.mkdir(exist_ok=True)
    node = ["", "0", "0", "11", "0", "0", "0", "0", "0", ""]
    write_dmp(
        directory / "nodes.dmp",
        [["1", "1", "no rank", *node]]
        + [[str(taxid), "1", "species", *node] for taxid, _ in species],
    )
    write_dmp(
        directory / "names.dmp",
        [["1", "root", "", "scientific name"]]
        + [[str(taxid), name, "", "scientific name"] for taxid, name in species],
    )
    with tarfile.open(path, "w:gz") as archive:
        for name in ("names.dmp", "nodes.dmp"):
            archive.add(directory / name, arcname=name)
    return path


@pytest.fixture
def today(monkeypatch):
    """Make the UTC date load_ncbi files NCBI's current dump under 2026-12-04, and
    return a function that sets it to another day of that month."""

    def set_day(day):
        monkeypatch.setattr(
            miintax.sources, "utc_today", lambda: datetime.date(2026, 12, day)
        )

    set_day(4)
    return set_day


def species_names(con):
    return rows(
        con,
        "SELECT taxid, name FROM ncbi_names WHERE rank = 'species' ORDER BY taxid",
    )


def test_without_a_taxdump_ncbis_current_dump_is_cached_under_the_days_date(
    tmp_path, today
):
    """With no taxdump, load_ncbi downloads NCBI's current dump, as served, into the
    cache as ncbi/taxdump-YYYY-MM-DD.tar.gz, the UTC date, and reads that file. So the
    build records it, with its checksum, like any other input: its source is NCBI's
    URL and its release the day it was downloaded."""
    served = write_taxdump_archive(tmp_path / "served.tar.gz", [(5, "Alpha beta")])
    cache = tmp_path / "cache"
    cached = cache / "ncbi" / "taxdump-2026-12-04.tar.gz"
    with connect() as con:
        load_ncbi(con, None, cache_dir=cache, url=str(served))
        assert cached.read_bytes() == served.read_bytes()
        assert species_names(con) == [(5, "Alpha beta")]
        got = rows(
            con, "SELECT role, source, release, path, bytes, sha256 FROM build_inputs"
        )
        assert got == [recorded("NCBI taxdump", served, cached, "2026-12-04")]


def test_a_days_dump_is_downloaded_once(tmp_path, today):
    """A dump already cached that day is reused: a second build the same day reads the
    same names, though NCBI's dump has changed since. The next day's build downloads
    the new dump into a file of its own, and the first day's is kept."""
    served = write_taxdump_archive(tmp_path / "served.tar.gz", [(5, "Alpha beta")])
    cache = tmp_path / "cache"
    with connect() as con:
        load_ncbi(con, None, cache_dir=cache, url=str(served))
    write_taxdump_archive(served, [(6, "Gamma delta")])
    with connect() as con:
        load_ncbi(con, None, cache_dir=cache, url=str(served))
        assert species_names(con) == [(5, "Alpha beta")]
    today(5)
    with connect() as con:
        load_ncbi(con, None, cache_dir=cache, url=str(served))
        assert species_names(con) == [(6, "Gamma delta")]
    assert sorted(path.name for path in (cache / "ncbi").iterdir()) == [
        "taxdump-2026-12-04.tar.gz",
        "taxdump-2026-12-05.tar.gz",
    ]


def test_a_failed_download_of_ncbis_dump_leaves_nothing_in_the_cache(
    con, tmp_path, today
):
    """A download that fails says which URL failed, and leaves no file that a later
    build that day would trust."""
    gone = tmp_path / "gone.tar.gz"
    cache = tmp_path / "cache"
    with pytest.raises(ValueError, match="gone.tar.gz"):
        load_ncbi(con, None, cache_dir=cache, url=str(gone))
    assert not list(cache.glob("ncbi/*"))


def test_ncbi_names_query_with_a_taxdump():
    """A given taxdump (archive or directory) is passed to both readers."""
    query = ncbi_names_query("/x/taxdump.tar.gz")
    assert "read_ncbi_taxdump_names('/x/taxdump.tar.gz')" in query
    assert "read_ncbi_taxdump('/x/taxdump.tar.gz')" in query


def test_load_ncbi_reads_every_name_with_its_rank(con, tmp_path):
    """The synonym pass looks up every name class (synonyms included) by rank, as
    pltax's names-joined-to-nodes table did. Taxdumps before 2025 call the domain rank
    'superkingdom', and later ones 'domain'; both read as 'domain', so a domain can
    match through a synonym with either."""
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
        (2, "Bacteria", "scientific name", "domain"),
        (1224, "Proteobacteria", "synonym", "phylum"),
        (1224, "Pseudomonadota", "scientific name", "phylum"),
    ]
