"""The ledger: one row per record a build read, every LTP record and every GTDB genome,
with its lineage in the output files and what was decided about it and why, in
sentences, with the evidence and the exact accessions. It is written beside the two
files, gzipped, as <prefix>.ledger.tsv.gz, and only with them. Its header block says
what the file is, where every input came from with its checksum, the checksums of the
files written with it and what each column and code means, so it can be shared and
read alone.

The tests run three small builds from input files, since the ledger reads build()'s own
tables: the names build (name matches, the genus check, a correction, a followed name,
an unassigned record, records off the tree), the split build (a placement, a synonym
the tree chooses, the consensus parent) and the type-strain build (type strains used,
named deeper and contradicted, and a secondary line's species named from GTDB, from
NCBI, or not at all). Each build is run once, for the tests of its module."""

import gzip
import hashlib
import os
import re

import pytest
from input_files import (
    genome,
    write_build_inputs,
    write_conflict_inputs,
    write_inputs,
)

from miintax.db import connect
from miintax.ledger import write_ledger
from miintax.output import write_outputs
from miintax.pipeline import build

# The ledger's columns, in order.
COLUMNS = [
    "id",
    "source",
    "accession",
    "name",
    "input_lineage",
    "in_tree",
    "primary",
    "secondary",
    "method",
    "rank",
    "n_alternatives",
    "decision",
    "correction",
    "name_forms",
    "ncbi_taxa",
    "type_genomes",
    "type_strain",
    "name_match",
    "nearest_genome",
    "placement",
    "checks",
    "consensus",
    "secondary_name",
    "used_by",
]

# Every value of the coded columns, which the header block explains.
CODES = {
    ("source", "LTP"),
    ("source", "GTDB"),
    ("source", "tree"),
    ("in_tree", "yes"),
    ("in_tree", "no"),
    ("method", "type_strain"),
    ("method", "exact"),
    ("method", "ncbi_synonym"),
    ("method", "phylogenetic"),
    ("method", "consensus"),
    ("method", "override"),
    ("type_strain", "used"),
    ("type_strain", "name_deeper"),
    ("type_strain", "contradicted"),
    ("type_strain", "no_shared_rank"),
    ("checks", "agrees"),
    ("checks", "chosen"),
    ("checks", "cut"),
    ("checks", "tied"),
    ("checks", "no genus"),
    ("checks", "no species"),
    ("consensus", "extended"),
    ("consensus", "replaced"),
    ("consensus", "placement kept"),
    ("consensus", "cut kept"),
    ("secondary_name", "LTP"),
    ("secondary_name", "GTDB"),
    ("secondary_name", "NCBI"),
    ("secondary_name", "none"),
}

TYPE = "type strain of species"


def acc(n):
    """GTDB's accession of genome n."""
    return genome(n)[0]


def gid(n):
    """The tree's id of genome n."""
    return genome(n)[1]


# --- the names build -------------------------------------------------------------------

FAM = "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae"
FAM_GG2 = "d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae"
# AB000001 is Bacillus subtilis, which GTDB has. AB000002 and AB000003 are species GTDB
# lacks, so they match at genus; AB000002's nearest genome is in Bacillus, AB000003's in
# Priestia. AB000004 is an archaeon, and GTDB here has none. AB000005 isn't in the tree.
# AB000006 misspells Bacillus subtilis, which a correction fixes. AB000007 is filed under
# Bacillus but written Priestia flexa, NCBI's scientific name. G000000004 isn't in the
# tree, and G000000005 has only a domain.
NAMES = {
    "gtdb": [
        (1, f"{FAM};Bacillus;Bacillus subtilis", None, None),
        (2, f"{FAM};Bacillus;Bacillus cereus", None, None),
        (3, f"{FAM};Priestia;Priestia megaterium", None, None),
        (
            4,
            "Bacteria;Bacillota;Bacilli;Caryophanales;Planococcaceae;Planococcus;"
            "Planococcus citreus",
            None,
            None,
        ),
        (5, "Bacteria", None, None),
        (
            6,
            "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;"
            "Enterobacteriaceae;Escherichia;Escherichia coli",
            None,
            None,
        ),
        (7, f"{FAM};Priestia;Priestia flexa", None, None),
    ],
    "ltp": [
        ("AB000001", "Bacillus subtilis", f"{FAM};Bacillus"),
        ("AB000002", "Bacillus novus", f"{FAM};Bacillus"),
        ("AB000003", "Bacillus rarus", f"{FAM};Bacillus"),
        (
            "AB000004",
            "Methanobrevibacter smithii",
            "Archaea;Methanobacteriota;Methanobacteria;Methanobacteriales;"
            "Methanobacteriaceae;Methanobrevibacter",
        ),
        ("AB000005", "Priestia aryabhattai", f"{FAM};Priestia"),
        ("AB000006", "Bacillus subtilus", f"{FAM};Bacillus"),
        ("AB000007", "Priestia flexa", f"{FAM};Bacillus"),
    ],
    "ncbi": [
        (1423, "Bacillus subtilis", "scientific name", "species"),
        (86664, "Priestia flexa", "scientific name", "species"),
        (86664, "Bacillus flexus", "synonym", "species"),
    ],
    "newick": (
        f"((AB000001:0.1,AB000006:0.1,{gid(1)}:0.1):0.1,(AB000002:0.1,{gid(2)}:0.1):0.1,"
        f"(AB000003:0.1,{gid(3)}:0.1):0.1,(AB000007:0.1,{gid(7)}:0.1):0.1,"
        f"(AB000004:0.1,{gid(6)}:0.1):0.1,{gid(5)}:0.5)root;"
    ),
    "corrections": [
        {
            "accession": "AB000006",
            "kind": "spelling",
            "original": "Bacillus subtilus",
            "corrected": "Bacillus subtilis",
            "ncbi_taxid": 1423,
            "evidence": "a misspelt epithet",
        }
    ],
}

# --- the split build -------------------------------------------------------------------

CLO = "Bacteria;Bacillota;Clostridia"
LAC = "Bacteria;Bacillota;Bacilli;Lactobacillales;Lactobacillaceae"
# GTDB splits Clostridium alpha in two, and Ruminococcus in two, both pieces in
# Ruminococcaceae. NCBI gives Lactobacillus the other name Lacticaseibacillus, a genus
# GTDB has. AB000021's nearest genome carries Clostridium alpha_A; AB000022, also
# Clostridium alpha, isn't in the tree. AB000031's species
# isn't in GTDB, and its nearest genome is in Lacticaseibacillus. AB000041, AB000042 and
# AB000043 are filed under Ruminococcus, and their nearest genomes are in other genera:
# AB000041's family isn't in GTDB, AB000042's is Oscillospiraceae, and AB000043 is
# written Faecalibacterium novum, a genus GTDB has in Lachnospiraceae.
SPLIT = {
    "gtdb": [
        (
            21,
            f"{CLO};Eubacteriales;Clostridiaceae;Clostridium;Clostridium alpha_A",
            None,
            None,
        ),
        (
            22,
            f"{CLO};Eubacteriales;Clostridiaceae;Clostridium;Clostridium alpha_B",
            None,
            None,
        ),
        (31, f"{LAC};Lactobacillus;Lactobacillus delbrueckii", None, None),
        (32, f"{LAC};Lacticaseibacillus;Lacticaseibacillus casei", None, None),
        (
            41,
            f"{CLO};Oscillospirales;Ruminococcaceae;Ruminococcus_A;Ruminococcus_A albus",
            None,
            None,
        ),
        (
            42,
            f"{CLO};Oscillospirales;Ruminococcaceae;Ruminococcus_B;"
            "Ruminococcus_B flavefaciens",
            None,
            None,
        ),
        (
            43,
            f"{CLO};Oscillospirales;Oscillospiraceae;Oscillibacter;"
            "Oscillibacter valericigenes",
            None,
            None,
        ),
        (
            44,
            f"{CLO};Lachnospirales;Lachnospiraceae;Faecalibacterium;"
            "Faecalibacterium prausnitzii",
            None,
            None,
        ),
        (45, f"{CLO};Lachnospirales;Lachnospiraceae;Blautia;Blautia obeum", None, None),
    ],
    "ltp": [
        (
            "AB000021",
            "Clostridium alpha",
            f"{CLO};Eubacteriales;Clostridiaceae;Clostridium",
        ),
        (
            "AB000022",
            "Clostridium alpha",
            f"{CLO};Eubacteriales;Clostridiaceae;Clostridium",
        ),
        ("AB000031", "Lactobacillus novus", f"{LAC};Lactobacillus"),
        (
            "AB000041",
            "Ruminococcus novus",
            f"{CLO};Oscillospirales;Fakeaceae;Ruminococcus",
        ),
        (
            "AB000042",
            "Ruminococcus alter",
            f"{CLO};Oscillospirales;Oscillospiraceae;Ruminococcus",
        ),
        (
            "AB000043",
            "Faecalibacterium novum",
            f"{CLO};Oscillospirales;Fakeaceae;Ruminococcus",
        ),
    ],
    "ncbi": [
        (1578, "Lactobacillus", "scientific name", "genus"),
        (1578, "Lacticaseibacillus", "synonym", "genus"),
    ],
    "newick": (
        f"((AB000021:0.1,{gid(21)}:0.1):0.1,{gid(22)}:0.3,"
        f"(AB000031:0.1,{gid(32)}:0.1):0.1,{gid(31)}:0.3,"
        f"(AB000041:0.1,AB000042:0.1,{gid(43)}:0.1):0.1,"
        f"({gid(41)}:0.1,{gid(42)}:0.1):0.2,"
        f"(AB000043:0.1,{gid(45)}:0.1):0.1,{gid(44)}:0.3)root;"
    ),
}

# --- the type-strain build -------------------------------------------------------------

ACT = "Bacteria;Actinomycetota;Actinomycetes"
THERMO = f"{ACT};Streptosporangiales;Thermomonosporaceae"
MICRO = f"{ACT};Micromonosporales;Micromonosporaceae"
KRIB = f"{ACT};Propionibacteriales;Kribbellaceae"
STREP = f"{ACT};Streptomycetales;Streptomycetaceae"
MYCO = f"{ACT};Mycobacteriales;Mycobacteriaceae"
# Each record's name is NCBI's scientific name for a taxid of its own, and each has type
# genomes in GTDB. AB000051's, AB000061's and AB000071's are two species of a genus
# other than LTP's, where GTDB also names Spirillospora nova and NCBI gives AB000061 the
# other name Plantactinospora nova. AB000081's two type genomes are two species of its
# own genus, one of them its own. AB000091's one type genome is in another phylum, and
# its nearest genome in its own genus.
TYPES = {
    "gtdb": [
        (51, f"{THERMO};Spirillospora;Spirillospora alba", 5101, TYPE),
        (52, f"{THERMO};Spirillospora;Spirillospora rubra", 5101, TYPE),
        (53, f"{THERMO};Spirillospora;Spirillospora nova", None, None),
        (61, f"{MICRO};Plantactinospora;Plantactinospora alba", 6101, TYPE),
        (62, f"{MICRO};Plantactinospora;Plantactinospora rubra", 6101, TYPE),
        (71, f"{KRIB};Tamaricihabitans;Tamaricihabitans alba", 7101, TYPE),
        (72, f"{KRIB};Tamaricihabitans;Tamaricihabitans rubra", 7101, TYPE),
        (81, f"{STREP};Streptomyces;Streptomyces griseus", 8101, TYPE),
        (82, f"{STREP};Streptomyces;Streptomyces albus", 8101, TYPE),
        (91, f"{MYCO};Mycobacterium;Mycobacterium bovis", None, None),
        (
            92,
            "Bacteria;Bacillota;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;"
            "Streptococcus mutans",
            9101,
            TYPE,
        ),
    ],
    "ltp": [
        ("AB000051", "Actinomadura nova", f"{THERMO};Actinomadura"),
        ("AB000061", "Micromonospora nova", f"{MICRO};Micromonospora"),
        ("AB000071", "Kribbella nova", f"{KRIB};Kribbella"),
        ("AB000081", "Streptomyces griseus", f"{STREP};Streptomyces"),
        ("AB000091", "Mycobacterium tuberculosis", f"{MYCO};Mycobacterium"),
    ],
    "ncbi": [
        (5101, "Actinomadura nova", "scientific name", "species"),
        (6101, "Micromonospora nova", "scientific name", "species"),
        (6101, "Plantactinospora nova", "synonym", "species"),
        (7101, "Kribbella nova", "scientific name", "species"),
        (8101, "Streptomyces griseus", "scientific name", "species"),
        (9101, "Mycobacterium tuberculosis", "scientific name", "species"),
    ],
    "newick": (
        f"((AB000051:0.1,{gid(51)}:0.1):0.1,({gid(52)}:0.1,{gid(53)}:0.1):0.2,"
        f"(AB000061:0.1,{gid(61)}:0.1):0.1,{gid(62)}:0.3,"
        f"(AB000071:0.1,{gid(71)}:0.1):0.1,{gid(72)}:0.3,"
        f"(AB000081:0.1,{gid(81)}:0.1):0.1,{gid(82)}:0.3,"
        f"(AB000091:0.1,{gid(91)}:0.1):0.1,{gid(92)}:0.5)root;"
    ),
}


# --- helpers ---------------------------------------------------------------------------


def _built(tmp_path_factory, name, spec):
    """A connection after a build of spec's inputs, written into a directory of their
    own, and those inputs, as build()'s keyword arguments."""
    directory = tmp_path_factory.mktemp(name)
    inputs = write_inputs(directory, **spec)
    con = connect()
    build(con, **inputs)
    return con, inputs, directory


@pytest.fixture(scope="module")
def names(tmp_path_factory):
    con, inputs, directory = _built(tmp_path_factory, "names", NAMES)
    with con:
        yield con, inputs, directory


@pytest.fixture(scope="module")
def split(tmp_path_factory):
    con, _, _ = _built(tmp_path_factory, "split", SPLIT)
    with con:
        yield con


@pytest.fixture(scope="module")
def types(tmp_path_factory):
    con, _, _ = _built(tmp_path_factory, "types", TYPES)
    with con:
        yield con


@pytest.fixture(scope="module")
def names_ledger(names):
    """The names build's outputs written, with its ledger, as out.*: the connection,
    the inputs, the prefix, and the ledger file read back (see read_ledger)."""
    con, inputs, directory = names
    prefix = str(directory / "out")
    write_outputs(con, prefix)
    write_ledger(con, prefix)
    return con, inputs, prefix, read_ledger(f"{prefix}.ledger.tsv.gz")


def read_ledger(path):
    """(header block lines, header row, rows) of the ledger file at path: the lines
    starting with '# ', the column names, and each row as a dict, an empty field as
    None."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        lines = f.read().split("\n")
    assert lines[-1] == "", "the file ends with a line break"
    lines = lines[:-1]
    header = [line for line in lines if line.startswith("# ")]
    body = lines[len(header) :]
    assert all(not line.startswith("#") for line in body), "the header block is first"
    columns = body[0].split("\t")
    rows = [
        dict(zip(columns, [v or None for v in line.split("\t")], strict=True))
        for line in body[1:]
    ]
    return header, columns, rows


def row(con, id):
    """The ledger table's row for id, as a dict of its columns."""
    cursor = con.execute("SELECT * FROM ledger WHERE id = ?", [id])
    names = [d[0] for d in cursor.description]
    found = cursor.fetchall()
    assert len(found) == 1, f"{id} has {len(found)} rows"
    return dict(zip(names, found[0], strict=True))


def ltp(**fields):
    """An LTP record's ledger row: fields, and every other column empty."""
    return (
        dict.fromkeys(COLUMNS) | {"source": "LTP", "accession": fields["id"]} | fields
    )


def gtdb(**fields):
    """A GTDB genome's ledger row: fields, and every other column empty."""
    return dict.fromkeys(COLUMNS) | {"source": "GTDB"} | fields


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def input_line(role, source, path):
    """The header block's line for an input read from a local file."""
    return (
        f"# input: {role}; source: {source}; path: {os.path.abspath(path)}; "
        f"bytes: {os.path.getsize(path)}; sha256: {sha256(path)}"
    )


def output_line(path):
    """The header block's line for an output file written with the ledger."""
    return (
        f"# output: {os.path.basename(path)}; bytes: {os.path.getsize(path)}; "
        f"sha256: {sha256(path)}"
    )


# --- every record, and the file --------------------------------------------------------


def test_every_record_has_one_row(names):
    """The ledger accounts for every record the build read, not only those it wrote:
    each LTP record and each GTDB genome, in the tree or not, a genome with only a
    domain included, LTP's records first and then GTDB's genomes, each in id order."""
    con, _, _ = names
    got = con.execute(
        "SELECT source, id FROM ledger ORDER BY source = 'GTDB', id"
    ).fetchall()
    assert got == [("LTP", f"AB00000{n}") for n in range(1, 8)] + [
        ("GTDB", gid(n)) for n in range(1, 8)
    ]


def test_the_ledger_has_its_columns_in_order(names_ledger):
    """The table and the file have the same columns, in the documented order, so the
    header block's descriptions and a reader's code can rely on them."""
    con, _, _, (_, columns, rows) = names_ledger
    names = [d[0] for d in con.execute("SELECT * FROM ledger LIMIT 0").description]
    assert names == COLUMNS
    assert columns == COLUMNS
    assert [r["id"] for r in rows] == [f"AB00000{n}" for n in range(1, 8)] + [
        gid(n) for n in range(1, 8)
    ]


def test_the_header_block_says_what_the_file_is(names_ledger):
    """The header block makes the file self-describing: what it is, the build and when
    it was written, the software, each input with its source and SHA-256, so the exact
    inputs can be fetched and checked, each output file written with it and its
    SHA-256, the invariants, and the rows. The checksums are those sha256sum gives."""
    con, inputs, prefix, (header, _, _) = names_ledger
    versions = dict(con.execute("SELECT item, version FROM build_info").fetchall())
    taxdump = inputs["taxdump"]
    expected = [
        "# miintax ledger: one row per LTP record and GTDB genome a build read, with "
        "its lineage in the build's output files and what was decided about it, and "
        "why.",
        f"# build: {prefix}",
        "WRITTEN",
        f"# software: miintax {versions['miintax']}; DuckDB {versions['duckdb']}; "
        f"miint {versions['miint']}",
        input_line(
            "GTDB metadata", inputs["gtdb_metadata"][0], inputs["gtdb_metadata"][0]
        ),
        input_line("LTP", inputs["ltp"], inputs["ltp"]),
        input_line("NCBI taxdump", taxdump, f"{taxdump}/names.dmp"),
        input_line("NCBI taxdump", taxdump, f"{taxdump}/nodes.dmp"),
        input_line("tree", inputs["tree"], inputs["tree"]),
        input_line(
            "LTP corrections", inputs["ltp_corrections"], inputs["ltp_corrections"]
        ),
        output_line(f"{prefix}.primary.tsv"),
        output_line(f"{prefix}.secondary.tsv"),
        "# invariants: all hold",
        "# invariant: I1 each label has one parent: holds",
        "# invariant: I2 each id appears once per file: holds",
        "# invariant: I3 every id is a tree tip: holds",
        "# invariant: I4 no gaps between ranks: holds",
        "# invariant: I6 every name is one tax2tree accepts: holds",
        "# rows: 14: 7 LTP records, then 7 GTDB genomes, each in id order",
        "# format: UTF-8, tab-separated, gzipped: these lines, each starting with "
        "'# ', then a header row, then one row per record.",
        "# fields: a field holding several values separates them with '; '; an empty "
        "field means the column doesn't apply to the record, as each column's line "
        "says.",
        "# reading: zcat FILE, or in DuckDB, read_csv(FILE, delim = '\\t', "
        "comment = '#', header = true), which reads in_tree as a BOOLEAN, yes as true, "
        "and n_alternatives as a BIGINT.",
    ]
    assert re.fullmatch(r"# written: \d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", header[2])
    assert header[: len(expected)] == expected[:2] + [header[2]] + expected[3:]


def test_the_header_block_describes_every_column_and_code(names_ledger):
    """After the build's description, the header block describes each column, in
    order, with what an empty field means in it, and then each value of the coded
    columns, so a reader needs nothing but the file."""
    _, _, _, (header, _, _) = names_ledger
    described = [line for line in header if line.startswith("# column ")]
    parsed = [
        re.fullmatch(r"# column ([a-z_]+): .+\. Empty: .+\.", d) for d in described
    ]
    assert all(parsed), [d for d, p in zip(described, parsed, strict=True) if not p]
    assert [p[1] for p in parsed] == COLUMNS
    values = [line for line in header if line.startswith("# value ")]
    parsed = [re.fullmatch(r"# value ([a-z_]+) = ([^:]+): .+\.", v) for v in values]
    assert all(parsed), [v for v, p in zip(values, parsed, strict=True) if not p]
    assert {(p[1], p[2]) for p in parsed} == CODES
    assert len(parsed) == len(CODES)
    # Then the columns, then the codes, and nothing after them.
    first = header.index(described[0])
    assert header[first:] == described + values


def test_the_file_reads_back_with_duckdb_row_for_row(names_ledger):
    """The file reads back with DuckDB's read_csv, as the header block says, row for
    row the build's ledger table, in file order: nothing is quoted, and an empty field
    reads as NULL. DuckDB types in_tree as a BOOLEAN and n_alternatives as a BIGINT, as
    the header says, and every other column as text."""
    con, _, prefix, _ = names_ledger
    reader = (
        f"read_csv('{prefix}.ledger.tsv.gz', delim = '\\t', comment = '#', "
        "header = true)"
    )
    types = dict(
        con.execute(
            f"SELECT column_name, column_type FROM (DESCRIBE FROM {reader})"
        ).fetchall()
    )
    assert types == dict.fromkeys(COLUMNS, "VARCHAR") | {
        "in_tree": "BOOLEAN",
        "n_alternatives": "BIGINT",
    }
    read = con.execute(f"SELECT * FROM {reader}").fetchall()
    table = con.execute(
        "SELECT * REPLACE (in_tree = 'yes' AS in_tree) FROM ledger "
        "ORDER BY source = 'GTDB', id"
    ).fetchall()
    assert read == table


def test_the_lineage_columns_are_the_files_lines(names_ledger):
    """The primary and secondary columns hold exactly the lines written to the two
    files, so the ledger explains the files tax2tree reads, line for line."""
    _, _, prefix, (_, _, rows) = names_ledger
    for name in ("primary", "secondary"):
        with open(f"{prefix}.{name}.tsv", encoding="utf-8") as f:
            lines = dict(line.rstrip("\n").split("\t") for line in f)
        assert {r["id"]: r[name] for r in rows if r[name] is not None} == lines


@pytest.fixture
def tiny(con, tmp_path):
    """A connection after the tiny build, and the prefix to write its outputs to."""
    build(con, **write_build_inputs(tmp_path))
    return con, str(tmp_path / "out")


@pytest.mark.parametrize("character", ["\t", "\n", "\r", "#", '"'])
def test_a_field_the_reader_would_misread_fails_the_write(tiny, character):
    """A tab or a line break would split a row, and DuckDB's reader, as the header
    block gives it, ends a row at '#' and reads '"' as a quote. A field holding one
    fails the write, naming the record, and no ledger is written."""
    con, prefix = tiny
    con.execute(
        "UPDATE ledger SET decision = decision || ? WHERE id = 'AB000002'", [character]
    )
    write_outputs(con, prefix)
    with pytest.raises(ValueError, match="AB000002"):
        write_ledger(con, prefix)
    assert not os.path.exists(f"{prefix}.ledger.tsv.gz")


def test_the_ledger_is_written_only_with_the_two_files(tiny):
    """The ledger records the checksums of the files written with it, so without them
    it fails, naming the missing file, and writes nothing."""
    con, prefix = tiny
    with pytest.raises(ValueError, match=r"out\.primary\.tsv"):
        write_ledger(con, prefix)
    assert not os.path.exists(f"{prefix}.ledger.tsv.gz")


def test_a_prefix_with_glob_characters_records_its_own_files(tiny, tmp_path):
    """DuckDB's readers take a glob, so a checksum of 'out[1].primary.tsv' would read
    'out1.primary.tsv' where one exists. The ledger records the checksums of the files
    written with it, whatever characters the prefix holds."""
    con, _ = tiny
    for name in ("primary", "secondary"):
        (tmp_path / f"out1.{name}.tsv").write_text("decoy\n")
    prefix = str(tmp_path / "out[1]")
    write_outputs(con, prefix)
    write_ledger(con, prefix)
    header, _, _ = read_ledger(f"{prefix}.ledger.tsv.gz")
    assert [line for line in header if line.startswith("# output:")] == [
        output_line(f"{prefix}.primary.tsv"),
        output_line(f"{prefix}.secondary.tsv"),
    ]


def test_a_ledger_written_with_violations_says_so(con, tmp_path):
    """Files written with allow_violations are for measuring a build, never for a
    release: their ledger says so, and names each invariant violated and by how much,
    so a shared ledger can't pass for a release's."""
    build(con, **write_conflict_inputs(tmp_path))
    prefix = str(tmp_path / "out")
    write_outputs(con, prefix, allow_violations=True)
    write_ledger(con, prefix)
    header, _, _ = read_ledger(f"{prefix}.ledger.tsv.gz")
    assert [line for line in header if line.startswith("# invariant")] == [
        "# invariants: violated; the output files were written with "
        "--allow-violations, for measuring a build, never for a release",
        "# invariant: I1 each label has one parent: violated by 1 label (genus 1)",
        "# invariant: I2 each id appears once per file: holds",
        "# invariant: I3 every id is a tree tip: holds",
        "# invariant: I4 no gaps between ranks: holds",
        "# invariant: I6 every name is one tax2tree accepts: holds",
    ]


# --- the names build's records ---------------------------------------------------------


def test_an_exact_species(names):
    """A record whose species GTDB has takes GTDB's lineage for it: the decision says
    so, and the row gives the match, its NCBI taxon and its nearest genome."""
    con, _, _ = names
    assert row(con, "AB000001") == ltp(
        id="AB000001",
        name="Bacillus subtilis",
        input_lineage=f"{FAM};Bacillus",
        in_tree="yes",
        primary=f"{FAM_GG2}; g__Bacillus; s__Bacillus subtilis",
        method="exact",
        rank="species",
        n_alternatives=1,
        decision=(
            "Its species, Bacillus subtilis, is in GTDB. "
            "Written to the primary file to species."
        ),
        ncbi_taxa="1423 Bacillus subtilis (scientific name)",
        name_match="exact species: Bacillus subtilis",
        nearest_genome=f"{acc(1)}, g__Bacillus, s__Bacillus subtilis, distance 0.2",
    )


def test_a_genus_fallback_the_tree_agrees_with(names):
    """A record whose species GTDB lacks matches at genus, and its nearest genome is in
    that genus, so the genus stands; its secondary line completes it with LTP's
    species."""
    con, _, _ = names
    assert row(con, "AB000002") == ltp(
        id="AB000002",
        name="Bacillus novus",
        input_lineage=f"{FAM};Bacillus",
        in_tree="yes",
        primary=f"{FAM_GG2}; g__Bacillus; s__",
        secondary=f"{FAM_GG2}; g__Bacillus; s__Bacillus novus",
        method="exact",
        rank="genus",
        n_alternatives=1,
        decision=(
            "Its species isn't in GTDB; its genus, Bacillus, is. "
            f"Its nearest genome, {acc(2)}, is in Bacillus too. "
            "Written to the primary file to genus; its secondary line completes it "
            "from LTP, with LTP's species."
        ),
        name_match="exact genus: Bacillus",
        nearest_genome=f"{acc(2)}, g__Bacillus, s__Bacillus cereus, distance 0.2",
        checks="genus Bacillus: agrees, kept to genus",
        secondary_name="LTP: Bacillus novus",
    )


def test_a_genus_fallback_the_tree_cuts(names):
    """A record matched at genus whose nearest genome is in another genus keeps only
    the family they share, and the decision names the genome and its genus."""
    con, _, _ = names
    assert row(con, "AB000003") == ltp(
        id="AB000003",
        name="Bacillus rarus",
        input_lineage=f"{FAM};Bacillus",
        in_tree="yes",
        primary=f"{FAM_GG2}; g__; s__",
        secondary=f"{FAM_GG2}; g__Bacillus; s__Bacillus rarus",
        method="exact",
        rank="family",
        n_alternatives=1,
        decision=(
            "Its species isn't in GTDB; its genus, Bacillus, is. "
            f"Its nearest genome, {acc(3)}, is in Priestia, so it keeps only the "
            "family they share. "
            "Written to the primary file to family; its secondary line completes it "
            "from LTP, with LTP's species."
        ),
        name_match="exact genus: Bacillus",
        nearest_genome=f"{acc(3)}, g__Priestia, s__Priestia megaterium, distance 0.2",
        checks="genus Bacillus: cut, kept to family",
        secondary_name="LTP: Bacillus rarus",
    )


def test_an_unassigned_record(names):
    """A record nothing in GTDB matches has no lineage: its primary line has every
    rank empty, and its secondary line is LTP's own."""
    con, _, _ = names
    assert row(con, "AB000004") == ltp(
        id="AB000004",
        name="Methanobrevibacter smithii",
        input_lineage=(
            "Archaea;Methanobacteriota;Methanobacteria;Methanobacteriales;"
            "Methanobacteriaceae;Methanobrevibacter"
        ),
        in_tree="yes",
        primary="d__; p__; c__; o__; f__; g__; s__",
        secondary=(
            "d__Archaea; p__Methanobacteriota; c__Methanobacteria; "
            "o__Methanobacteriales; f__Methanobacteriaceae; g__Methanobrevibacter; "
            "s__Methanobrevibacter smithii"
        ),
        decision=(
            "Nothing in its lineage is in GTDB. "
            "Written to the primary file with every rank empty; its secondary line "
            "completes it from LTP, with LTP's species."
        ),
        nearest_genome=f"{acc(6)}, g__Escherichia, s__Escherichia coli, distance 0.2",
        secondary_name="LTP: Methanobrevibacter smithii",
    )


def test_a_record_off_the_tree(names):
    """A record that isn't a tip of the tree is matched, but written to neither file,
    and the ledger says why."""
    con, _, _ = names
    assert row(con, "AB000005") == ltp(
        id="AB000005",
        name="Priestia aryabhattai",
        input_lineage=f"{FAM};Priestia",
        in_tree="no",
        method="exact",
        rank="genus",
        n_alternatives=1,
        decision=(
            "Its species isn't in GTDB; its genus, Priestia, is. "
            "Not a tip of the tree, so not written."
        ),
        name_match="exact genus: Priestia",
    )


def test_a_correction(names):
    """A correction applied to LTP's record comes first, with its evidence: the name
    column keeps LTP's spelling, and the match is of the corrected one."""
    con, _, _ = names
    assert row(con, "AB000006") == ltp(
        id="AB000006",
        name="Bacillus subtilus",
        input_lineage=f"{FAM};Bacillus",
        in_tree="yes",
        primary=f"{FAM_GG2}; g__Bacillus; s__Bacillus subtilis",
        method="exact",
        rank="species",
        n_alternatives=1,
        decision=(
            "LTP's Bacillus subtilus is corrected to Bacillus subtilis. "
            "Its species, Bacillus subtilis, is in GTDB. "
            "Written to the primary file to species."
        ),
        correction="spelling: Bacillus subtilus → Bacillus subtilis (a misspelt epithet)",
        ncbi_taxa="1423 Bacillus subtilis (scientific name)",
        name_match="exact species: Bacillus subtilis",
        nearest_genome=f"{acc(1)}, g__Bacillus, s__Bacillus subtilis, distance 0.2",
    )


def test_a_followed_name(names):
    """A record LTP files under one genus and writes in another takes the written
    genus where that binomial is NCBI's scientific name; the row gives both forms of
    the name and NCBI's status of each."""
    con, _, _ = names
    assert row(con, "AB000007") == ltp(
        id="AB000007",
        name="Priestia flexa",
        input_lineage=f"{FAM};Bacillus",
        in_tree="yes",
        primary=f"{FAM_GG2}; g__Priestia; s__Priestia flexa",
        method="exact",
        rank="species",
        n_alternatives=1,
        decision=(
            "LTP files it under Bacillus; its name as written, Priestia flexa, is "
            "NCBI's scientific name, so it takes Priestia. "
            "Its species, Priestia flexa, is in GTDB. "
            "Written to the primary file to species."
        ),
        name_forms=(
            "written Priestia flexa (scientific name, current); "
            "lineage Bacillus flexa (unknown)"
        ),
        ncbi_taxa="86664 Priestia flexa (scientific name)",
        name_match="exact species: Priestia flexa",
        nearest_genome=f"{acc(7)}, g__Priestia, s__Priestia flexa, distance 0.2",
    )


def test_a_gtdb_genome_in_the_tree_used_by_records(names):
    """A GTDB genome in the tree is written with its own lineage, and the ledger names
    the LTP records it is the nearest genome of."""
    con, _, _ = names
    assert row(con, gid(1)) == gtdb(
        id=gid(1),
        accession=acc(1),
        name="Bacillus subtilis",
        input_lineage=(
            "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;"
            "g__Bacillus;s__Bacillus subtilis"
        ),
        in_tree="yes",
        primary=f"{FAM_GG2}; g__Bacillus; s__Bacillus subtilis",
        decision="A tip of the tree, written to the primary file with its GTDB lineage.",
        used_by="nearest genome of AB000001, AB000006",
    )


def test_a_gtdb_genome_off_the_tree(names):
    """A GTDB genome that isn't a tip of the tree is read, and counts in matching by
    name, but isn't written."""
    con, _, _ = names
    assert row(con, gid(4)) == gtdb(
        id=gid(4),
        accession=acc(4),
        name="Planococcus citreus",
        input_lineage=(
            "d__Bacteria;p__Bacillota;c__Bacilli;o__Caryophanales;f__Planococcaceae;"
            "g__Planococcus;s__Planococcus citreus"
        ),
        in_tree="no",
        decision="Not a tip of the tree, so not written.",
    )


def test_a_gtdb_genome_with_only_a_domain(names):
    """A GTDB genome with only a domain is left out of matching and of the files, even
    as a tip of the tree, and the ledger says why rather than leaving it out too."""
    con, _, _ = names
    assert row(con, gid(5)) == gtdb(
        id=gid(5),
        accession=acc(5),
        input_lineage="d__Bacteria;p__;c__;o__;f__;g__;s__",
        in_tree="yes",
        decision="GTDB gives it only a domain, so it is neither written nor searched.",
    )


# --- the split build's records ---------------------------------------------------------


def test_a_placement(split):
    """A record whose species GTDB splits is placed by the tree in the piece its
    nearest genome carries: the decision names the piece and the genome, and the
    placement column gives them."""
    assert row(split, "AB000021") == ltp(
        id="AB000021",
        name="Clostridium alpha",
        input_lineage=f"{CLO};Eubacteriales;Clostridiaceae;Clostridium",
        in_tree="yes",
        primary=(
            "d__Bacteria; p__Bacillota; c__Clostridia; o__Eubacteriales; "
            "f__Clostridiaceae; g__Clostridium; s__Clostridium alpha_A"
        ),
        method="phylogenetic",
        rank="species",
        n_alternatives=1,
        decision=(
            f"GTDB splits its species, Clostridium alpha; its nearest genome, {acc(21)}, "
            "is in the piece Clostridium alpha_A, so it takes that genome's lineage to "
            "species. Written to the primary file to species."
        ),
        name_match="exact genus: Clostridium",
        nearest_genome=(
            f"{acc(21)}, g__Clostridium, s__Clostridium alpha_A, distance 0.2"
        ),
        placement=f"species: Clostridium alpha_A, beside {acc(21)}",
    )


def test_a_split_rank_is_named_as_split(split):
    """A rank GTDB has only in pieces is said to be split, and named, not said to be
    missing from GTDB: off the tree, nothing places AB000022 in a piece of its species,
    so it keeps its genus."""
    got = row(split, "AB000022")
    assert got["decision"] == (
        "GTDB splits its species, Clostridium alpha; its genus, Clostridium, is in "
        "GTDB. Not a tip of the tree, so not written."
    )
    assert (got["method"], got["rank"]) == ("exact", "genus")


def test_a_synonym_the_tree_chooses(split):
    """A record matched at its own genus, whose nearest genome carries NCBI's other
    name for that genus, takes the other name. No species is published in that genus
    for it, so it has no secondary line, and the decision says so."""
    assert row(split, "AB000031") == ltp(
        id="AB000031",
        name="Lactobacillus novus",
        input_lineage=f"{LAC};Lactobacillus",
        in_tree="yes",
        primary=(
            "d__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; "
            "f__Lactobacillaceae; g__Lacticaseibacillus; s__"
        ),
        method="ncbi_synonym",
        rank="genus",
        n_alternatives=2,
        decision=(
            "Its species isn't in GTDB; its genus, Lactobacillus, is. "
            f"Its nearest genome, {acc(32)}, is in Lacticaseibacillus, NCBI's other "
            "name for its genus, so it takes Lacticaseibacillus. "
            "Written to the primary file to genus. "
            "No species is published for it in Lacticaseibacillus, so it has no "
            "secondary line."
        ),
        name_match="exact genus: Lactobacillus",
        nearest_genome=(
            f"{acc(32)}, g__Lacticaseibacillus, s__Lacticaseibacillus casei, "
            "distance 0.2"
        ),
        checks="genus Lactobacillus: chosen, kept to genus",
        secondary_name="none",
    )


RUMINO_GG2 = (
    "d__Bacteria; p__Bacillota; c__Clostridia; o__Oscillospirales; f__Ruminococcaceae"
)
OSCILLIBACTER = (
    f"{acc(43)}, g__Oscillibacter, s__Oscillibacter valericigenes, distance 0.2"
)


def test_the_consensus_parent_extending(split):
    """A record of a genus GTDB splits, left above genus, is extended to the ranks all
    the genus's genomes share where its lineage agrees with them. The match's sentence
    has said that GTDB splits its genus, so the consensus's doesn't say it again."""
    assert row(split, "AB000041") == ltp(
        id="AB000041",
        name="Ruminococcus novus",
        input_lineage=f"{CLO};Oscillospirales;Fakeaceae;Ruminococcus",
        in_tree="yes",
        primary=f"{RUMINO_GG2}; g__; s__",
        secondary=f"{RUMINO_GG2}; g__Ruminococcus; s__Ruminococcus novus",
        method="consensus",
        rank="family",
        n_alternatives=1,
        decision=(
            "GTDB splits its genus, Ruminococcus, and its species and family aren't in "
            "GTDB; its order, Oscillospirales, is. "
            "All the genomes of its genus are in the "
            "family Ruminococcaceae, which agrees with its lineage, so it takes GTDB's "
            "lineage to family. "
            "Written to the primary file to family; its secondary line completes it "
            "from LTP, with LTP's species."
        ),
        name_match="exact order: Oscillospirales",
        nearest_genome=OSCILLIBACTER,
        consensus="extended: family Ruminococcaceae",
        secondary_name="LTP: Ruminococcus novus",
    )


def test_the_consensus_parent_replacing(split):
    """A name match that conflicts with the ranks all the genus's genomes share rests
    only on LTP's labels above the genus, so the consensus replaces it."""
    assert row(split, "AB000042") == ltp(
        id="AB000042",
        name="Ruminococcus alter",
        input_lineage=f"{CLO};Oscillospirales;Oscillospiraceae;Ruminococcus",
        in_tree="yes",
        primary=f"{RUMINO_GG2}; g__; s__",
        secondary=f"{RUMINO_GG2}; g__Ruminococcus; s__Ruminococcus alter",
        method="consensus",
        rank="family",
        n_alternatives=1,
        decision=(
            "GTDB splits its genus, Ruminococcus, and its species isn't in GTDB; its "
            "family, Oscillospiraceae, is. "
            "All the genomes of its genus are in the "
            "family Ruminococcaceae, which conflicts with its name's match, so it "
            "takes GTDB's lineage to family instead. "
            "Written to the primary file to family; its secondary line completes it "
            "from LTP, with LTP's species."
        ),
        name_match="exact family: Oscillospiraceae",
        nearest_genome=OSCILLIBACTER,
        consensus="replaced: family Ruminococcaceae",
        secondary_name="LTP: Ruminococcus alter",
    )


def test_the_consensus_parent_leaving_a_cut(split):
    """A name match the tree cut stands against the consensus: the tree is evidence
    about the record itself. The record's name has two forms, neither NCBI's
    scientific name, so it stays under LTP's genus, and the decision says which form
    matched. No sentence before the consensus's says that GTDB splits its genus, so
    that one does."""
    assert row(split, "AB000043") == ltp(
        id="AB000043",
        name="Faecalibacterium novum",
        input_lineage=f"{CLO};Oscillospirales;Fakeaceae;Ruminococcus",
        in_tree="yes",
        primary=(
            "d__Bacteria; p__Bacillota; c__Clostridia; o__Lachnospirales; "
            "f__Lachnospiraceae; g__; s__"
        ),
        method="exact",
        rank="family",
        n_alternatives=1,
        decision=(
            "LTP files it under Ruminococcus but writes it Faecalibacterium novum; "
            "Faecalibacterium novum isn't NCBI's scientific name, so it stays under "
            "Ruminococcus, and both forms of its name are matched. "
            "Its species isn't in GTDB; the genus of the other form of its name, "
            "Faecalibacterium, is. "
            f"Its nearest genome, {acc(45)}, is in Blautia, so it keeps only the "
            "family they share. "
            "GTDB splits its genus, Ruminococcus, and all its genomes are in the "
            "family Ruminococcaceae; that conflicts with what the tree left it, which "
            "stands, since the tree is evidence about the record itself. "
            "Written to the primary file to family. "
            "No species is published for it in Ruminococcus, so it has no secondary "
            "line."
        ),
        name_forms=(
            "written Faecalibacterium novum (unknown); "
            "lineage Ruminococcus novum (unknown, current)"
        ),
        name_match="exact genus: Faecalibacterium",
        nearest_genome=f"{acc(45)}, g__Blautia, s__Blautia obeum, distance 0.2",
        checks="genus Faecalibacterium: cut, kept to family",
        consensus="cut kept: family Ruminococcaceae",
        secondary_name="none",
    )


# --- the type-strain build's records ---------------------------------------------------


def actino(rest):
    return f"d__Bacteria; p__Actinomycetota; c__Actinomycetes; {rest}"


def test_a_type_strain_used_with_a_secondary_species_from_gtdb(types):
    """A record whose type genomes agree to genus takes their lineage there; the
    decision names the genomes and the NCBI taxon that links them. Its secondary line
    takes the species GTDB names in that genus with the record's epithet."""
    assert row(types, "AB000051") == ltp(
        id="AB000051",
        name="Actinomadura nova",
        input_lineage=f"{THERMO};Actinomadura",
        in_tree="yes",
        primary=actino(
            "o__Streptosporangiales; f__Thermomonosporaceae; g__Spirillospora; s__"
        ),
        secondary=actino(
            "o__Streptosporangiales; f__Thermomonosporaceae; g__Spirillospora; "
            "s__Spirillospora nova"
        ),
        method="type_strain",
        rank="genus",
        n_alternatives=2,
        decision=(
            "Its species and genus aren't in GTDB; its family, Thermomonosporaceae, is. "
            f"GTDB has 2 genomes of its type strain ({acc(51)}, {acc(52)}), linked "
            "through NCBI taxid 5101, Actinomadura nova; they agree to genus, which it "
            "takes. "
            "Written to the primary file to genus; its secondary line completes it "
            "from LTP, with GTDB's species Spirillospora nova."
        ),
        ncbi_taxa="5101 Actinomadura nova (scientific name)",
        type_genomes=f"{acc(51)}; {acc(52)}",
        type_strain="used",
        name_match="exact family: Thermomonosporaceae",
        nearest_genome=f"{acc(51)}, g__Spirillospora, s__Spirillospora alba, distance 0.2",
        secondary_name="GTDB: Spirillospora nova",
    )


def test_a_secondary_species_from_ncbi(types):
    """Where GTDB names no species for the record in its line's genus, its secondary
    line takes NCBI's other name for its taxon there."""
    got = row(types, "AB000061")
    assert got["decision"] == (
        "Its species and genus aren't in GTDB; its family, Micromonosporaceae, is. "
        f"GTDB has 2 genomes of its type strain ({acc(61)}, {acc(62)}), linked "
        "through NCBI taxid 6101, Micromonospora nova; they agree to genus, which it "
        "takes. "
        "Written to the primary file to genus; its secondary line completes it from "
        "LTP, with NCBI's name Plantactinospora nova."
    )
    assert got["secondary"] == actino(
        "o__Micromonosporales; f__Micromonosporaceae; g__Plantactinospora; "
        "s__Plantactinospora nova"
    )
    assert got["secondary_name"] == "NCBI: Plantactinospora nova"
    assert got["ncbi_taxa"] == "6101 Micromonospora nova (scientific name)"


def test_a_secondary_line_left_out(types):
    """Where nobody has published a species for the record in its line's genus, it
    has no secondary line, rather than a coined binomial, and the decision says so."""
    got = row(types, "AB000071")
    assert got["decision"] == (
        "Its species and genus aren't in GTDB; its family, Kribbellaceae, is. "
        f"GTDB has 2 genomes of its type strain ({acc(71)}, {acc(72)}), linked "
        "through NCBI taxid 7101, Kribbella nova; they agree to genus, which it "
        "takes. "
        "Written to the primary file to genus. "
        "No species is published for it in Tamaricihabitans, so it has no secondary "
        "line."
    )
    assert got["secondary"] is None
    assert got["secondary_name"] == "none"


def test_a_name_going_deeper_than_its_type_strain(types):
    """A record whose name agrees with its type genomes and goes deeper keeps its
    name's lineage: the name picks among them."""
    got = row(types, "AB000081")
    assert got["decision"] == (
        "Its species, Streptomyces griseus, is in GTDB. "
        f"GTDB has 2 genomes of its type strain ({acc(81)}, {acc(82)}), linked "
        "through NCBI taxid 8101, Streptomyces griseus; they agree to genus, and its "
        "name agrees with them and goes deeper, so it keeps its name's lineage. "
        "Written to the primary file to species."
    )
    assert (got["method"], got["rank"], got["type_strain"]) == (
        "exact",
        "species",
        "name_deeper",
    )
    assert got["type_genomes"] == f"{acc(81)}; {acc(82)}"


def test_a_tree_contradicting_the_type_genome(types):
    """Where the record's name and its nearest genome agree, above genus, against its
    type genome, the genome isn't used; the decision names the rank and the genome,
    and the type_strain column the conflict."""
    got = row(types, "AB000091")
    assert got["decision"] == (
        "Its species isn't in GTDB; its genus, Mycobacterium, is. "
        f"Its nearest genome, {acc(91)}, is in Mycobacterium too. "
        f"GTDB has 1 genome of its type strain ({acc(92)}), linked through NCBI taxid "
        "9101, Mycobacterium tuberculosis; but at phylum its name and its nearest "
        f"genome, {acc(91)}, agree against it, so it keeps its name's lineage. "
        "Written to the primary file to genus; its secondary line completes it from "
        "LTP, with LTP's species."
    )
    assert got["type_strain"] == "contradicted, tree conflicts at phylum"
    assert got["type_genomes"] == acc(92)
    assert got["checks"] == "genus Mycobacterium: agrees, kept to genus"


def test_a_gtdb_genome_used_as_a_type_genome(types):
    """A GTDB genome names the LTP records it is a type genome of, and those it is the
    nearest genome of, so a genome's influence on the taxonomy can be traced."""
    assert row(types, gid(51))["used_by"] == (
        "type genome of AB000051; nearest genome of AB000051"
    )
    assert row(types, gid(92))["used_by"] == "type genome of AB000091"
    assert row(types, gid(53))["used_by"] is None
