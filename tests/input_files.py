"""Writers for small input files in the formats miintax reads: GTDB's TSVs, LTP's csv
and a taxdump's .dmp files, and a whole set of them for a build."""

import gzip


def write_tsv(path, header, rows):
    """A tab-separated file with a header row, gzipped when path ends in .gz."""
    text = "".join("\t".join(fields) + "\n" for fields in [header, *rows])
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as f:
        f.write(text)
    return path


def write_ltp(path, records, encoding="cp1252"):
    """LTP's csv: no header, tab-separated, cp1252, five columns of which the first
    three are accession, species and lineage. None becomes an empty field."""
    lines = [
        "\t".join([accession, species or "", lineage or "", "x", ""])
        for accession, species, lineage in records
    ]
    path.write_bytes(("\n".join(lines) + "\n").encode(encoding))
    return str(path)


def write_dmp(path, records):
    """A taxdump .dmp file: fields separated by '\\t|\\t', lines ending '\\t|'."""
    path.write_text("".join("\t|\t".join(r) + "\t|\n" for r in records))


# The tiny build: a GTDB genome of Bacillus subtilis; a qc_failed genome classified
# only to phylum; an LTP record of Bacillus subtilis, which matches the genome exactly;
# and an LTP record of a species GTDB lacks, which matches at genus, so the secondary
# file completes it from LTP.
BUILD_LINEAGE = "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Bacillus"
BUILD_PRIMARY = (
    "G000000003\td__Bacteria; p__Bacillota; c__; o__; f__; g__; s__\n"
    "AB000002\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__Bacillus; s__\n"
    "AB000001\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__Bacillus; s__Bacillus subtilis\n"
    "G000000001\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__Bacillus; s__Bacillus subtilis\n"
)
BUILD_SECONDARY = (
    "AB000002\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__Bacillus; s__Bacillus novus\n"
)


def write_build_inputs(directory):
    """Write the tiny build's inputs into directory, and return them as build()'s
    keyword arguments: GTDB's bacterial metadata and qc_failed, under GTDB's file
    names, the LTP csv, a taxdump directory and the tree."""
    qc_failed = write_tsv(
        directory / "qc_failed_r232.tsv",
        ["Accession", "GTDB taxonomy", "NCBI species"],
        [["GCA_000000003.1", "d__Bacteria;p__Bacillota", "s__Bacillus"]],
    )
    metadata = write_tsv(
        directory / "bac120_metadata_r232.tsv",
        ["accession", "gtdb_taxonomy"],
        [
            [
                "RS_GCF_000000001.1",
                "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;"
                "g__Bacillus;s__Bacillus subtilis",
            ]
        ],
    )
    ltp = write_ltp(
        directory / "ltp.csv",
        [
            ("AB000001", "Bacillus subtilis", BUILD_LINEAGE),
            ("AB000002", "Bacillus novus", BUILD_LINEAGE),
        ],
    )
    taxdump = directory / "taxdump"
    taxdump.mkdir()
    node = ["", "0", "0", "11", "0", "0", "0", "0", "0", ""]
    write_dmp(
        taxdump / "nodes.dmp",
        [["1", "1", "no rank", *node], ["1423", "1", "species", *node]],
    )
    write_dmp(
        taxdump / "names.dmp",
        [
            ["1", "root", "", "scientific name"],
            ["1423", "Bacillus subtilis", "", "scientific name"],
        ],
    )
    tree = directory / "tree.nwk"
    tree.write_text(
        "((G000000001:0.1,AB000001:0.1):0.1,(AB000002:0.2,G000000003:0.3):0.1)root;\n"
    )
    return {
        "gtdb_metadata": [str(metadata)],
        "gtdb_qc_failed": str(qc_failed),
        "ltp": ltp,
        "taxdump": str(taxdump),
        "tree": str(tree),
    }
