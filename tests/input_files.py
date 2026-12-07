"""Writers for small input files in the formats miintax reads: GTDB's TSVs, LTP's csv
and a taxdump's .dmp files, whole sets of them for a build, and the lineages of an
output's lines, which miintax check and diff read; and the build_inputs row a build
records for a file it read."""

import gzip
import hashlib
import json
import os

from miintax.constants import RANKS, TAGS


def gg2(*labels):
    """A GG2 lineage from untagged labels, domain down. '' leaves a rank empty, and
    the ranks past the last label are empty."""
    padded = [*labels, *[""] * (len(RANKS) - len(labels))]
    return "; ".join(
        TAGS[rank] + label for rank, label in zip(RANKS, padded, strict=True)
    )


def write_tsv(path, header, rows):
    """A tab-separated file with a header row, gzipped when path ends in .gz."""
    text = "".join("\t".join(fields) + "\n" for fields in [header, *rows])
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as f:
        f.write(text)
    return path


# The GTDB metadata columns miintax reads: a genome's accession and lineage, and its
# NCBI species and type designation, which link LTP records to their type strains.
METADATA_COLUMNS = [
    "accession",
    "gtdb_taxonomy",
    "ncbi_species_taxid",
    "gtdb_type_designation_ncbi_taxa",
]


def write_metadata(path, rows):
    """A GTDB metadata file of (accession, gtdb_taxonomy) rows. No genome is type
    material, so the type-strain pass leaves the records alone."""
    return write_tsv(
        path, METADATA_COLUMNS, [[*row, "1", "not type material"] for row in rows]
    )


def write_ltp(path, records, encoding="cp1252"):
    """LTP's csv: no header, tab-separated, cp1252, five columns of which the first
    three are accession, species and lineage. None becomes an empty field."""
    lines = [
        "\t".join([accession, species or "", lineage or "", "x", ""])
        for accession, species, lineage in records
    ]
    path.write_bytes(("\n".join(lines) + "\n").encode(encoding))
    return str(path)


def recorded(role, source, path, release=None):
    """The build_inputs row for a file a build read: its role, the source given, the
    release, the file's absolute path, its size and its SHA-256, as sha256sum gives
    it."""
    with open(path, "rb") as f:
        data = f.read()
    return (
        role,
        str(source),
        release,
        os.path.abspath(path),
        len(data),
        hashlib.sha256(data).hexdigest(),
    )


def write_dmp(path, records):
    """A taxdump .dmp file: fields separated by '\\t|\\t', lines ending '\\t|'."""
    path.write_text("".join("\t|\t".join(r) + "\t|\n" for r in records))


# The tiny build: a GTDB genome of Bacillus subtilis; a GTDB genome classified only to
# phylum; a GTDB genome with only a domain, which is neither written nor searched; an
# LTP record of Bacillus subtilis, which matches the genome exactly; and an LTP record
# of a species GTDB lacks, which matches at genus, so the secondary file completes it
# from LTP.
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


def genome(n):
    """GTDB's accession of genome n, and the tree's id for it: RS_GCF_<n, nine
    digits>.1 and G<n, nine digits>."""
    return f"RS_GCF_{n:09d}.1", f"G{n:09d}"


def gtdb_taxonomy(lineage):
    """GTDB's taxonomy string for untagged labels separated by ';', domain down: every
    rank tagged, the ranks past the last label empty, as GTDB writes them."""
    labels = lineage.split(";")
    padded = [*labels, *[""] * (len(RANKS) - len(labels))]
    return ";".join(
        TAGS[rank] + label for rank, label in zip(RANKS, padded, strict=True)
    )


def write_inputs(directory, gtdb, ltp, ncbi, newick, corrections=()):
    """Write a build's inputs into directory, and return them as build()'s keyword
    arguments:
    - gtdb, (n, lineage, ncbi_species_taxid, type designation) rows: genome n's
      metadata (see genome), its lineage untagged (see gtdb_taxonomy); a genome with
      no taxid gets the root's, 1, and one with no designation is not type material,
      so neither links a record to a type strain;
    - ltp, (accession, species, lineage) rows: LTP's csv;
    - ncbi, (taxid, name, name_class, rank) rows: a taxdump directory, each taxid a
      child of the root, with the root's own names;
    - newick: the tree;
    - corrections: dicts, one correction each, written one per line; none gives an
      empty file, which corrects nothing."""
    metadata = write_tsv(
        directory / "bac120_metadata_r232.tsv",
        METADATA_COLUMNS,
        [
            [
                genome(n)[0],
                gtdb_taxonomy(lineage),
                str(taxid or 1),
                designation or "not type material",
            ]
            for n, lineage, taxid, designation in gtdb
        ],
    )
    path = directory / "ltp.csv"
    taxdump = directory / "taxdump"
    taxdump.mkdir()
    node = ["", "0", "0", "11", "0", "0", "0", "0", "0", ""]
    ranks = {1: "no rank"} | {taxid: rank for taxid, _, _, rank in ncbi}
    write_dmp(
        taxdump / "nodes.dmp",
        [[str(taxid), "1", rank, *node] for taxid, rank in ranks.items()],
    )
    write_dmp(
        taxdump / "names.dmp",
        [
            ["1", "root", "", "scientific name"],
            *[
                [str(taxid), name, "", name_class]
                for taxid, name, name_class, _ in ncbi
            ],
        ],
    )
    tree = directory / "tree.nwk"
    tree.write_text(newick + "\n")
    fixes = directory / "corrections.ndjson"
    fixes.write_text("".join(json.dumps(c) + "\n" for c in corrections))
    return {
        "gtdb_metadata": [str(metadata)],
        "ltp": write_ltp(path, ltp),
        "taxdump": str(taxdump),
        "tree": str(tree),
        "ltp_corrections": str(fixes),
    }


def write_build_inputs(directory):
    """Write the tiny build's inputs into directory, and return them as build()'s
    keyword arguments: GTDB's bacterial metadata, under GTDB's file name, the LTP csv,
    a taxdump directory and the tree."""
    metadata = write_metadata(
        directory / "bac120_metadata_r232.tsv",
        [
            (
                "RS_GCF_000000001.1",
                "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;"
                "g__Bacillus;s__Bacillus subtilis",
            ),
            ("GB_GCA_000000003.1", "d__Bacteria;p__Bacillota"),
            ("GB_GCA_000000004.1", "d__Bacteria;p__;c__;o__;f__;g__;s__"),
        ],
    )
    ltp = write_ltp(
        directory / "ltp.csv",
        [
            ("AB000001", "Bacillus subtilis", BUILD_LINEAGE),
            ("AB000002", "Bacillus novus", BUILD_LINEAGE),
        ],
    )
    tree = directory / "tree.nwk"
    tree.write_text(
        "((G000000001:0.1,AB000001:0.1):0.1,"
        "((AB000002:0.1,G000000004:0.1):0.1,G000000003:0.3):0.1)root;\n"
    )
    return {
        "gtdb_metadata": [str(metadata)],
        "ltp": ltp,
        "taxdump": _write_taxdump(directory),
        "tree": str(tree),
    }


def _write_taxdump(directory):
    """A taxdump directory in directory holding the root and Bacillus subtilis."""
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
    return str(taxdump)


# The conflicting build, a small copy of how the secondary file can still put one label
# under two parents: LTP files one genus under two families, and GTDB lacks the genus,
# so no GTDB label anchors it. LTP 10_2024 files 12 genera under two families,
# Spirosoma under Spirosomaceae and Spirosomataceae among them, though GTDB has each of
# those. Here AB000009 matches f__Bacillaceae exactly and AB000010 f__Planococcaceae,
# and the secondary file completes each from LTP, with g__Quasibacillus under both.
_CONFLICT_GTDB = [
    (
        "RS_GCF_000000001.1",
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;"
        "g__Bacillus;s__Bacillus subtilis",
    ),
    (
        "RS_GCF_000000003.1",
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Caryophanales;f__Planococcaceae;"
        "g__Planococcus;s__Planococcus citreus",
    ),
]
CONFLICT_PRIMARY = (
    "AB000009\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__; s__\n"
    "G000000001\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__Bacillus; s__Bacillus subtilis\n"
    "AB000010\td__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; "
    "f__Planococcaceae; g__; s__\n"
    "G000000003\td__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; "
    "f__Planococcaceae; g__Planococcus; s__Planococcus citreus\n"
)
CONFLICT_SECONDARY = (
    "AB000009\td__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; "
    "f__Bacillaceae; g__Quasibacillus; s__Quasibacillus rarus\n"
    "AB000010\td__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; "
    "f__Planococcaceae; g__Quasibacillus; s__Quasibacillus alter\n"
)


def write_conflict_inputs(directory):
    """Write the conflicting build's inputs into directory, and return them as build()'s
    keyword arguments: GTDB's bacterial metadata, the LTP csv, a taxdump directory and
    the tree."""
    metadata = write_metadata(directory / "bac120_metadata_r232.tsv", _CONFLICT_GTDB)
    ltp = write_ltp(
        directory / "ltp.csv",
        [
            (
                "AB000009",
                "Quasibacillus rarus",
                "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Quasibacillus",
            ),
            (
                "AB000010",
                "Quasibacillus alter",
                "Bacteria;Bacillota;Bacilli;Caryophanales;Planococcaceae;Quasibacillus",
            ),
        ],
    )
    tree = directory / "tree.nwk"
    tree.write_text(
        "((G000000001:0.1,AB000009:0.1):0.1,(AB000010:0.1,G000000003:0.1):0.1)root;\n"
    )
    return {
        "gtdb_metadata": [str(metadata)],
        "ltp": ltp,
        "taxdump": _write_taxdump(directory),
        "tree": str(tree),
    }
