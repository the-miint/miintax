"""Inputs for the tests of the exact, polyphyletic and type-strain passes: the records
and tree of pltax's own tests, builders for the passes' input tables, and runners for
the passes."""

from miintax.constants import LINEAGE_FIELDS, RANKS, TAGS
from miintax.corrections import follow_current_names
from miintax.exact import exact_pass
from miintax.lineage import parse_lineages
from miintax.overrides import read_overrides
from miintax.phylo import phylo_pass
from miintax.tree import load_tree
from miintax.typestrain import type_strain_pass

# The GTDB and LTP records of pltax's test_integrate.py, which its tests of the exact
# and polyphyletic passes share.
PLTAX_GTDB = [
    # The species matches exactly.
    ("GA", "dA;pXA;cA;oA;fA;gA;gA sA"),
    # The genus label is polyphyletic but the species is not, so the species matches.
    ("GB", "dA;pXB;cB;oB;fB;gB_A;gB_A sB"),
    # The species is polyphyletic, so LC matches at genus.
    ("GC", "dA;pXB;cB;oB;fB;gC;gC sC_A"),
    ("GD", "dA;pXB;cB;oB;fB;gC;gC sC_B"),
    ("GE", "dA;pXB;cB;oB;fB;gC;gC sC_C"),
]
PLTAX_LTP = [
    ("LA", "dA;pA;cA;oA;fA;gA;gA sA"),
    ("LB", "dA;pB;cB;oB;fB;gB;gB sB"),
    ("LC", "dA;pB;cB;oB;fB;gC;gC sC"),
    # No species match in GTDB.
    ("LD", "dA;pB;cB;oB;fB;gC;gC sD"),
    # No family match in GTDB.
    ("LE", "dA;pB;cB;oB;fX;gX;gX sX"),
]

# pltax's tree for its polyphyletic tests (test_integrate.py), with GD's branch length
# left open: GD and GE carry two pieces of LC's split species, gC sC.
PLTAX_TREE = (
    "((GA:0.1,LA:0.2):0.3,(GB:0.2,LB:0.1,GC:0.5):0.2,"
    "(GD:{gd},LC:0.2,GE:0.2):0.2,(LD:0.1,LE:0.1):0.1)root;"
)


def lin(lineage):
    """The lineage struct of a lineage string, written out here rather than parsed by
    the code under test. Labels run from domain down, tagged or not, each kept whole;
    the species is 'genus epithet'. Ranks past the end, and the strain, are NULL."""
    struct = dict.fromkeys(LINEAGE_FIELDS)
    for rank, label in zip(RANKS, lineage.split(";"), strict=False):
        struct[rank] = label.removeprefix(TAGS[rank])
    return struct


def tables(con, gtdb, ltp, ncbi=()):
    """Create the exact pass's inputs: gtdb_lineage and ltp_lineage from
    (id, lineage string) pairs, parsed as pltax parsed them, ncbi_names from
    (taxid, name, name_class, rank) rows, with load_ncbi's column types, and
    ltp_name_forms, as build() does after the corrections."""
    for table, rows in (("gtdb_lineage", gtdb), ("ltp_lineage", ltp)):
        con.execute(f"CREATE TABLE {table}_text (id VARCHAR, lineage VARCHAR)")
        con.executemany(f"INSERT INTO {table}_text VALUES (?, ?)", list(rows))
        parse_lineages(con, f"{table}_text", "id", "lineage", table, keep=("lineage",))
    con.execute(
        "CREATE TABLE ncbi_names "
        "(taxid BIGINT, name VARCHAR, name_class VARCHAR, rank VARCHAR)"
    )
    if ncbi:
        con.executemany("INSERT INTO ncbi_names VALUES (?, ?, ?, ?)", list(ncbi))
    follow_current_names(con)


def run_passes(con, tmp_path, newick, gtdb, ltp, ncbi=()):
    """Create the passes' input tables from gtdb, ltp and ncbi (see tables), run the
    exact pass, load newick as the tree, read no overrides, as build() does without
    a file, and run the polyphyletic pass."""
    tables(con, gtdb, ltp, ncbi)
    exact_pass(con)
    path = tmp_path / "tree.nwk"
    path.write_text(newick + "\n")
    load_tree(con, str(path))
    read_overrides(con)
    phylo_pass(con)


def run_all_passes(con, tmp_path, newick, gtdb, ltp, ncbi=(), types=None):
    """run_passes, then the type-strain pass. The GTDB genomes in types
    ({id: (taxid, designation)}) get that NCBI species taxid and type designation,
    as load_gtdb keeps them; the others get NULL, as a genome without them would."""
    run_passes(con, tmp_path, newick, gtdb, ltp, ncbi)
    con.execute("ALTER TABLE gtdb_lineage ADD COLUMN ncbi_species_taxid BIGINT")
    con.execute(
        "ALTER TABLE gtdb_lineage ADD COLUMN gtdb_type_designation_ncbi_taxa VARCHAR"
    )
    for gtdb_id, (taxid, designation) in (types or {}).items():
        con.execute(
            "UPDATE gtdb_lineage SET ncbi_species_taxid = ?, "
            "gtdb_type_designation_ncbi_taxa = ? WHERE id = ?",
            [taxid, designation, gtdb_id],
        )
    type_strain_pass(con)
