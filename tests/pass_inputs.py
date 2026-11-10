"""Inputs for the tests of the exact and polyphyletic passes: the records of pltax's own
tests, and builders for the passes' input tables."""

from miintax.constants import RANKS, SPECIES, TAGS
from miintax.lineage import POLY, parse_lineages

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


def lin(lineage):
    """The lineage struct of a lineage string, written out here rather than parsed by
    the code under test. Labels run from domain down, tagged or not; '_X' is a suffix;
    the species is 'genus epithet'. Ranks past the end are NULL."""
    struct = {name: None for rank in RANKS for name in (rank, POLY[rank])}
    for rank, label in zip(RANKS, lineage.split(";"), strict=False):
        label = label.removeprefix(TAGS[rank])
        if rank == SPECIES:
            label = label.split(" ", 1)[1]
        base, _, poly = label.partition("_")
        struct[rank] = base
        struct[POLY[rank]] = poly or None
    return struct


def tables(con, gtdb, ltp, ncbi=()):
    """Create the exact pass's inputs: gtdb_lineage and ltp_lineage from
    (id, lineage string) pairs, parsed as pltax parsed them, and ncbi_names from
    (taxid, name, name_class, rank) rows, with load_ncbi's column types."""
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
