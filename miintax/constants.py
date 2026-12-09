"""Rank order, tags, NCBI's name class for current names, and the characters the
ledger can't hold; defined here only."""

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
# The species binomial is built from these two.
GENUS, SPECIES = RANKS[-2:]
TAGS = {rank: f"{rank[0]}__" for rank in RANKS}

# miint's shared lineage schema has one rank more, which miintax leaves NULL.
STRAIN = "strain"
LINEAGE_FIELDS = (*RANKS, STRAIN)

# The NCBI name class of a taxon's current name; every other class is another name.
SCIENTIFIC = "scientific name"
# The class of another name published for the same taxon. Other classes name other
# taxa (includes, in-part), or aren't published names (misspelling, equivalent name).
SYNONYM = "synonym"

# A ledger field holding one of these would be misread: a tab or a line break splits a
# row, and DuckDB's reader, as the ledger's header block gives it, ends a row at '#'
# and reads '"' as a quote. An override's fields are checked for them as it is read.
LEDGER_UNWRITABLE = r'[\t\n\r#"]'
