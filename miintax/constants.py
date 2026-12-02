"""Rank order and tags; defined here only."""

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
# The species binomial is built from these two.
GENUS, SPECIES = RANKS[-2:]
TAGS = {rank: f"{rank[0]}__" for rank in RANKS}

# miint's shared lineage schema has one rank more, which miintax leaves NULL.
STRAIN = "strain"
LINEAGE_FIELDS = (*RANKS, STRAIN)
