"""Rank order, tags and label patterns; defined here only."""

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
# The species binomial is built from these two.
GENUS, SPECIES = RANKS[-2:]
TAGS = {rank: f"{rank[0]}__" for rank in RANKS}

# pltax's label patterns. A name is letters, digits and '-'; a GTDB suffix is '_' then
# uppercase letters, digits and '_'. At species, the epithet may also contain spaces
# and '.' ('bar subsp. baz').
_NAME = "([a-zA-Z0-9-]+)"
_SUFFIX = "(_[A-Z0-9_]+)?"
LABEL_PATTERN = f"^{_NAME}{_SUFFIX}$"
SPECIES_PATTERN = f"^{_NAME}{_SUFFIX} ([a-zA-Z0-9 .-]+){_SUFFIX}$"
