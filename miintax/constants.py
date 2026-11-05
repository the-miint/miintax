"""Rank order and tags; defined here only (DESIGN.md §4.3)."""

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
TAGS = {rank: f"{rank[0]}__" for rank in RANKS}
