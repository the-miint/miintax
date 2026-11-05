"""The rank order and tags that every stage depends on."""

from miintax.constants import RANKS, TAGS


def test_ranks_are_in_lineage_order():
    """Lineage strings are positional: GTDB writes "d__…;p__…;…" and LTP writes
    "Bacteria;Bacillota;…". Parsing reads field i as RANKS[i], so a reordering would
    shift every rank without any error."""
    assert RANKS == ("domain", "phylum", "class", "order", "family", "genus", "species")


def test_tags_are_the_gtdb_rank_prefixes():
    """GTDB labels carry these prefixes. Parsing strips them and the GG2 output writes
    them back, so both directions depend on this one mapping."""
    assert TAGS == {
        "domain": "d__",
        "phylum": "p__",
        "class": "c__",
        "order": "o__",
        "family": "f__",
        "genus": "g__",
        "species": "s__",
    }
