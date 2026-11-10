"""Component parity for the polyphyletic pass, run on pltax's GTDB and LTP structs, the
reference taxdump and the reference tree.

miintax differs from pltax here by decision: a record is placed in a piece of its split
label only where its nearest GTDB genome carries that label. So these tests pin where
and why the two differ, and measure both against an independent truth: GTDB's
classification of each LTP record's type-strain genome.
"""

import pytest
from reference import from_pltax, load_pltax_lineages

from miintax.exact import exact_pass
from miintax.lineage import RANK_LIST, format_gg2, parse_lineages, taxon_value
from miintax.phylo import phylo_pass
from miintax.sources import load_ncbi
from miintax.sql import literal
from miintax.tree import load_tree

pytestmark = pytest.mark.parity

# The records whose exact match was ambiguous. pltax chose among their candidates
# arbitrarily, so they are left out of the comparison with pltax.
AMBIGUOUS = "SELECT id FROM exact_assignment WHERE n_alternatives > 1"


@pytest.fixture
def phylo(con, parity_file, parity_input):
    """A connection after the exact and polyphyletic passes on pltax's GTDB and LTP
    structs (r232 and 10_2024), the reference taxdump and the reference tree."""
    load_pltax_lineages(con, parity_file)
    load_ncbi(con, str(parity_input("ncbi_taxdump")))
    exact_pass(con)
    load_tree(con, str(parity_input("tree")))
    phylo_pass(con)
    return con


def pltax_final(path):
    """pltax's final LTP state as (id, lin, method, rank).

    An unassigned record has an all-NULL struct, here NULL. The last processing message
    of an assigned record names its rank and method: 'Phylogenetic polyphyletic <rank>
    match to GTDB', or 'Exact <rank> match to GTDB', followed by 'using the same NCBI
    tax ID' for a synonym."""
    return f"""
        SELECT id,
               CASE WHEN s['domain'] IS NOT NULL THEN {from_pltax("s")} END AS lin,
               CASE WHEN starts_with(msg, 'Phylogenetic') THEN 'phylogenetic'
                    WHEN starts_with(msg, 'Exact')
                         AND ends_with(msg, 'using the same NCBI tax ID')
                    THEN 'ncbi_synonym'
                    WHEN starts_with(msg, 'Exact') THEN 'exact' END AS method,
               CASE WHEN method IS NOT NULL
                    THEN nullif(regexp_extract(msg, '(\\w+) match', 1), '') END AS rank
        FROM (SELECT accession_ltp AS id, lineage_greengenes2_struct AS s,
                     processing_messages[-1] AS msg
              FROM read_parquet({literal(path)}))"""


def test_every_difference_from_pltax_is_explained(phylo, parity_file):
    """Outside the ambiguous exact matches, every record gets pltax's lineage, rank and
    method, or differs from pltax for one of three reasons:
    - pltax placed it, but its nearest genome carries another label (481);
    - both placed it, at different ranks (71): usually the tree conflicts with the
      species name and agrees with the genus;
    - both placed it at the same rank, in another piece (10): pltax's search ignored
      the edge to each child, and broke ties by child order;
    - pltax matched it through a genus synonym, and its nearest genome carries a piece
      of its own genus, where miintax places it (17).
    No other difference exists. In particular miintax places no other record that
    pltax left to its exact match."""
    theirs = pltax_final(parity_file("components/ltp_after_polyphyletic.parquet"))
    rows = phylo.execute(
        f"""WITH theirs AS ({theirs})
        SELECT CASE
            WHEN o.lin IS NOT DISTINCT FROM t.lin
                 AND o.rank IS NOT DISTINCT FROM t.rank
                 AND o.method IS NOT DISTINCT FROM t.method THEN 'same'
            WHEN t.method = 'phylogenetic'
                 AND o.method IS DISTINCT FROM 'phylogenetic'
                 AND EXISTS (SELECT 1 FROM phylo_candidates c
                             WHERE c.id = o.id AND c.rank = t.rank AND NOT c.accepted)
                 THEN 'the tree conflicts with the name'
            WHEN t.method = 'phylogenetic' AND o.method = 'phylogenetic'
                 AND o.rank <> t.rank THEN 'placed at another rank'
            WHEN t.method = 'phylogenetic' AND o.method = 'phylogenetic'
                 THEN 'placed in another piece'
            WHEN t.method = 'ncbi_synonym' AND o.method = 'phylogenetic'
                 AND o.rank = t.rank AND t.rank <> 'species'
                 THEN 'the tree replaces a genus synonym'
            ELSE 'unexplained' END AS category,
            count(*)
        FROM ltp_assignment o JOIN theirs t ON t.id = o.id
        WHERE o.id NOT IN ({AMBIGUOUS})
        GROUP BY category"""
    ).fetchall()
    assert dict(rows) == {
        "same": 19_392,
        "the tree conflicts with the name": 481,
        "placed at another rank": 71,
        "placed in another piece": 10,
        "the tree replaces a genus synonym": 17,
    }


def test_the_pass_per_rank(phylo):
    """Per rank, from the most specific: the candidates; those placed; conflicts,
    whose nearest genome carries another label; candidates not in the tree; and
    placements whose clade holds several pieces of the label. At genus, 40% of the
    candidates conflict: GTDB has moved many species out of genera it split, and a
    genus synonym match leaves its record a candidate. Order and domain have no
    candidates."""
    rows = phylo.execute(
        """WITH counts AS (
            SELECT rank, count(*) AS candidates,
                   count(*) FILTER (accepted) AS placed,
                   count(*) FILTER (NOT accepted AND gtdb_id IS NOT NULL) AS conflicts,
                   count(*) FILTER (gtdb_id IS NULL) AS not_in_tree
            FROM phylo_candidates GROUP BY rank
        ),
        mixed AS (
            SELECT rank, count(*) FILTER (n_alternatives > 1) AS mixed
            FROM phylo_assignment GROUP BY rank
        )
        SELECT rank, candidates, placed, conflicts, not_in_tree, coalesce(mixed, 0)
        FROM counts LEFT JOIN mixed USING (rank)"""
    ).fetchall()
    assert {row[0]: row[1:] for row in rows} == {
        "species": (859, 747, 80, 32, 12),
        "genus": (2_065, 1_016, 822, 227, 24),
        "family": (90, 29, 42, 19, 0),
        "class": (53, 39, 2, 12, 0),
        "phylum": (18, 5, 1, 12, 0),
    }


def test_the_final_assignment_by_method(phylo):
    """Every LTP record has one row in ltp_assignment. The placements replace 1,716
    exact matches and 120 synonym matches. The search finds a nearest genome for every
    LTP record in the tree, and 51 of those searches end in a tie."""
    by_method = phylo.execute(
        "SELECT method, count(*) FROM ltp_assignment GROUP BY ALL"
    ).fetchall()
    assert dict(by_method) == {
        "exact": 17_212,
        "ncbi_synonym": 1_234,
        "phylogenetic": 1_836,
        None: 4,
    }
    records = phylo.execute(
        "SELECT count(*), count(DISTINCT id) FROM ltp_assignment"
    ).fetchone()
    assert records == (20_286, 20_286)
    searched = phylo.execute(
        "SELECT count(*), count(gtdb_id), count(*) FILTER (n_tied > 1) "
        "FROM nearest_genome"
    ).fetchone()
    assert searched == (17_623, 17_623, 51)


def _label(lin):
    """The GG2 label of lineage lin at the placement p's rank, tag included."""
    return f"split_part({format_gg2(lin)}, '; ', list_position({RANK_LIST}, p.rank))"


def _agreement(con, placements):
    """(checked, right) for placements, a query of (id, rank, lin): those whose
    type-strain genomes all have one label at the placed rank, and of them, those
    whose label is that one."""
    return con.execute(
        f"""WITH p AS ({placements}),
        truth AS (
            SELECT p.id, count(DISTINCT {_label("t.lin")}) AS n_labels,
                   any_value({_label("t.lin")}) AS label
            FROM p JOIN type_strain_lineage t ON t.id = p.id
            GROUP BY p.id
        )
        SELECT count(*), count(*) FILTER ({_label("p.lin")} = truth.label)
        FROM p JOIN truth ON truth.id = p.id
        WHERE truth.n_labels = 1"""
    ).fetchone()


def test_placements_agree_with_type_strains(phylo, parity_file, parity_directory):
    """LTP records are type strains, and where GTDB has a genome of the same type
    strain, GTDB's lineage for that genome is the answer by definition. The link: the
    LTP binomial in the NCBI names, at rank species, gives a taxid, and GTDB's genomes
    with that ncbi_species_taxid that are designated 'type strain of species' are its
    type-strain genomes.

    Of the placements whose type-strain genomes give one label at the placed rank,
    miintax's agree for 1,066 of 1,205 (88%), and pltax's for 1,055 of 1,453 (73%):
    the agreement rule keeps pltax's right answers and drops most of its wrong ones,
    and the tree's placements in split genera replace genus synonyms that were
    wrong."""
    gtdb = parity_directory("../gtdb-r232")
    phylo.execute(
        f"""CREATE TABLE type_strain AS
        SELECT DISTINCT l.id, m.accession, m.gtdb_taxonomy
        FROM ltp_lineage l
        JOIN ncbi_names n
          ON n.name = {taxon_value("l.lin", "species")} AND n.rank = 'species'
        JOIN read_gtdb_metadata(source := {literal(gtdb)}) m
          ON m.ncbi_species_taxid = n.taxid::VARCHAR
         AND m.gtdb_type_designation_ncbi_taxa = 'type strain of species'"""
    )
    parse_lineages(phylo, "type_strain", "id", "gtdb_taxonomy", "type_strain_lineage")
    covered = phylo.execute("SELECT count(DISTINCT id) FROM type_strain").fetchone()[0]
    assert covered == 17_097

    ours = "SELECT id, rank, lin FROM phylo_assignment"
    assert _agreement(phylo, ours) == (1_205, 1_066)
    theirs = pltax_final(parity_file("components/ltp_after_polyphyletic.parquet"))
    pltax = f"SELECT id, rank, lin FROM ({theirs}) WHERE method = 'phylogenetic'"
    assert _agreement(phylo, pltax) == (1_453, 1_055)
