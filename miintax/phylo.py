"""The polyphyletic pass: an LTP record whose label GTDB splits into pieces (gA sA_A,
gA sA_B) takes the lineage of a piece where the GG2 tree agrees with its name.

Each LTP record in the tree has one nearest GTDB genome, found by miint's
tree_nearest_tip: the nearest genome in the smallest clade around the record that holds
any. At each rank, a record is a candidate if its label there is split by GTDB, some
genome in the tree carries that label, and the record has neither an exact match at
that rank nor a placement at a more specific one; an exact match of the other form
of its name, where LTP's binomial names another genus than its lineage, leaves the
rank open, since the tree and one name together beat the other name alone. A
candidate is placed only if its nearest genome carries its label. It then takes that
genome's lineage, cut below the rank. pltax searched only the genomes of split labels, and placed records in a piece
of their label even where the tree put them with another taxon.

An NCBI synonym match counts as an exact match only at species. A species synonym names
the same type strain, but a genus synonym is a judgment about which species the genus
holds, and where GTDB splits the genus it usually names a piece the record isn't in. So
a synonym match above species leaves its own rank open to the tree, and stands where
the tree doesn't place the record. The ranks above it stay resolved.

Whether a candidate is placed depends only on its own nearest genome, so the ranks
need no loop: a record's candidacies stop at the most specific rank where it is placed.

Then the checks. A genus matched by name, through a synonym or as the fallback from
a species that doesn't match, rests on the name, not on the organism: where GTDB has
moved the species, or split the genus, it is often wrong. Where the record's one
nearest genome carries another genus, the tree contradicts it: the record takes the
one of its candidate genera the genome carries, or else keeps only the ranks above
genus it shares with that genome. Nothing takes the genome's genus from the tree
alone. Where a name gives two GTDB species (its two forms), the tree chooses between
them the same way. A nearest genome tied with others, or without a taxon at the rank,
says nothing of it: an unambiguous match stands, and an ambiguous one keeps only the
ranks its candidates share.

Last, the consensus parent. A record of a genus GTDB splits, which its names and the
tree leave above genus, belongs in one of the genus's pieces, whichever it is, so it
takes the ranks all GTDB genomes of the genus share. Its lineage, if any, is extended
to them where it agrees with them. A name match that conflicts with them is replaced,
since it rests only on LTP's labels above the genus. A placement that conflicts
stands, as does a match the checks cut to the ranks it shares with the nearest
genome: the tree is evidence about the record itself, and the consensus only about
its genus.

Reads gtdb_lineage(id, lin), ltp_lineage(id, lin), tree (read_newick's schema), and
the exact pass's polyphyly, ltp_taxa, exact_candidates and exact_assignment. Creates
the views gtdb_tips, ltp_tips and phylo_label_tips, and the tables nearest_genome,
gtdb_tip_taxa, phylo_candidates, phylo_assignment, genus_checks, species_checks,
genus_consensus,
consensus_cases and name_assignment, which are kept for inspection. name_assignment
is each LTP record's lineage from its names and the tree; the type-strain pass then
decides the final lineage.
"""

import logging
import time

from miintax.constants import GENUS, RANKS, SPECIES
from miintax.lineage import (
    RANK_LIST,
    at_rank,
    conflicts,
    each_rank,
    scrub_below,
    shared_rank,
    taxon_value,
)
from miintax.sql import literal

log = logging.getLogger(__name__)

# The ranks a genus's consensus parent can reach.
_ABOVE_GENUS = RANKS[: RANKS.index(GENUS)]


def _search(con):
    """nearest_genome(id, gtdb_id, distance, n_tied, lca_index): each LTP record in the
    tree, its nearest GTDB genome in the smallest clade around it that holds one, the
    distance between them, how many genomes tie at that distance (the one with the
    smallest name is taken) and the clade's node."""
    con.execute(
        "CREATE VIEW gtdb_tips AS SELECT name FROM tree "
        "WHERE is_tip AND name IN (SELECT id FROM gtdb_lineage)"
    )
    con.execute(
        "CREATE VIEW ltp_tips AS SELECT name FROM tree "
        "WHERE is_tip AND name IN (SELECT id FROM ltp_lineage)"
    )
    con.execute(
        """CREATE TABLE nearest_genome AS
        SELECT query AS id, target AS gtdb_id, distance, n_tied, lca_index
        FROM tree_nearest_tip('tree', 'gtdb_tips', 'ltp_tips', scope := 'clade')"""
    )


def _build_tip_taxa(con):
    """gtdb_tip_taxa(id, rank, taxon): each taxon of each GTDB genome in the tree."""

    def select(rank):
        return (
            f"SELECT id, {literal(rank)} AS rank, {taxon_value('lin', rank)} AS taxon "
            "FROM tips"
        )

    con.execute(
        f"""CREATE TABLE gtdb_tip_taxa AS
        WITH tips AS (
            SELECT id, lin FROM gtdb_lineage WHERE id IN (SELECT name FROM gtdb_tips)
        )
        SELECT id, rank, taxon FROM ({each_rank(select)}) WHERE taxon IS NOT NULL"""
    )


def _build_candidates(con):
    """phylo_candidates(rank, id, taxon, gtdb_id, gtdb_taxon, accepted): each record's
    candidacies, at ranks up to the most specific one where it is placed.

    gtdb_id is the record's nearest genome, NULL if the record isn't in the tree, and
    gtdb_taxon that genome's taxon at the rank. accepted is whether gtdb_taxon is the
    record's taxon."""
    # The exact match's field at the candidate's rank: set where the exact pass
    # matched the record, at that rank or a more specific one. A synonym match above
    # species doesn't resolve its own rank.
    exact_field = at_rank("t.rank", lambda r: f"(e.lin)[{literal(r)}]")
    weak_synonym = f"e.method = 'ncbi_synonym' AND e.rank = t.rank AND e.rank <> {literal(SPECIES)}"
    # An exact match is of a taxon GTDB doesn't split, so one at the candidate's own
    # rank is of the other form of the record's name.
    other_form = "e.method = 'exact' AND e.rank = t.rank"
    con.execute(
        f"""CREATE TABLE phylo_candidates AS
        WITH labelled AS (
            SELECT DISTINCT x.rank, x.taxon
            FROM gtdb_tip_taxa x
            JOIN polyphyly p ON p.rank = x.rank AND p.taxon = x.taxon AND p.is_poly
        ),
        open AS (
            SELECT t.id, t.rank, t.taxon
            FROM ltp_taxa t
            JOIN labelled l ON l.rank = t.rank AND l.taxon = t.taxon
            LEFT JOIN exact_assignment e ON e.id = t.id
            WHERE {exact_field} IS NULL OR ({weak_synonym}) OR ({other_form})
        ),
        judged AS (
            SELECT o.rank, o.id, o.taxon, n.gtdb_id, x.taxon AS gtdb_taxon,
                   coalesce(x.taxon = o.taxon, false) AS accepted
            FROM open o
            LEFT JOIN nearest_genome n ON n.id = o.id
            LEFT JOIN gtdb_tip_taxa x ON x.id = n.gtdb_id AND x.rank = o.rank
        )
        SELECT * FROM judged j
        WHERE NOT EXISTS (
            SELECT 1 FROM judged k
            WHERE k.id = j.id AND k.accepted
              AND list_position({RANK_LIST}, k.rank)
                  > list_position({RANK_LIST}, j.rank)
        )"""
    )


def _build_assignment(con):
    """phylo_assignment(id, rank, matched_gtdb_id, lin, n_alternatives): each placed
    record, its nearest genome and that genome's lineage cut below the rank.

    n_alternatives counts the distinct cut lineages of the record's label among the
    GTDB genomes in the clade the search stopped at: more than one means the clade
    mixes pieces of the label."""
    con.execute(
        """CREATE VIEW phylo_label_tips AS
        SELECT DISTINCT tr.node_index
        FROM phylo_candidates c
        JOIN gtdb_tip_taxa x ON x.rank = c.rank AND x.taxon = c.taxon
        JOIN tree tr ON tr.is_tip AND tr.name = x.id
        WHERE c.accepted"""
    )
    cut = at_rank("p.rank", lambda r: scrub_below("g.lin", r))
    carries = at_rank("p.rank", lambda r: taxon_value("g.lin", r))
    con.execute(
        f"""CREATE TABLE phylo_assignment AS
        WITH placed AS (
            SELECT c.id, c.rank, c.taxon, c.gtdb_id, n.lca_index
            FROM phylo_candidates c JOIN nearest_genome n ON n.id = c.id
            WHERE c.accepted
        ),
        pieces AS (
            SELECT p.id, tr.name AS gtdb_id, {cut} AS lin
            FROM placed p
            JOIN tree_ancestors('tree', nodes_table := 'phylo_label_tips') a
              ON a.ancestor_index = p.lca_index
            JOIN tree tr ON tr.node_index = a.node_index
            JOIN gtdb_lineage g ON g.id = tr.name
            WHERE {carries} = p.taxon
        )
        SELECT p.id, p.rank, p.gtdb_id AS matched_gtdb_id,
               any_value(s.lin) FILTER (s.gtdb_id = p.gtdb_id) AS lin,
               count(DISTINCT s.lin) AS n_alternatives
        FROM placed p JOIN pieces s ON s.id = p.id
        GROUP BY p.id, p.rank, p.gtdb_id"""
    )


def _build_name_assignment(con):
    """name_assignment(id, lin, method, rank, n_alternatives, matched_gtdb_id): every
    LTP record's lineage from its names and the tree. A placement comes first, then the
    exact or synonym match; a record with neither has NULLs."""
    placed = {
        "lin": "p.lin",
        "method": "'phylogenetic'",
        "rank": "p.rank",
        "n_alternatives": "p.n_alternatives",
    }
    chosen = ", ".join(
        f"CASE WHEN p.id IS NULL THEN e.{column} ELSE {value} END AS {column}"
        for column, value in placed.items()
    )
    con.execute(
        f"""CREATE TABLE name_assignment AS
        SELECT l.id, {chosen}, p.matched_gtdb_id
        FROM ltp_lineage l
        LEFT JOIN phylo_assignment p ON p.id = l.id
        LEFT JOIN exact_assignment e ON e.id = l.id"""
    )


def _check_names(con, rank):
    """Check the name matches at rank (genus or species) of records in the tree
    against each record's nearest genome, creating <rank>_checks(id, method, <rank>,
    gtdb_id, nearest_<rank>, outcome, rank): the match's method and taxon before the
    check, the nearest genome and its taxon there, the outcome, and the row's rank
    after it. At genus every match is checked; at species only the ambiguous ones,
    since a species name is tied to its type strain.

    The outcomes:
    - 'agrees': the match is unambiguous and the nearest genome carries its taxon;
    - 'chosen': otherwise, exactly one of the record's candidate lineages at the rank,
      by either method, has the nearest genome's taxon, and the row takes it, with its
      method; n_alternatives counts the lineages the tree chose among;
    - 'tied' or 'no <rank>': other genomes are as near, or the nearest genome has no
      taxon at the rank, so the tree says nothing of it. An unambiguous match stands;
      an ambiguous one keeps only the ranks all its candidates share;
    - 'cut': otherwise; the row keeps only the ranks above the rank it shares with the
      nearest genome.
    A row left without a rank is unassigned: no lineage, method or n_alternatives.
    A changed row has no matched genome. Records off the tree keep their match,
    unchecked."""
    table = f"{rank}_checks"
    at = literal(rank)
    above = RANKS[: RANKS.index(rank)]
    deepest_shared = (
        "CASE "
        + " ".join(
            f"WHEN lin[{literal(r)}] = nearest[{literal(r)}] THEN {literal(r)}"
            for r in reversed(above)
        )
        + " END"
    )
    checked = "" if rank == GENUS else "AND a.n_alternatives > 1"
    con.execute(
        f"""CREATE TABLE {table} AS
        WITH matches AS (
            SELECT a.id, a.method, a.lin, a.n_alternatives, n.gtdb_id, n.n_tied,
                   g.lin AS nearest
            FROM name_assignment a
            JOIN nearest_genome n ON n.id = a.id
            JOIN gtdb_lineage g ON g.id = n.gtdb_id
            WHERE a.rank = {at} AND a.method IN ('exact', 'ncbi_synonym') {checked}
        ),
        carried AS (
            SELECT m.id, count(DISTINCT c.lin) AS n
            FROM matches m
            JOIN exact_candidates c
              ON c.id = m.id AND c.rank = {at} AND c.lin[{at}] = m.nearest[{at}]
            GROUP BY m.id
        ),
        candidates AS (
            SELECT c.id, c.lin
            FROM matches m
            JOIN exact_candidates c
              ON c.id = m.id AND c.rank = {at} AND c.method = m.method
            WHERE m.n_alternatives > 1
        ),
        shared AS ({shared_rank("candidates", "id", above)}),
        judged AS (
            SELECT m.*, s.rank AS candidates_share,
                   CASE WHEN m.n_tied > 1 THEN 'tied'
                        WHEN m.nearest[{at}] IS NULL THEN {literal("no " + rank)}
                        WHEN m.n_alternatives = 1
                             AND m.lin[{at}] = m.nearest[{at}] THEN 'agrees'
                        WHEN c.n = 1 THEN 'chosen'
                        ELSE 'cut' END AS outcome
            FROM matches m
            LEFT JOIN carried c USING (id)
            LEFT JOIN shared s USING (id)
        )
        SELECT id, method, lin[{at}] AS {rank}, gtdb_id,
               nearest[{at}] AS nearest_{rank}, outcome,
               CASE WHEN outcome = 'cut' THEN {deepest_shared}
                    WHEN outcome IN ('tied', {literal("no " + rank)})
                         AND n_alternatives > 1 THEN candidates_share
                    ELSE {at} END AS rank
        FROM judged"""
    )
    cut = at_rank("c.rank", lambda r: scrub_below("a.lin", r))
    unassigned = "c.rank IS NULL"
    con.execute(
        f"""UPDATE name_assignment a
        SET lin = coalesce(c.chosen, {cut}),
            rank = c.rank,
            method = CASE WHEN {unassigned} THEN NULL
                          ELSE coalesce(c.chosen_method, a.method) END,
            n_alternatives = CASE WHEN {unassigned} THEN NULL
                                  ELSE coalesce(c.n, a.n_alternatives) END,
            matched_gtdb_id = NULL
        FROM (
            SELECT k.id, k.rank, x.lin AS chosen, x.method AS chosen_method, x.n
            FROM {table} k
            LEFT JOIN (
                SELECT k.id, any_value(c.lin) AS lin, min(c.method) AS method,
                       any_value(t.n) AS n
                FROM {table} k
                JOIN exact_candidates c
                  ON c.id = k.id AND c.rank = {at} AND c.lin[{at}] = k.nearest_{rank}
                JOIN (SELECT id, count(DISTINCT lin) AS n FROM exact_candidates
                      WHERE rank = {at} GROUP BY id) t ON t.id = k.id
                WHERE k.outcome = 'chosen'
                GROUP BY k.id
            ) x ON x.id = k.id
            WHERE k.outcome = 'chosen' OR k.rank IS DISTINCT FROM {at}
        ) c
        WHERE c.id = a.id"""
    )
    for method, outcome, n in con.execute(
        f"SELECT method, outcome, count(*) FROM {table} GROUP BY ALL ORDER BY ALL"
    ).fetchall():
        log.info("polyphyletic pass: %s checks: %s: %s: %d", rank, method, outcome, n)


def _build_genus_consensus(con):
    """genus_consensus(genus, rank, lin): for each GTDB genus base name, the most
    specific rank above genus at which all GTDB genomes with that base name, in every
    piece, have one label, suffix included, as they do at every rank above it; and
    their lineage cut below that rank. Both are NULL when the genomes don't share a
    domain."""
    con.execute(
        f"""CREATE TABLE genus_consensus AS
        WITH genomes AS (
            SELECT DISTINCT {taxon_value("lin", GENUS)} AS genus, lin FROM gtdb_lineage
            WHERE lin['genus'] IS NOT NULL
        ),
        shared AS ({shared_rank("genomes", "genus", _ABOVE_GENUS)}),
        ranked AS (
            SELECT s.genus, s.rank, g.lin
            FROM shared s
            JOIN (SELECT genus, min(lin) AS lin FROM genomes GROUP BY genus) g
              USING (genus)
        )
        SELECT genus, rank, {at_rank("rank", lambda r: scrub_below("lin", r))} AS lin
        FROM ranked"""
    )


def _build_consensus_cases(con):
    """consensus_cases(id, rank, lin, outcome): each name_assignment row without a
    genus whose LTP genus GTDB splits, its genus's consensus rank and lineage, and what
    the consensus does to it: 'extended', 'replaced', 'placement kept', 'cut kept', or
    NULL where the row agrees with the consensus and goes as deep. A placement, and a
    name match the checks cut to the ranks it shares with the nearest genome, rest on
    the tree, so a consensus that conflicts with them doesn't replace them."""
    conflict = conflicts("a.lin", "c.lin")
    genus = taxon_value("l.lin", GENUS)
    deeper = (
        f"list_position({RANK_LIST}, c.rank) "
        f"> coalesce(list_position({RANK_LIST}, a.rank), 0)"
    )
    con.execute(
        f"""CREATE TABLE consensus_cases AS
        SELECT a.id, c.rank, c.lin,
               CASE WHEN ({conflict}) AND a.method = 'phylogenetic'
                    THEN 'placement kept'
                    WHEN ({conflict}) AND a.id IN (
                        SELECT id FROM genus_checks WHERE outcome = 'cut'
                        UNION SELECT id FROM species_checks WHERE outcome = 'cut')
                    THEN 'cut kept'
                    WHEN ({conflict}) THEN 'replaced'
                    WHEN {deeper} THEN 'extended' END AS outcome
        FROM name_assignment a
        JOIN ltp_lineage l ON l.id = a.id
        JOIN polyphyly p
          ON p.rank = {literal(GENUS)} AND p.taxon = {genus} AND p.is_poly
        JOIN genus_consensus c ON c.genus = {genus}
        WHERE a.lin['genus'] IS NULL AND c.rank IS NOT NULL"""
    )


def _apply_consensus(con):
    """Give each name_assignment row the consensus extends or replaces the consensus
    lineage, with method 'consensus', the consensus rank and n_alternatives 1, since
    no choice among lineages is made, and no matched genome. Log the outcomes."""
    for outcome, n in con.execute(
        "SELECT outcome, count(*) FROM consensus_cases WHERE outcome IS NOT NULL "
        "GROUP BY outcome ORDER BY outcome"
    ).fetchall():
        log.info("polyphyletic pass: consensus parent: %s: %d", outcome, n)
    con.execute(
        """UPDATE name_assignment a
        SET lin = x.lin, method = 'consensus', rank = x.rank, n_alternatives = 1,
            matched_gtdb_id = NULL
        FROM consensus_cases x
        WHERE x.id = a.id AND x.outcome IN ('extended', 'replaced')"""
    )


def _log_pass(con, seconds):
    """Log the search, and per rank, most specific first: the candidates, those not in
    the tree, those placed, the conflicts (the nearest genome carries another taxon)
    and the placements in mixed clades."""
    searched, tied = con.execute(
        "SELECT count(*), count(*) FILTER (n_tied > 1) FROM nearest_genome"
    ).fetchone()
    log.info(
        "polyphyletic pass: %d LTP records in the tree, %d nearest genomes tied",
        searched,
        tied,
    )
    rows = con.execute(
        f"""SELECT c.rank, count(*),
                   count(*) FILTER (c.gtdb_id IS NULL),
                   count(*) FILTER (c.accepted),
                   count(*) FILTER (NOT c.accepted AND c.gtdb_id IS NOT NULL),
                   count(*) FILTER (p.n_alternatives > 1)
        FROM phylo_candidates c
        LEFT JOIN phylo_assignment p ON p.id = c.id AND p.rank = c.rank
        GROUP BY c.rank ORDER BY list_position({RANK_LIST}, c.rank) DESC"""
    ).fetchall()
    for rank, candidates, outside, placed, disagreeing, mixed in rows:
        log.info(
            "polyphyletic pass: %s: %d candidates, %d not in the tree, %d placed, "
            "%d conflicts, %d in mixed clades",
            rank,
            candidates,
            outside,
            placed,
            disagreeing,
            mixed,
        )
    placed = con.execute("SELECT count(*) FROM phylo_assignment").fetchone()[0]
    log.info("polyphyletic pass: %d LTP records placed in %.2f s", placed, seconds)


def phylo_pass(con):
    """Place LTP records in the pieces of their split labels where the tree agrees,
    cut the genera matched by name that the tree contradicts, give the records of
    split genera left above genus their genus's consensus parent,
    and create name_assignment, every record's lineage from its names and the tree,
    with the tables listed in the module docstring."""
    start = time.perf_counter()
    _search(con)
    _build_tip_taxa(con)
    _build_candidates(con)
    _build_assignment(con)
    _build_name_assignment(con)
    _check_names(con, GENUS)
    _check_names(con, SPECIES)
    _build_genus_consensus(con)
    _build_consensus_cases(con)
    _apply_consensus(con)
    _log_pass(con, time.perf_counter() - start)
