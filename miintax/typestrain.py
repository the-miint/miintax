"""The type-strain pass: an LTP record whose type strain has a GTDB genome takes GTDB's
lineage for that genome, over the lineage its names and the tree give it.

LTP records are type strains, and GTDB classifies genomes, so where GTDB has a genome of
a record's type strain, its lineage for that genome is the answer by definition.

The link: the record's binomial is looked up among NCBI's species names. Where its name
has two forms (ltp_name_forms), the binomial as written and its epithet under the
lineage's genus, the first form NCBI knows is used: a scientific name first, then the
form as written. A binomial that is a scientific name links only through scientific
names, since an old synonym of another species would bring in that species' type
strain; any other binomial links through every name class. The taxids found are the ncbi_species_taxid of the record's
type genomes: GTDB genomes designated 'type strain of species'. Genomes designated the
type strain of a subspecies or of a heterotypic synonym are other strains, so they
don't count.

A subspecies record links through its species' binomial, so a non-nominate subspecies
takes its species' type strain. That is another strain, and where GTDB has raised the
subspecies to a species, another species. Linking it to its own subspecies' type
strain is later work.

A record takes the ranks all its type genomes share, and their lineage cut below them.
Two exceptions keep the name-and-tree lineage:
- it agrees with the type genomes at every rank they share, and goes deeper: the name
  picks among them;
- at order or above, the record's nearest genome in the tree conflicts with the type
  genomes, and the name-and-tree lineage agrees with the nearest genome there. The name
  and the 16S's place in the tree then agree against the genome, which is another
  organism or a mixed assembly. Below order, 16S resolves too little to overrule a
  genome.
Otherwise the tree is only a check: the most general rank where the nearest genome
conflicts with the type strain is recorded.

Reads ltp_lineage(id, lin), ltp_name_forms, ncbi_names, gtdb_lineage (with its
ncbi_species_taxid and gtdb_type_designation_ncbi_taxa), and the polyphyletic pass's
name_assignment and nearest_genome. Creates ltp_name_taxa (each record's NCBI taxa,
which the secondary file's names also use), type_strain_genomes,
type_strain_assignment and ltp_assignment, every record's final lineage.
"""

import logging

from miintax.constants import RANKS, SCIENTIFIC, SPECIES
from miintax.lineage import (
    RANK_LIST,
    at_rank,
    bare_names,
    scrub_below,
    shared_rank,
    taxon_value,
)
from miintax.sql import identifier, literal

log = logging.getLogger(__name__)

TYPE_STRAIN = "type strain of species"
# The ranks where a nearest genome agreeing with the name overrules the type genomes.
_OVERRULED = RANKS[: RANKS.index("order") + 1]


def _name_taxa(con):
    """ltp_name_taxa(id, name, taxid, name_class): each LTP record's NCBI species
    taxa, the form of its name that finds them, and the class of the name.

    A name with two forms (ltp_name_forms) is looked up by the first one NCBI knows:
    a scientific name first, then the binomial as written. Within that form, a
    scientific name finds taxa only through scientific names, since an old synonym of
    another species would bring in that species."""
    con.execute(
        f"""CREATE TABLE ltp_name_taxa AS
        WITH forms AS (
            SELECT id, name, form = 'written' AS written FROM ltp_name_forms
            UNION ALL
            SELECT id, {taxon_value("lin", SPECIES)}, true FROM ltp_lineage
            WHERE id NOT IN (SELECT id FROM ltp_name_forms)
        ),
        named AS (
            SELECT DISTINCT f.id, f.name, f.written, n.taxid, n.name_class
            FROM forms f
            JOIN ncbi_names n ON n.name = f.name AND n.rank = {literal(SPECIES)}
        ),
        chosen AS (
            SELECT id, name FROM named GROUP BY id, name, written
            QUALIFY row_number() OVER (
                PARTITION BY id
                ORDER BY bool_or(name_class = {literal(SCIENTIFIC)}) DESC, written DESC
            ) = 1
        ),
        found AS (
            SELECT k.* FROM named k JOIN chosen c USING (id, name)
        )
        SELECT k.id, k.name, k.taxid, k.name_class
        FROM found k
        WHERE k.name_class = {literal(SCIENTIFIC)}
           OR NOT EXISTS (SELECT 1 FROM found s
                          WHERE s.id = k.id AND s.name_class = {literal(SCIENTIFIC)})"""
    )


def _link(con):
    """type_strain_genomes(id, gtdb_id, taxid, name_class, name): each LTP record's
    type genomes, the NCBI species taxid that links them, and the class and form of
    the name it was linked through."""
    con.execute(
        f"""CREATE TABLE type_strain_genomes AS
        SELECT k.id, g.id AS gtdb_id, k.taxid, k.name_class, k.name
        FROM ltp_name_taxa k
        JOIN gtdb_lineage g ON g.ncbi_species_taxid = k.taxid
        WHERE g.gtdb_type_designation_ncbi_taxa = {literal(TYPE_STRAIN)}"""
    )


def _combined():
    """SQL for (id, rank, lin, n_genomes, n_lineages, matched_gtdb_id): each linked
    record's type genomes combined. rank is the most specific rank at which they, and
    every rank above, all have one label; lin is their lineage cut below it. Both are
    NULL when they share no rank. matched_gtdb_id is the smallest type genome id."""

    return f"""
        WITH genomes AS (
            SELECT DISTINCT t.id, g.id AS gtdb_id, g.lin
            FROM type_strain_genomes t JOIN gtdb_lineage g ON g.id = t.gtdb_id
        ),
        shared AS ({shared_rank("genomes", "id")}),
        genome AS (
            SELECT id, count(*) AS n_genomes, count(DISTINCT lin) AS n_lineages,
                   min(gtdb_id) AS matched_gtdb_id, arg_min(lin, gtdb_id) AS lin
            FROM genomes GROUP BY id
        ),
        ranked AS (SELECT g.*, s.rank FROM genome g JOIN shared s USING (id))
        SELECT id, rank, {at_rank("rank", lambda r: scrub_below("lin", r))} AS lin,
               n_genomes, n_lineages, matched_gtdb_id
        FROM ranked"""


def _labels(lin, prefix):
    """The GG2 label of struct lin at each rank, without its tag, as columns
    prefix_<rank>."""
    return ", ".join(
        f"{value} AS {identifier(f'{prefix}_{rank}')}"
        for rank, value in bare_names(lin).items()
    )


def _judge(con):
    """type_strain_assignment(id, rank, lin, n_genomes, n_lineages, matched_gtdb_id,
    tree_conflict, outcome): each linked record's type genomes combined, the most
    general rank where its nearest genome conflicts with lin (NULL if none or if the
    record isn't in the tree), and whether lin is used: 'used', 'name_deeper',
    'contradicted', or 'no_shared_rank'."""

    def column(prefix, rank):
        return identifier(f"{prefix}_{rank}")

    conflict = " ".join(
        f"WHEN {column('t', r)} <> {column('g', r)} THEN {literal(r)}" for r in RANKS
    )
    # The name-and-tree lineage has every label the type strain has.
    agrees = " AND ".join(
        f"({column('t', r)} IS NULL OR {column('n', r)} = {column('t', r)})"
        for r in RANKS
    )
    deeper = f"list_position({RANK_LIST}, name_rank) > list_position({RANK_LIST}, rank)"
    overruled = ", ".join(literal(r) for r in _OVERRULED)
    name_with_tree = at_rank(
        "tree_conflict", lambda r: f"{column('n', r)} = {column('g', r)}"
    )
    labels = ", ".join(
        _labels(lin, prefix)
        for lin, prefix in (("c.lin", "t"), ("a.lin", "n"), ("g.lin", "g"))
    )
    con.execute(
        f"""CREATE TABLE type_strain_assignment AS
        WITH combined AS ({_combined()}),
        labelled AS (
            SELECT c.*, a.rank AS name_rank, {labels}
            FROM combined c
            JOIN name_assignment a ON a.id = c.id
            LEFT JOIN nearest_genome ng ON ng.id = c.id
            LEFT JOIN gtdb_lineage g ON g.id = ng.gtdb_id
        ),
        judged AS (
            SELECT *, CASE {conflict} END AS tree_conflict FROM labelled
        )
        SELECT id, rank, lin, n_genomes, n_lineages, matched_gtdb_id, tree_conflict,
               CASE WHEN rank IS NULL THEN 'no_shared_rank'
                    WHEN {agrees} AND {deeper} THEN 'name_deeper'
                    WHEN tree_conflict IN ({overruled}) AND {name_with_tree}
                         THEN 'contradicted'
                    ELSE 'used' END AS outcome
        FROM judged"""
    )


def _build_ltp_assignment(con):
    """ltp_assignment(id, lin, method, rank, n_alternatives, matched_gtdb_id): every
    LTP record's final lineage. Where the type strain is used, its lineage, with
    method 'type_strain' and n_alternatives the number of distinct lineages among the
    type genomes; otherwise the name-and-tree row."""
    used = {
        "lin": "t.lin",
        "method": "'type_strain'",
        "rank": "t.rank",
        "n_alternatives": "t.n_lineages",
        "matched_gtdb_id": "t.matched_gtdb_id",
    }
    chosen = ", ".join(
        f"CASE WHEN t.id IS NULL THEN a.{column} ELSE {value} END AS {column}"
        for column, value in used.items()
    )
    con.execute(
        f"""CREATE TABLE ltp_assignment AS
        SELECT a.id, {chosen}
        FROM name_assignment a
        LEFT JOIN type_strain_assignment t ON t.id = a.id AND t.outcome = 'used'"""
    )


def _log_pass(con):
    """Log the records linked, by the class of name that linked them; the outcomes;
    and the tree conflicts by rank, most general first."""
    for name_class, n in con.execute(
        "SELECT name_class, count(DISTINCT id) FROM type_strain_genomes "
        "GROUP BY name_class ORDER BY name_class"
    ).fetchall():
        log.info("type-strain pass: %d LTP records linked by %s", n, name_class)
    for outcome, n in con.execute(
        "SELECT outcome, count(*) FROM type_strain_assignment "
        "GROUP BY outcome ORDER BY outcome"
    ).fetchall():
        log.info("type-strain pass: %s: %d", outcome, n)
    for rank, n in con.execute(
        f"""SELECT tree_conflict, count(*) FROM type_strain_assignment
        WHERE tree_conflict IS NOT NULL GROUP BY tree_conflict
        ORDER BY list_position({RANK_LIST}, tree_conflict)"""
    ).fetchall():
        log.info("type-strain pass: %d conflicts with the tree at %s", n, rank)


def type_strain_pass(con):
    """Give each LTP record with a type genome in GTDB its type strain's lineage, as
    the module docstring says, and create ltp_assignment, every record's final
    lineage."""
    _name_taxa(con)
    _link(con)
    _judge(con)
    _build_ltp_assignment(con)
    _log_pass(con)
