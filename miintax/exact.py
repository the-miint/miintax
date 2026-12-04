"""The exact pass: each LTP record takes the GTDB lineage of its most specific taxon,
matched by name or through another name of the same NCBI taxon, with everything below
the matched rank removed. A faithful port of pltax's ltp_into_gtdb_exact.

pltax looped over the ranks from species up, and matched only records still without a
domain. A record's candidates at a rank depend only on its own taxon there, so the same
result is a set of joins: the most specific rank with any candidate, and at that rank
an exact match before a synonym. Where pltax kept an arbitrary one of several
candidates, this keeps the one whose GG2 string sorts first, and records how many
there were as n_alternatives.

A record whose binomial names another genus than its lineage has two forms of its
name (ltp_name_forms), and both are its taxa at species and genus. pltax matched only
the epithet under the lineage's genus. Two genera found are an ambiguity, which the
polyphyletic pass's genus check resolves by the tree.

Reads gtdb_lineage(id, lin), ltp_lineage(id, lin), ltp_name_forms and
ncbi_names(taxid, name, name_class, rank). Creates polyphyly, monophyletic, ltp_taxa,
exact_candidates and exact_assignment, which are kept for inspection.
"""

import logging

from miintax.constants import GENUS, SPECIES
from miintax.lineage import (
    RANK_LIST,
    build_polyphyly,
    each_rank,
    format_gg2,
    scrub_below,
    taxon_value,
)
from miintax.sql import duplicates, literal, sample

log = logging.getLogger(__name__)


def _check_inputs(con):
    """Raise ValueError unless every GTDB lineage has a domain, every LTP record has
    an id of its own, and no GTDB id has two rows.

    pltax took a NULL domain to mean "not matched yet", so a GTDB lineage without one
    could be matched again at a higher rank; the set-based pass assumes this never
    happens. pltax's join required one row per LTP id, and silently dropped a record
    without one. A GTDB id is a tree tip, which has one lineage; a GTDB row without an
    id is allowed, since its lineage still counts in matching by name."""
    missing = con.execute(
        "SELECT count(*) FROM ltp_lineage WHERE id IS NULL"
    ).fetchone()[0]
    if missing:
        raise ValueError(f"ltp_lineage: {missing} rows without an id")
    no_domain = sample(
        con, "SELECT id FROM gtdb_lineage WHERE lin['domain'] IS NULL ORDER BY id"
    )
    if no_domain:
        raise ValueError(f"gtdb_lineage: lineages without a domain: {no_domain}")
    for table in ("ltp_lineage", "gtdb_lineage"):
        duplicated = duplicates(con, table)
        if duplicated:
            raise ValueError(f"{table}: duplicate ids: {duplicated}")


def _build_monophyletic(con):
    """monophyletic(rank, taxon, lin): every GTDB lineage cut below each rank, keyed by
    its taxon there, unless GTDB splits that taxon (it is polyphyletic). Every distinct
    cut lineage is kept, where pltax kept an arbitrary one per taxon."""

    def select(rank):
        return (
            f"SELECT {literal(rank)} AS rank, {taxon_value('lin', rank)} AS taxon, "
            f"{scrub_below('lin', rank)} AS lin FROM gtdb_lineage"
        )

    con.execute(
        f"""CREATE TABLE monophyletic AS
        SELECT DISTINCT c.rank, c.taxon, c.lin
        FROM ({each_rank(select)}) c
        ANTI JOIN polyphyly p ON p.rank = c.rank AND p.taxon = c.taxon AND p.is_poly
        WHERE c.taxon IS NOT NULL"""
    )


def _build_ltp_taxa(con):
    """ltp_taxa(id, rank, taxon): each LTP record's taxon at each rank it has, and
    where its name has two forms (ltp_name_forms), each form's species and genus: a
    record can have two taxa at species and at genus."""

    def select(rank):
        return (
            f"SELECT id, {literal(rank)} AS rank, {taxon_value('lin', rank)} AS taxon "
            "FROM ltp_lineage"
        )

    con.execute(
        f"""CREATE TABLE ltp_taxa AS
        SELECT id, rank, taxon FROM ({each_rank(select)}) WHERE taxon IS NOT NULL
        UNION
        SELECT id, {literal(SPECIES)}, name FROM ltp_name_forms
        UNION
        SELECT id, {literal(GENUS)}, genus FROM ltp_name_forms"""
    )


def _build_candidates(con):
    """exact_candidates(id, rank, method, lin, n_alternatives): every GTDB lineage
    each LTP record could take, at every rank, by either method.

    exact: the record's taxon is a monophyletic GTDB taxon. ncbi_synonym: an NCBI
    taxon whose rank name equals the rank and which has the record's taxon as a name,
    of any class, also has another name at that rank that is a monophyletic GTDB
    taxon. The record's own name is left out: through it the synonym path would only
    find the exact match again. n_alternatives counts the distinct lineages of the
    record at that rank by that method."""
    con.execute(
        """CREATE TABLE exact_candidates AS
        WITH matched AS (
            SELECT t.id, t.rank, 'exact' AS method, m.lin
            FROM ltp_taxa t
            JOIN monophyletic m ON m.rank = t.rank AND m.taxon = t.taxon
            UNION
            SELECT t.id, t.rank, 'ncbi_synonym' AS method, m.lin
            FROM ltp_taxa t
            JOIN ncbi_names a ON a.name = t.taxon AND a.rank = t.rank
            JOIN ncbi_names b
              ON b.taxid = a.taxid AND b.rank = t.rank AND b.name <> t.taxon
            JOIN monophyletic m ON m.rank = t.rank AND m.taxon = b.name
        )
        SELECT id, rank, method, lin,
               count(*) OVER (PARTITION BY id, rank, method) AS n_alternatives
        FROM matched"""
    )


def _build_assignment(con):
    """exact_assignment(id, rank, method, lin, n_alternatives): each LTP record's
    candidates at its most specific rank, exact before ncbi_synonym there, reduced to
    the lineage whose GG2 string sorts first (then the smallest struct). A record with
    no candidate has no row."""
    con.execute(
        f"""CREATE TABLE exact_assignment AS
        WITH winning AS (
            SELECT * FROM exact_candidates
            QUALIFY dense_rank() OVER (
                PARTITION BY id
                ORDER BY list_position({RANK_LIST}, rank) DESC,
                         method = 'ncbi_synonym'
            ) = 1
        )
        SELECT id, rank, method,
               first(lin ORDER BY {format_gg2("lin")}, lin) AS lin,
               any_value(n_alternatives) AS n_alternatives
        FROM winning
        GROUP BY id, rank, method"""
    )


def _log_assignment(con):
    """Log how many records each rank and method assigned, how many of them were
    ambiguous, and how many records are left unassigned, most specific rank first,
    as pltax logged per rank."""
    rows = con.execute(
        f"""SELECT rank, method, count(*), count(*) FILTER (n_alternatives > 1)
        FROM exact_assignment GROUP BY rank, method
        ORDER BY list_position({RANK_LIST}, rank) DESC, method"""
    ).fetchall()
    for rank, method, n, ambiguous in rows:
        log.info(
            "exact pass: %s %s: %d LTP records, %d ambiguous",
            rank,
            method,
            n,
            ambiguous,
        )
    records, assigned = con.execute(
        "SELECT (SELECT count(*) FROM ltp_lineage), "
        "(SELECT count(*) FROM exact_assignment)"
    ).fetchone()
    log.info("exact pass: %d of %d LTP records unassigned", records - assigned, records)


def exact_pass(con):
    """Match every LTP record to GTDB by name, as pltax's exact pass did, creating the
    tables listed in the module docstring."""
    _check_inputs(con)
    build_polyphyly(con, "gtdb_lineage", "polyphyly")
    _build_monophyletic(con)
    _build_ltp_taxa(con)
    _build_candidates(con)
    _build_assignment(con)
    _log_assignment(con)
