"""The outputs: the taxonomy tables, provenance, and the two files tax2tree reads.

taxonomy_primary holds every tree tip that is an LTP record or a GTDB genome: an LTP
record with its final lineage, a genome with its own; and every tip an override gives a
lineage, with that lineage, in place of any other. taxonomy_secondary holds the LTP
records whose final lineage stops above species, completed from LTP's own lineage, as
one taxonomy with the primary file's:
- each missing rank is filled with the base name from LTP's own lineage, without a
  suffix;
- where a filled label, as written, is one GTDB uses at its rank, the most specific
  such label is the anchor: the line takes GTDB's lineage down to it, suffixes
  included, and LTP's names below it, which GTDB doesn't use. So a label GTDB uses
  keeps the one parent GTDB gives it, and a genus or species GTDB has no genome of
  keeps its LTP name;
- a filled genus that GTDB has only in suffixed pieces (gK_A and gK_B, but no gK)
  takes the one piece whose GTDB lineage the record's final lineage doesn't
  contradict: the piece is the anchor, and the species is written with it (gK_A sN).
  Where the lineage allows several pieces, or none, nothing says which piece the
  record is in, and the genus keeps its LTP name;
- a line whose anchor's GTDB lineage contradicts the record's final lineage is left
  out: LTP's label is somewhere else in GTDB than the evidence puts the record;
- the species is a name published in the line's genus: LTP's binomial where its
  genus is the line's; else the one species GTDB names there with the record's
  epithet; else NCBI's scientific name or synonym there for the record's taxon. With
  none, the line is left out, rather than coin a binomial from LTP's epithet and the
  line's genus;
- only the lines this completes are kept;
- an overridden record has no line: the line completed the lineage the override
  replaced.
Both tables are restricted to tree tips, and have miint's lineage columns (domain to
species as bare names, GTDB suffixes kept, the species as a binomial; strain always
NULL), plus id and the GG2 lineage string. provenance says how each primary record got
its lineage, by method 'override' for an overridden tip, whose source is 'ltp', 'gtdb'
or, for a tip no input has a record of, 'tree'. gtdb_labels, secondary_fill and
secondary_names are kept for inspection.

The files are <prefix>.primary.tsv and <prefix>.secondary.tsv: one 'id<TAB>lineage'
line per row, no header, sorted by lineage and then by id. This is the format pltax
wrote, except that it left the order of tied lineages arbitrary. The view lines holds
the lines of both, and the outputs' invariants are checked on it before anything is
written.
"""

import logging

import duckdb

from miintax.constants import (
    GENUS,
    LINEAGE_FIELDS,
    RANKS,
    SCIENTIFIC,
    SPECIES,
    SYNONYM,
    TAGS,
)
from miintax.invariants import check_invariants, check_lines, enforce_invariants
from miintax.lineage import (
    RANK_LIST,
    at_rank,
    bare_names,
    base,
    conflicts,
    each_rank,
    format_gg2,
    lineage_struct,
    scrub_below,
    suffix,
    taxon_value,
    unsuffixed,
    written_genus,
)
from miintax.overrides import check_override_clades, judge_overrides
from miintax.sql import identifier, literal, path_literal, sample

log = logging.getLogger(__name__)

# The two files, in the order they are written and read.
FILES = ("primary", "secondary")

_TIPS = "SELECT name FROM tree WHERE is_tip"

# tax2tree splits on tabs and lines, and doesn't unquote: a field holding any of these
# would be quoted by the writer, and misread.
_UNWRITABLE = r'[\t\n\r"]'


def _taxonomy(lin):
    """The taxonomy columns of struct lin, after id."""
    names = bare_names(lin)
    ranks = ", ".join(f"{names[rank]} AS {identifier(rank)}" for rank in RANKS)
    return f"{ranks}, NULL::VARCHAR AS strain, {format_gg2(lin)} AS lineage"


def _filled(final, own):
    """Struct final with each NULL rank taken from struct own without its GTDB
    suffix: a suffix names a piece of GTDB's taxon, which LTP's name doesn't place
    the record in."""
    return lineage_struct(
        {
            rank: f"coalesce(({final})[{literal(rank)}], "
            f"{unsuffixed(f'({own})[{literal(rank)}]', rank)})"
            for rank in RANKS
        }
    )


def _any_rank_null(lin, ranks=RANKS):
    """SQL true when struct lin lacks any of ranks, as an all-NULL or NULL struct
    does."""
    return " OR ".join(f"({lin})[{literal(rank)}] IS NULL" for rank in ranks)


def _build_gtdb_labels(con):
    """gtdb_labels(rank, label, lin): each label GTDB uses at each rank, as a GG2 line
    writes it without the tag (the suffix kept; at species, genus and epithet), and its
    GTDB lineage cut below it. Raise ValueError, naming the labels, if GTDB gives a
    label more than one lineage above it: the anchor relies on there being one."""
    names = bare_names("lin")

    def select(rank):
        return (
            f"SELECT {literal(rank)} AS rank, {names[rank]} AS label, "
            f"{scrub_below('lin', rank)} AS lin FROM gtdb_lineage"
        )

    con.execute(
        f"""CREATE TABLE gtdb_labels AS
        SELECT DISTINCT rank, label, lin FROM ({each_rank(select)})
        WHERE label IS NOT NULL"""
    )
    tag = at_rank("rank", lambda r: literal(TAGS[r]))
    repeated = sample(
        con,
        f"""SELECT {tag} || label AS label FROM gtdb_labels
        GROUP BY rank, label HAVING count(*) > 1 ORDER BY label""",
    )
    if repeated:
        raise ValueError(
            "GTDB gives these labels more than one lineage above them, so the "
            f"secondary file can't take GTDB's lineage for them: {repeated}"
        )


def _anchored(anchor):
    """Struct n.lin, GTDB's lineage for the anchor, down to rank anchor, suffixes
    included; then struct f.lin, the filled line, below it."""
    above = RANKS[: RANKS.index(anchor) + 1]
    return lineage_struct(
        {
            rank: f"{'n' if rank in above else 'f'}.lin[{literal(rank)}]"
            for rank in RANKS
        }
    )


def _only_in_pieces(genus):
    """SQL true when GTDB has genus, a base name, only in suffixed pieces: it uses
    gK_A or gK_B as a genus label, but not gK. genus must name its table: inside, an
    unqualified lin is gtdb_labels' own."""
    rank = literal(GENUS)
    return (
        f"NOT EXISTS (SELECT 1 FROM gtdb_labels w "
        f"WHERE w.rank = {rank} AND w.label = {genus}) "
        f"AND EXISTS (SELECT 1 FROM gtdb_labels w "
        f"WHERE w.rank = {rank} AND {taxon_value('w.lin', GENUS)} = {genus})"
    )


def _build_secondary_fill(con):
    """secondary_fill(id, lin, anchor, piece, in_pieces, left_out): each LTP record
    whose final lineage lacks a rank, its line completed from LTP and anchored to GTDB
    as the module docstring says, the anchor's rank (NULL without one), whether the
    anchor is the one piece of a split genus that the final lineage allows, whether the
    genus is filled from LTP and GTDB has it only in suffixed pieces, and whether the
    line is left out because the anchor's GTDB lineage contradicts the final
    lineage."""
    names = bare_names("lin")
    genus = literal(GENUS)

    def select(rank):
        return (
            f"SELECT id, {literal(rank)} AS rank, {names[rank]} AS label "
            f"FROM filled WHERE final[{literal(rank)}] IS NULL"
        )

    con.execute(
        f"""CREATE TABLE secondary_fill AS
        WITH completed AS (
            SELECT a.id, a.lin AS final, {_filled("a.lin", "l.lin")} AS lin
            FROM ltp_assignment a JOIN ltp_lineage l ON l.id = a.id
            WHERE {_any_rank_null("a.lin")}
        ),
        filled AS (
            SELECT c.*,
                   c.final[{genus}] IS NULL
                   AND {_only_in_pieces(f"c.lin[{genus}]")} AS in_pieces
            FROM completed c
        ),
        labelled AS ({each_rank(select)}),
        written AS (
            SELECT x.id, x.rank, g.lin, false AS piece
            FROM labelled x
            JOIN gtdb_labels g ON g.rank = x.rank AND g.label = x.label
        ),
        pieces AS (
            SELECT f.id, {genus} AS rank, any_value(g.lin) AS lin, true AS piece
            FROM filled f
            JOIN gtdb_labels g
              ON g.rank = {genus}
             AND {taxon_value("g.lin", GENUS)} = {taxon_value("f.lin", GENUS)}
            WHERE f.in_pieces
              AND NOT coalesce({conflicts("f.final", "g.lin")}, false)
            GROUP BY f.id
            HAVING count(*) = 1
        ),
        anchors AS (
            SELECT * FROM (SELECT * FROM written UNION ALL SELECT * FROM pieces)
            QUALIFY row_number() OVER (
                PARTITION BY id ORDER BY list_position({RANK_LIST}, rank) DESC
            ) = 1
        )
        SELECT f.id,
               CASE WHEN n.id IS NULL THEN f.lin
                    ELSE {at_rank("n.rank", _anchored)} END AS lin,
               n.rank AS anchor,
               coalesce(n.piece, false) AS piece,
               f.in_pieces,
               coalesce({conflicts("f.final", "n.lin")}, false) AS left_out
        FROM filled f LEFT JOIN anchors n USING (id)"""
    )


def _name_secondary_species(con):
    """Give each secondary_fill row's species a published name in its line's genus,
    or none, creating secondary_names(id, written, line_genus, source, name): LTP's
    binomial, the base name of the line's genus, where the name comes from, and the
    name.

    The source is the first that has one: 'LTP', the binomial itself where its genus
    is the line's, GTDB's suffix aside; 'GTDB', the one species GTDB names in the
    line's genus, suffix included, with the record's epithet and no epithet suffix, so
    the tip and GTDB's genomes of that species carry one name; 'NCBI', a two-word name
    in the line's genus of the NCBI taxa the record's name finds (ltp_name_taxa): its
    scientific name, else a synonym, which miint reads as a species. Otherwise 'none':
    nobody has published the species in that genus, and a binomial written there
    would be coined, so the line goes. The species is still written with the line's
    genus."""
    genus, species = literal(GENUS), literal(SPECIES)
    published = ", ".join(literal(c) for c in (SCIENTIFIC, SYNONYM))
    con.execute(
        f"""CREATE TABLE secondary_names AS
        WITH lines AS (
            SELECT f.id, l.lin[{species}] AS written, f.lin[{genus}] AS genus_label,
                   {taxon_value("f.lin", GENUS)} AS line_genus,
                   {written_genus("l.lin")} AS written_genus,
                   split_part({base(f"l.lin[{species}]", SPECIES)}, ' ', 1) AS epithet
            FROM secondary_fill f JOIN ltp_lineage l ON l.id = f.id
            WHERE f.lin[{species}] IS NOT NULL
        ),
        gtdb AS (
            SELECT l.id, min(g.lin[{species}]) AS name,
                   count(DISTINCT g.lin[{species}]) AS n
            FROM lines l
            JOIN gtdb_lineage g
              ON g.lin[{genus}] = l.genus_label
             AND split_part({base(f"g.lin[{species}]", SPECIES)}, ' ', 1) = l.epithet
             AND {suffix(f"g.lin[{species}]", SPECIES)} IS NULL
            GROUP BY l.id
        ),
        ncbi AS (
            SELECT l.id, n.name
            FROM lines l
            JOIN ltp_name_taxa t ON t.id = l.id
            JOIN ncbi_names n ON n.taxid = t.taxid AND n.rank = {species}
            WHERE n.name_class IN ({published})
              AND len(string_split(n.name, ' ')) = 2
              AND split_part(n.name, ' ', 1) = l.line_genus
              AND gtdb_species_label(n.name) IS NOT NULL
            QUALIFY row_number() OVER (
                PARTITION BY l.id
                ORDER BY n.name_class <> {literal(SCIENTIFIC)}, n.name
            ) = 1
        ),
        named AS (
            SELECT l.id, l.written, l.line_genus,
                   CASE WHEN l.written_genus = l.line_genus THEN 'LTP'
                        WHEN g.n = 1 THEN 'GTDB'
                        WHEN c.name IS NOT NULL THEN 'NCBI'
                        ELSE 'none' END AS source,
                   g.name AS gtdb_name, c.name AS ncbi_name
            FROM lines l LEFT JOIN gtdb g USING (id) LEFT JOIN ncbi c USING (id)
        )
        SELECT id, written, line_genus, source,
               CASE source WHEN 'LTP' THEN written
                           WHEN 'GTDB' THEN gtdb_name
                           WHEN 'NCBI' THEN ncbi_name END AS name
        FROM named"""
    )
    con.execute(
        f"""UPDATE secondary_fill f SET lin = struct_update(f.lin, {SPECIES} := n.name)
        FROM secondary_names n WHERE n.id = f.id AND n.source <> 'LTP'"""
    )


def build_outputs(con):
    """Create taxonomy_primary, taxonomy_secondary and provenance from ltp_assignment,
    gtdb_lineage, ltp_lineage, ltp_name_taxa, ncbi_names and tree, with gtdb_labels,
    secondary_fill and secondary_names; apply the overrides in override_records,
    checked against the tables before and after (overrides.py), with override_tips
    and override_clades; then check the tables (check_outputs)."""
    con.execute(
        f"""CREATE TABLE taxonomy_primary AS
        WITH records AS (
            SELECT id, lin FROM ltp_assignment
            UNION ALL
            SELECT id, lin FROM gtdb_lineage
        )
        SELECT id, {_taxonomy("lin")} FROM records WHERE id IN ({_TIPS})"""
    )
    _build_gtdb_labels(con)
    _build_secondary_fill(con)
    _name_secondary_species(con)
    con.execute(
        f"""CREATE TABLE taxonomy_secondary AS
        SELECT id, {_taxonomy("lin")} FROM secondary_fill
        WHERE NOT left_out AND NOT ({_any_rank_null("lin")}) AND id IN ({_TIPS})"""
    )
    judge_overrides(con)
    _apply_overrides(con)
    check_override_clades(con)
    con.execute(
        """CREATE TABLE provenance AS
        WITH kept AS (
            SELECT id FROM taxonomy_primary
            WHERE id NOT IN (SELECT id FROM override_tips)
        )
        SELECT id, 'ltp' AS source, method, rank, n_alternatives, matched_gtdb_id
        FROM ltp_assignment WHERE id IN (SELECT id FROM kept)
        UNION ALL
        SELECT id, 'gtdb', NULL, NULL, NULL, NULL
        FROM gtdb_lineage WHERE id IN (SELECT id FROM kept)
        UNION ALL
        SELECT id, source, 'override', rank, NULL, NULL FROM override_tips"""
    )
    _log_outputs(con)
    check_outputs(con)


def _apply_overrides(con):
    """Give each tip in override_tips its override's lineage in taxonomy_primary, in
    place of any other, and take it out of taxonomy_secondary."""
    con.execute(
        "DELETE FROM taxonomy_primary WHERE id IN (SELECT id FROM override_tips)"
    )
    con.execute(
        f"""INSERT INTO taxonomy_primary
        SELECT id, {_taxonomy("lin")} FROM override_tips ORDER BY line"""
    )
    con.execute(
        "DELETE FROM taxonomy_secondary WHERE id IN (SELECT id FROM override_tips)"
    )


def check_outputs(con):
    """Create the views lines(file, id, lineage) and line_taxa(file, id, lineage,
    domain ... strain) of taxonomy_primary and taxonomy_secondary, and
    invariant_violations, checking the invariants on the rank columns the build would
    give tax2tree, not on its lines read back."""
    fields = ", ".join(identifier(name) for name in LINEAGE_FIELDS)
    for view, columns in (
        ("lines", "id, lineage"),
        ("line_taxa", f"id, lineage, {fields}"),
    ):
        con.execute(
            f"CREATE VIEW {view} AS "
            + " UNION ALL ".join(
                f"SELECT {literal(name)} AS file, {columns} FROM taxonomy_{name}"
                for name in FILES
            )
        )
    check_invariants(con, "line_taxa")


def _log_outputs(con):
    """Log the records in each taxonomy table, by source; the secondary lines anchored
    to a GTDB label, by the anchor's rank, most specific first; of the secondary lines
    whose genus GTDB has only in suffixed pieces, those that take the one piece their
    lineage allows and those that keep LTP's plain name; the lines left out of the
    secondary file that would otherwise be written; where the secondary lines'
    species names come from; and the lines left out for want of one."""
    for source, n in con.execute(
        "SELECT source, count(*) FROM provenance GROUP BY source ORDER BY source"
    ).fetchall():
        log.info("taxonomy_primary: %d %s records", n, source)
    n = con.execute("SELECT count(*) FROM taxonomy_secondary").fetchone()[0]
    log.info("taxonomy_secondary: %d LTP records", n)
    for rank, n in con.execute(
        f"""SELECT anchor, count(*) FROM secondary_fill
        WHERE anchor IS NOT NULL AND id IN (SELECT id FROM taxonomy_secondary)
        GROUP BY anchor ORDER BY list_position({RANK_LIST}, anchor) DESC"""
    ).fetchall():
        log.info(
            "taxonomy_secondary: lines anchored to a GTDB label at %s: %d", rank, n
        )
    taken, kept = con.execute(
        """SELECT count(*) FILTER (piece), count(*) FILTER (in_pieces AND NOT piece)
        FROM secondary_fill WHERE id IN (SELECT id FROM taxonomy_secondary)"""
    ).fetchone()
    log.info(
        "taxonomy_secondary: lines whose genus takes the one GTDB piece their lineage "
        "allows: %d",
        taken,
    )
    log.info(
        "taxonomy_secondary: lines keeping an LTP genus GTDB has only in pieces: %d",
        kept,
    )
    left_out = con.execute(
        f"""SELECT count(*) FROM secondary_fill
        WHERE left_out AND NOT ({_any_rank_null("lin")}) AND id IN ({_TIPS})"""
    ).fetchone()[0]
    log.info(
        "taxonomy_secondary: lines left out, GTDB placing their LTP label "
        "elsewhere: %d",
        left_out,
    )
    names = dict(
        con.execute(
            """SELECT source, count(*) FROM secondary_names
            WHERE id IN (SELECT id FROM taxonomy_secondary) GROUP BY source"""
        ).fetchall()
    )
    for source in ("LTP", "NCBI", "GTDB"):
        log.info(
            "taxonomy_secondary: lines whose species is named from %s: %d",
            source,
            names.get(source, 0),
        )
    unnamed = con.execute(
        f"""SELECT count(*) FROM secondary_names n JOIN secondary_fill f USING (id)
        WHERE n.source = 'none' AND NOT f.left_out
          AND NOT ({_any_rank_null("f.lin", RANKS[:-1])}) AND f.id IN ({_TIPS})"""
    ).fetchone()[0]
    log.info(
        "taxonomy_secondary: lines left out, no name published in the line's genus: %d",
        unnamed,
    )


def _check_writable(con, table, path):
    """Raise ValueError unless every id and lineage in table can be written unquoted:
    none empty or NULL, and none holding a tab, a line break or a '"'."""
    empty = con.execute(
        f"SELECT count(*) FROM {table} "
        "WHERE coalesce(id, '') = '' OR coalesce(lineage, '') = ''"
    ).fetchone()[0]
    if empty:
        raise ValueError(
            f"cannot write {table} to {path}: {empty} rows have an empty or NULL id "
            "or lineage, which tax2tree would read as data"
        )
    unwritable = sample(
        con,
        f"SELECT id FROM {table} "
        f"WHERE regexp_matches(id, {literal(_UNWRITABLE)}) "
        f"OR regexp_matches(lineage, {literal(_UNWRITABLE)})",
    )
    if unwritable:
        raise ValueError(
            f"cannot write {table} to {path}: these ids, or their lineages, hold a "
            f"tab, a line break or a '\"', which tax2tree can't read: {unwritable}"
        )


def _copy(con, table, path):
    con.execute(
        f"COPY (SELECT id, lineage FROM {table} ORDER BY lineage, id) "
        f"TO {literal(path)} (FORMAT csv, DELIMITER '\t', HEADER false)"
    )


def write_tsv(con, table, path):
    """Write table's id and lineage columns to path, one 'id<TAB>lineage' line per row,
    with no header, sorted by lineage and then by id. Raise ValueError instead, naming
    the ids where it can, if a field couldn't be written unquoted: an empty or NULL id
    or lineage, or one holding a tab, a line break or a '"'."""
    _check_writable(con, table, path)
    _copy(con, table, path)


def write_outputs(con, prefix, allow_violations=False):
    """Write taxonomy_primary to <prefix>.primary.tsv and taxonomy_secondary to
    <prefix>.secondary.tsv. Both tables are checked before either file is written, so
    the files on disk always come from one build.

    While invariant_violations has rows, raise InvariantViolations instead of writing,
    unless allow_violations, which writes the files and logs a warning per violated
    invariant."""
    files = {f"taxonomy_{name}": f"{prefix}.{name}.tsv" for name in FILES}
    for table, path in files.items():
        _check_writable(con, table, path)
    enforce_invariants(con, allow_violations)
    for table, path in files.items():
        _copy(con, table, path)
        n = con.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        log.info("%s: %d lines", path, n)


def read_outputs(con, prefix, table):
    """Create table(file, id, lineage) from <prefix>.primary.tsv and
    <prefix>.secondary.tsv, read exactly as written: every line is an id, a tab and a
    lineage, and nothing is quoted. Raise ValueError, naming the file, if one can't be
    read or has a line without two fields, and naming the ids if a line is malformed
    (check_lines)."""
    con.execute(f"CREATE TABLE {table} (file VARCHAR, id VARCHAR, lineage VARCHAR)")
    for name in FILES:
        path = f"{prefix}.{name}.tsv"
        try:
            con.execute(
                f"""INSERT INTO {table}
                SELECT {literal(name)}, id, lineage
                FROM read_csv({path_literal(path)}, delim = '\t', header = false,
                              quote = '', escape = '', auto_detect = false,
                              columns = {{'id': 'VARCHAR', 'lineage': 'VARCHAR'}})"""
            )
        except duckdb.Error as error:
            raise ValueError(f"cannot read {path}: {error}") from error
    check_lines(con, table)
