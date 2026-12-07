"""LTP's per-record corrections: spelling fixes, renamings and lineage fixes, each
stating the value it expects and checked against the inputs at every build.

The corrections file has one JSON object per line, with exactly the keys accession,
kind, original, corrected, ncbi_taxid and evidence. kind is 'spelling' or 'renaming',
which correct the species name, or 'lineage', which corrects the lineage without the
species. original is the value expected in LTP, after its whitespace is normalized.
ncbi_taxid is the taxid whose scientific name confirms a corrected species name, and
null for a lineage fix. evidence says why the correction was made.

Each correction has one outcome:
- not in input: LTP has no record with the accession;
- already corrected: the record has the corrected value, and for a renaming the
  corrected genus in its lineage;
- stale: the record has another value than original. The build fails, naming them;
- no evidence: the inputs don't confirm it. It is skipped, with a warning;
- applied.

The evidence: a spelling fix's corrected name is NCBI's scientific name for its taxid,
or a species in GTDB; a renaming's is both; a lineage fix only removes empty ranks
and ranks repeating the one before them.

follow_current_names then gives a record whose binomial names another genus than its
lineage the binomial's genus, where the binomial is NCBI's scientific name and the
epithet under the lineage's genus isn't, and records both forms of such names in
ltp_name_forms.
"""

import logging
from importlib.resources import files

import duckdb

from miintax.constants import GENUS, RANKS, SCIENTIFIC, SPECIES
from miintax.lineage import (
    field,
    lineage_struct,
    scrub_below,
    taxon_value,
    trim,
    written_genus,
    written_species,
)
from miintax.sources import build_ltp_lineage, fetched, ltp_records, record_input
from miintax.sql import literal, path_literal

log = logging.getLogger(__name__)

# The corrections miintax ships, checked against LTP 10_2024, GTDB r232 and an NCBI
# taxdump when they were written.
LTP_CORRECTIONS = str(files("miintax") / "data" / "ltp-corrections.ndjson")

KEYS = ("accession", "kind", "original", "corrected", "ncbi_taxid", "evidence")
_TEXT_KEYS = ("accession", "kind", "original", "corrected", "evidence")
KINDS = ("spelling", "renaming", "lineage")
OUTCOMES = ("applied", "already corrected", "not in input", "no evidence")

# The ranks above the genus, as a lineage's leading fields.
_ABOVE_GENUS = RANKS.index(GENUS)


def _list(values):
    return "[" + ", ".join(literal(v) for v in values) + "]"


def _genus(name):
    """SQL for the genus of species name name: its first word."""
    return f"split_part({name}, ' ', 1)"


def _above_genus(lineage):
    """SQL for the ranks of lineage string lineage above its genus, as a string."""
    return f"array_to_string(string_split({lineage}, ';')[1:{_ABOVE_GENUS}], ';')"


def _cleaned(lineage):
    """SQL for lineage string lineage without its empty ranks, and without any rank
    repeating the one before it."""
    parts = f"list_filter(string_split({lineage}, ';'), lambda part: part <> '')"
    return (
        f"array_to_string(list_filter({parts}, "
        f"lambda part, i: i = 1 OR part <> {parts}[i - 1]), ';')"
    )


def _problem(j):
    """SQL for what is wrong with JSON value j as a correction, NULL if nothing."""
    keys = f"json_keys({j})"
    missing = f"list_filter({_list(KEYS)}, lambda k: NOT list_contains({keys}, k))"
    unknown = f"list_filter({keys}, lambda k: NOT list_contains({_list(KEYS)}, k))"
    text = " OR ".join(
        f"coalesce(json_type({j}, '$.{k}') <> 'VARCHAR' "
        f"OR json_extract_string({j}, '$.{k}') = '', true)"
        for k in _TEXT_KEYS
    )
    kind = f"json_extract_string({j}, '$.kind')"
    original = f"json_extract_string({j}, '$.original')"
    corrected = f"json_extract_string({j}, '$.corrected')"
    taxid = f"json_type({j}, '$.ncbi_taxid')"
    return f"""CASE
        WHEN {j} IS NULL THEN 'not JSON'
        WHEN json_type({j}) <> 'OBJECT' THEN 'not a JSON object'
        WHEN len({missing}) > 0
            THEN 'missing ' || array_to_string({missing}, ', ')
        WHEN len({unknown}) > 0
            THEN 'unknown ' || array_to_string({unknown}, ', ')
        WHEN {text} THEN 'accession, kind, original, corrected and evidence must be '
            || 'text, not empty'
        WHEN NOT list_contains({_list(KINDS)}, {kind})
            THEN 'unknown kind ' || {kind}
        WHEN {kind} = 'lineage' AND {taxid} <> 'NULL'
            THEN 'a lineage fix has no ncbi_taxid'
        WHEN {kind} <> 'lineage' AND NOT coalesce({taxid} IN ('BIGINT', 'UBIGINT')
             AND TRY_CAST(json_extract({j}, '$.ncbi_taxid') AS BIGINT) > 0, false)
            THEN 'ncbi_taxid must be a taxid, a positive integer'
        WHEN {kind} <> 'lineage'
             AND (NOT contains({original}, ' ') OR NOT contains({corrected}, ' '))
            THEN 'a species name has a genus and an epithet'
        WHEN {kind} = 'spelling' AND {_genus(original)} <> {_genus(corrected)}
            THEN 'a spelling fix keeps the genus'
        WHEN {original} = {corrected} THEN 'original and corrected are the same'
    END"""


def _read(con, path, name=None):
    """Create ltp_correction_records(line, accession, kind, original, corrected,
    ncbi_taxid, evidence) from the corrections file at path, raising ValueError, naming
    the lines, unless every line is a well-formed correction and no accession has two.
    name, if given, names the file in errors in place of path."""
    where = f"LTP corrections {path if name is None else name}"
    try:
        # read_text gives no row for a missing file; path is escaped, so its glob
        # matches only itself.
        named = con.execute(
            f"SELECT count(*) FROM read_text({path_literal(path)})"
        ).fetchone()[0]
    except duckdb.Error as error:
        raise ValueError(f"cannot read {where}: {error}") from error
    if named != 1:
        raise ValueError(f"cannot read {where}: it names {named} files, not one")
    try:
        con.execute(
            f"""CREATE TEMP TABLE ltp_correction_lines AS
            WITH text AS (
                SELECT string_split(content, chr(10)) AS lines
                FROM read_text({path_literal(path)})
            ),
            numbered AS (
                SELECT {trim("unnest(lines)")} AS text,
                       unnest(generate_series(1, len(lines))) AS line
                FROM text
            )
            SELECT line, CASE WHEN json_valid(text) THEN text::JSON END AS j
            FROM numbered WHERE text <> ''"""
        )
    except duckdb.Error as error:
        raise ValueError(f"cannot read {where}: {error}") from error
    try:
        problems = con.execute(
            f"""SELECT line, problem FROM (
                SELECT line, {_problem("j")} AS problem FROM ltp_correction_lines)
            WHERE problem IS NOT NULL ORDER BY line"""
        ).fetchall()
        if problems:
            raise ValueError(
                f"{where}: "
                + "; ".join(f"line {line}: {problem}" for line, problem in problems)
            )
        values = ", ".join(
            f"json_extract_string(j, '$.{k}') AS {k}" for k in KEYS if k != "ncbi_taxid"
        )
        con.execute(
            f"""CREATE TEMP TABLE ltp_correction_records AS
            SELECT line, {values},
                   json_extract(j, '$.ncbi_taxid')::BIGINT AS ncbi_taxid
            FROM ltp_correction_lines"""
        )
    finally:
        con.execute("DROP TABLE ltp_correction_lines")
    twice = con.execute(
        """SELECT accession, list(line ORDER BY line) FROM ltp_correction_records
        GROUP BY accession HAVING count(*) > 1 ORDER BY accession"""
    ).fetchall()
    if twice:
        raise ValueError(
            f"{where}: an accession may have only one correction: "
            + "; ".join(
                f"{accession} on lines {', '.join(map(str, lines))}"
                for accession, lines in twice
            )
        )


def _judge(con):
    """Create ltp_corrections(accession, kind, original, corrected, found, ncbi, gtdb,
    outcome) from ltp_correction_records, LTP's normalized records, ncbi_names and
    gtdb_lineage."""
    gtdb_species = taxon_value("lin", SPECIES)
    corrected_species = (
        f"{_genus('c.corrected')} || ' ' || split_part(c.corrected, ' ', 2)"
    )
    con.execute(
        f"""CREATE TABLE ltp_corrections AS
        WITH ltp AS ({ltp_records()}),
        gtdb_species AS (
            SELECT DISTINCT {gtdb_species} AS name FROM gtdb_lineage
        ),
        found AS (
            SELECT c.*, l.accession IS NOT NULL AS present,
                   CASE c.kind WHEN 'lineage' THEN l.lineage ELSE l.species END
                       AS found,
                   {field("l.lineage", GENUS)} AS lineage_genus
            FROM ltp_correction_records c LEFT JOIN ltp l USING (accession)
        ),
        checked AS (
            SELECT c.*,
                CASE WHEN c.kind <> 'lineage' THEN EXISTS (
                    SELECT 1 FROM ncbi_names n
                    WHERE n.taxid = c.ncbi_taxid AND n.name_class = {literal(SCIENTIFIC)}
                      AND n.name = c.corrected) END AS ncbi,
                CASE WHEN c.kind <> 'lineage' THEN EXISTS (
                    SELECT 1 FROM gtdb_species g WHERE g.name = {corrected_species})
                    END AS gtdb
            FROM found c
        )
        SELECT accession, kind, original, corrected, found, ncbi, gtdb,
            CASE
                WHEN NOT present THEN 'not in input'
                WHEN found = corrected AND (kind <> 'renaming'
                     OR lineage_genus = {_genus("corrected")})
                    THEN 'already corrected'
                WHEN found IS DISTINCT FROM original OR (kind = 'renaming'
                     AND lineage_genus IS DISTINCT FROM {_genus("original")})
                    THEN 'stale'
                WHEN kind = 'spelling' AND NOT (ncbi OR gtdb) THEN 'no evidence'
                WHEN kind = 'renaming' AND NOT (ncbi AND gtdb) THEN 'no evidence'
                WHEN kind = 'lineage' AND corrected <> {_cleaned("original")}
                    THEN 'no evidence'
                ELSE 'applied'
            END AS outcome
        FROM checked ORDER BY line"""
    )


def _confirms(source, confirmed):
    return f"{source} {'confirms' if confirmed else 'does not confirm'} it"


def _report(con, path):
    """Warn of each correction without evidence, and raise ValueError, naming every
    stale correction, if there is one."""
    for accession, kind, original, corrected, ncbi, gtdb in con.execute(
        "SELECT accession, kind, original, corrected, ncbi, gtdb FROM ltp_corrections "
        "WHERE outcome = 'no evidence' ORDER BY accession"
    ).fetchall():
        if kind == "lineage":
            why = "it removes more than empty and repeated ranks"
        else:
            why = f"{_confirms('NCBI', ncbi)}, {_confirms('GTDB', gtdb)}"
        log.warning(
            "ltp_corrections: %s skipped, no evidence for the %s %r -> %r: %s",
            accession,
            kind,
            original,
            corrected,
            why,
        )
    stale = con.execute(
        f"""SELECT c.accession, c.kind, c.found, c.original,
                  {field("l.lineage", GENUS)}
        FROM ltp_corrections c JOIN ({ltp_records()}) l USING (accession)
        WHERE c.outcome = 'stale' ORDER BY c.accession"""
    ).fetchall()
    if stale:
        described = []
        for accession, kind, found, original, genus in stale:
            if kind == "renaming":
                described.append(
                    f"{accession} has {found!r} in genus {genus!r}, expected "
                    f"{original!r} in genus {original.split(' ')[0]!r}"
                )
            else:
                described.append(f"{accession} has {found!r}, expected {original!r}")
        raise ValueError(
            f"LTP corrections {path} no longer match LTP; update or remove them: "
            + "; ".join(described)
        )


def _apply(con):
    """Set the applied corrections in ltp_lineage. A renaming moves the record to the
    corrected genus: the ranks above it are those of LTP's records of that genus, when
    they all agree, and the record's own otherwise."""
    genus = _genus("c.corrected")
    corrected = f"""
        WITH ltp AS ({ltp_records()}),
        placed AS (
            SELECT {field("lineage", GENUS)} AS genus,
                   any_value({_above_genus("lineage")}) AS above
            FROM ltp GROUP BY 1
            HAVING count(DISTINCT {_above_genus("lineage")}) = 1
        )
        SELECT l.accession,
            CASE c.kind WHEN 'lineage' THEN l.species ELSE c.corrected END AS species,
            CASE c.kind
                WHEN 'lineage' THEN c.corrected
                WHEN 'renaming'
                    THEN coalesce(p.above, {_above_genus("l.lineage")}) || ';' || {genus}
                ELSE l.lineage
            END AS lineage
        FROM ltp_corrections c JOIN ltp l USING (accession)
        LEFT JOIN placed p ON p.genus = {genus}
        WHERE c.outcome = 'applied'"""
    build_ltp_lineage(con, corrected, target="ltp_corrected")
    try:
        con.execute(
            """UPDATE ltp_lineage SET lineage = c.lineage, lin = c.lin
            FROM ltp_corrected c WHERE ltp_lineage.id = c.id"""
        )
    finally:
        con.execute("DROP TABLE ltp_corrected")


def correct_ltp(con, path=LTP_CORRECTIONS):
    """Apply the corrections file at path to ltp_lineage, which load_ltp built.

    Needs ltp_raw, ltp_lineage, ncbi_names and gtdb_lineage. Creates
    ltp_corrections(accession, kind, original, corrected, found, ncbi, gtdb, outcome):
    each correction, the value LTP has, whether NCBI and GTDB confirm it (NULL for a
    lineage fix), and its outcome; and ltp_correction_evidence(accession, evidence),
    why each was made. Raises ValueError for a malformed file or a stale correction,
    naming them; ltp_corrections stays, for inspection. The file is recorded in
    build_inputs."""
    with fetched(con, path) as copy:
        try:
            _read(con, copy, name=path)
            _judge(con)
            con.execute(
                "CREATE TABLE ltp_correction_evidence AS "
                "SELECT accession, evidence FROM ltp_correction_records ORDER BY line"
            )
        finally:
            con.execute("DROP TABLE IF EXISTS ltp_correction_records")
        record_input(con, "LTP corrections", path, path, copy=copy)
    _report(con, path)
    _apply(con)
    counts = dict(
        con.execute(
            "SELECT outcome, count(*) FROM ltp_corrections GROUP BY outcome"
        ).fetchall()
    )
    for outcome in OUTCOMES:
        log.info("ltp_corrections: %s: %d", outcome, counts.get(outcome, 0))


def follow_current_names(con):
    """Give each LTP record whose binomial names another genus than its lineage the
    genus of its current name, where LTP supplies it.

    LTP gives such a name two forms: the binomial as written, and its epithet under
    the lineage's genus. Neither is always the current one. Where NCBI's scientific
    name is the binomial as written and not the lineage's form, the lineage's genus is
    stale or misspelled, and ltp_lineage's lin takes the binomial's genus, with the
    ranks above it of LTP's other records of that genus where they all agree, as a
    renaming does; LTP's lineage string is kept. Otherwise the lineage's form is current, and nothing
    changes.

    Needs ltp_lineage and ncbi_names. Creates ltp_name_forms(id, form, name, genus,
    ncbi_status, current): for each record with two forms, each form ('written' or
    'lineage'), the species as matched (the genus's base name and the epithet's first
    word), its genus's base name, NCBI's status of it ('scientific name', 'other name'
    or 'unknown') and whether it is the current one. The passes match, link and name
    a record by both forms."""
    con.execute(
        f"""CREATE TABLE ltp_name_forms AS
        WITH forms AS (
            SELECT id, 'written' AS form, {written_species("lin")} AS name,
                   {written_genus("lin")} AS genus
            FROM ltp_lineage
            UNION ALL
            SELECT id, 'lineage', {taxon_value("lin", SPECIES)},
                   {taxon_value("lin", GENUS)}
            FROM ltp_lineage
        ),
        two AS (
            SELECT * FROM forms
            WHERE id IN (SELECT id FROM forms GROUP BY id
                         HAVING count(DISTINCT name) = 2)
        ),
        known AS (
            SELECT name, bool_or(name_class = {literal(SCIENTIFIC)}) AS scientific
            FROM ncbi_names
            WHERE rank = {literal(SPECIES)} AND name IN (SELECT name FROM two)
            GROUP BY name
        ),
        judged AS (
            SELECT t.*,
                   CASE WHEN k.scientific THEN {literal(SCIENTIFIC)}
                        WHEN k.name IS NOT NULL THEN 'other name'
                        ELSE 'unknown' END AS ncbi_status
            FROM two t LEFT JOIN known k USING (name)
        )
        SELECT id, form, name, genus, ncbi_status,
               (form = 'written') = (
                   bool_or(form = 'written' AND ncbi_status = {literal(SCIENTIFIC)})
                       OVER (PARTITION BY id)
                   AND NOT bool_or(form = 'lineage'
                                   AND ncbi_status = {literal(SCIENTIFIC)})
                       OVER (PARTITION BY id)
               ) AS current
        FROM judged"""
    )
    # The genus's ranks above it come from LTP's other records of the genus where they
    # all agree, as for a renaming; otherwise the record keeps its own.
    above = scrub_below("lin", RANKS[RANKS.index(GENUS) - 1])
    placed = "coalesce(c.above, l.lin)"
    lineage = {r: f"{placed}[{literal(r)}]" for r in RANKS[: RANKS.index(GENUS)]}
    lineage |= {GENUS: "c.genus", SPECIES: f"l.lin[{literal(SPECIES)}]"}
    con.execute(
        f"""UPDATE ltp_lineage l
        SET lin = {lineage_struct(lineage)}
        FROM (
            SELECT f.id, f.genus, p.above
            FROM ltp_name_forms f
            LEFT JOIN (
                SELECT {taxon_value("lin", GENUS)} AS genus,
                       any_value({above}) AS above
                FROM ltp_lineage
                GROUP BY 1
                HAVING count(DISTINCT {above}) = 1
            ) p USING (genus)
            WHERE f.form = 'written' AND f.current
        ) c
        WHERE c.id = l.id"""
    )
    forms, followed = con.execute(
        "SELECT count(DISTINCT id), count(*) FILTER (form = 'written' AND current) "
        "FROM ltp_name_forms"
    ).fetchone()
    log.info("ltp_name_forms: %d LTP records whose name has two forms", forms)
    log.info(
        "ltp_name_forms: lineage genus follows the binomial as written: %d", followed
    )
