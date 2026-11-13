"""Reading the inputs: GTDB metadata and qc_failed, LTP and NCBI names, by path or URL,
plus release shortcuts that download GTDB's and LTP's files once into a cache.

A faithful port of pltax's GTDB and LTP readers. Every read goes through DuckDB. miint
reads GTDB's files, and downloads and caches a GTDB release; LTP's are read by DuckDB,
httpfs handling URLs, and cached as parquet.
"""

import logging
import os
from pathlib import Path

import duckdb

from miintax.constants import RANKS, TAGS
from miintax.lineage import parse_lineages
from miintax.sql import duplicates, identifier, literal, sample

log = logging.getLogger(__name__)

GTDB_BASE = "https://data.gtdb.ecogenomic.org/releases"
# LTP's release API: the listing, and each file at <listing>/<file id>.
LTP_RELEASES = "https://biocom.uib.es/opucheck-backend/api/releases"

# The parquet metadata key recording where a cached file was read from.
_SOURCE_KEY = "miintax_source"

# GTDB's G-id is 'G' plus the nine digits of the assembly accession.
_G_DIGITS = r"_([0-9]{9})\."

# LTP's csv: no header, tab-separated, cp1252. pltax cached it as parquet with these
# column names, and miintax's release cache uses the same layout.
LTP_COLUMNS = (
    "accession_ltp",
    "lineage_ltp_species",
    "lineage_ltp",
    "_unused1",
    "_unused2",
)

# pltax's corrections to LTP lineages, applied in order after the species is appended.
# Each replaces the first match only.
LTP_LINEAGE_FIXES = (
    ("Bdellovibrionota;Bdellovibrionota", "Bdellovibrionota"),  # AJ288899
    ("Actinomycetota;;Thermoleophilia", "Actinomycetota;Thermoleophilia"),  # HQ223108
)
# pltax's whole-lineage replacements. KF303137's lineage lacked its genus; pltax
# replaced it after appending the species, so the record ends at genus.
LTP_LINEAGE_REPLACEMENTS = {
    "KF303137": (
        "Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae;"
        "Aestuariibaculum"
    ),
}


def _create(con, table, query, what):
    """CREATE TABLE table AS query, naming what was being read if DuckDB fails."""
    try:
        con.execute(f"CREATE TABLE {table} AS {query}")
    except duckdb.Error as error:
        raise ValueError(f"cannot read {what}: {error}") from error


def g_accession(x):
    """SQL for the G-id of GTDB accession x, NULL when x has no nine-digit number."""
    return f"nullif('G' || regexp_extract({x}, {literal(_G_DIGITS)}, 1), 'G')"


# --- one input -------------------------------------------------------------------------


def _normalized(con, reader, what):
    """SQL selecting every column of reader, a table function call, with names
    lowercased and spaces replaced by '_', and the normalized names. what names the
    input in an error."""
    try:
        names = [
            row[0] for row in con.execute(f"DESCRIBE SELECT * FROM {reader}").fetchall()
        ]
    except duckdb.Error as error:
        raise ValueError(f"cannot read {what}: {error}") from error
    normalized = [name.lower().replace(" ", "_") for name in names]
    columns = ", ".join(
        f"{identifier(a)} AS {identifier(b)}"
        for a, b in zip(names, normalized, strict=True)
    )
    return f"SELECT {columns} FROM {reader}", normalized


# --- GTDB ------------------------------------------------------------------------------


def _gtdb_reader(argument, failed):
    """miint's reader of GTDB's qc_failed if failed, else of its metadata, called with
    argument (source := … or release := …)."""
    if failed:
        return f"read_gtdb_qc_failed({argument})"
    return f"read_gtdb_metadata({argument})"


# The metadata columns that link a genome to its NCBI species and say whether it is
# that species' type strain. qc_failed has neither.
_TYPE_COLUMNS = ("ncbi_species_taxid", "gtdb_type_designation_ncbi_taxa")


def _gtdb_input(con, reader, what, failed):
    """SQL for one GTDB input as (accession, gtdb_taxonomy, subset,
    ncbi_species_taxid, gtdb_type_designation_ncbi_taxa). Both of the last are NULL
    for qc_failed."""
    query, columns = _normalized(con, reader, what)
    required = ("accession", "gtdb_taxonomy")
    if not failed:
        required += _TYPE_COLUMNS
    for column in required:
        if column not in columns:
            raise ValueError(
                f"{what} has no column {column!r}; found: {', '.join(columns)}"
            )
    if failed:
        subset = "'failed'"
        taxid, designation = "NULL", "NULL"
    else:
        domain = TAGS[RANKS[0]]
        subset = (
            f"CASE split_part(gtdb_taxonomy, ';', 1) "
            f"WHEN {literal(domain + 'Archaea')} THEN 'archaea' "
            f"WHEN {literal(domain + 'Bacteria')} THEN 'bacteria' END"
        )
        taxid, designation = _TYPE_COLUMNS
    return (
        f"SELECT accession, gtdb_taxonomy, {subset} AS subset, "
        f"{taxid}::BIGINT AS ncbi_species_taxid, "
        f"{designation}::VARCHAR AS gtdb_type_designation_ncbi_taxa FROM ({query})"
    )


def load_gtdb(con, metadata, qc_failed=None):
    """Create gtdb_raw(accession, gtdb_taxonomy, subset, ncbi_species_taxid,
    gtdb_type_designation_ncbi_taxa) from qc_failed and the GTDB metadata, and
    gtdb_lineage(id, accession, subset, ncbi_species_taxid,
    gtdb_type_designation_ncbi_taxa, lineage, lin) from it.

    Each input is a file, a URL, or a directory holding one release's files, read by
    miint. A metadata file is named for its domain, as GTDB names them
    (bac120_metadata_r232.tsv.gz, ar53_metadata_r232.tsv.gz).

    subset is 'failed' for qc_failed rows, otherwise the metadata row's domain. In
    qc_failed only, the first 'Actinomycetia' becomes 'Actinomycetes', as pltax did.
    A genome's NCBI species taxid and its type designation link LTP records to their
    type strains; qc_failed has neither, and its rows get NULL.
    A G-id on more than one row (the RS_ and GB_ versions of an assembly, or a genome
    in both qc_failed and the metadata) raises ValueError, naming the ids. Rows
    without a G-id are kept, and logged."""
    inputs = ([(qc_failed, True)] if qc_failed else []) + [(m, False) for m in metadata]
    names = ", ".join(str(source) for source, _ in inputs)
    _load_gtdb(
        con,
        [
            (_gtdb_reader(f"source := {literal(source)}", failed), str(source), failed)
            for source, failed in inputs
        ],
        f"GTDB ({names})",
    )


def _load_gtdb(con, inputs, what):
    """load_gtdb on inputs, each (miint reader call, its name for errors, whether it
    reads qc_failed). what names them all in an error."""
    if not inputs:
        raise ValueError("no GTDB inputs")
    parts = [_gtdb_input(con, reader, name, failed) for reader, name, failed in inputs]
    _create(con, "gtdb_raw", " UNION ALL ".join(parts), what)

    outside = sample(con, "SELECT accession FROM gtdb_raw WHERE subset IS NULL")
    if outside:
        raise ValueError(
            f"GTDB metadata rows outside d__Archaea and d__Bacteria: {outside}"
        )

    lineage = (
        "CASE WHEN subset = 'failed' "
        "THEN regexp_replace(gtdb_taxonomy, 'Actinomycetia', 'Actinomycetes') "
        "ELSE gtdb_taxonomy END"
    )
    source = (
        f"(SELECT {g_accession('accession')} AS id, accession, subset, "
        f"{', '.join(_TYPE_COLUMNS)}, {lineage} AS lineage FROM gtdb_raw)"
    )
    parse_lineages(
        con,
        source,
        "id",
        "lineage",
        "gtdb_lineage",
        keep=("accession", "subset", *_TYPE_COLUMNS, "lineage"),
    )

    for subset, n in con.execute(
        "SELECT subset, count(*) FROM gtdb_raw GROUP BY subset ORDER BY subset"
    ).fetchall():
        log.info("gtdb_raw: %d %s rows", n, subset)
    duplicated = duplicates(con, "gtdb_lineage")
    if duplicated:
        raise ValueError(f"gtdb_lineage: duplicate ids: {duplicated}")
    missing = con.execute(
        "SELECT count(*) FROM gtdb_lineage WHERE id IS NULL"
    ).fetchone()[0]
    if missing:
        log.warning("gtdb_lineage: %d rows have no id; kept", missing)


# --- LTP -------------------------------------------------------------------------------


def _ltp_csv(source):
    """SQL reading LTP's csv as cp1252 (windows-1252, through DuckDB's encodings
    extension, which loads automatically), as pltax decoded it. A byte cp1252 leaves
    undefined fails, as it did in pltax."""
    columns = ", ".join(f"{literal(c)}: 'VARCHAR'" for c in LTP_COLUMNS)
    return (
        f"SELECT * FROM read_csv({literal(source)}, delim = '\t', header = false, "
        f"quote = '\"', escape = '\"', encoding = 'windows-1252', auto_detect = false, "
        f"columns = {{{columns}}})"
    )


def load_ltp(con, source):
    """Create ltp_raw(accession, species, lineage) from LTP's csv, or from a parquet in
    pltax's LTP cache layout, and ltp_lineage(id, lineage, lin) from it, with pltax's
    corrections."""
    if str(source).endswith(".parquet"):
        rows = f"read_parquet({literal(source)})"
    else:
        rows = f"({_ltp_csv(source)})"
    _create(
        con,
        "ltp_raw",
        "SELECT accession_ltp AS accession, lineage_ltp_species AS species, "
        f"lineage_ltp AS lineage FROM {rows}",
        f"{source} as LTP",
    )
    # Decoding cp1252 never gives U+0080-U+009F, so these mean a parquet input was
    # not decoded as cp1252.
    outside = sample(
        con,
        "SELECT accession FROM ltp_raw WHERE regexp_matches("
        r"concat_ws(' ', accession, species, lineage), '[\x{80}-\x{9F}]')",
    )
    if outside:
        raise ValueError(
            f"{source} has control characters U+0080-U+009F, which cp1252 never "
            f"decodes to: "
            f"{outside}"
        )

    # pltax removed the first ' Bacteria' (18 lineages start with it), appended the
    # species (NULL if either part is NULL), then applied its corrections.
    lineage = "regexp_replace(lineage, ' Bacteria', 'Bacteria') || ';' || species"
    for error, fixed in LTP_LINEAGE_FIXES:
        lineage = f"regexp_replace({lineage}, {literal(error)}, {literal(fixed)})"
    replacements = " ".join(
        f"WHEN {literal(accession)} THEN {literal(replacement)}"
        for accession, replacement in LTP_LINEAGE_REPLACEMENTS.items()
    )
    source_sql = (
        f"(SELECT accession AS id, CASE accession {replacements} ELSE {lineage} END "
        "AS lineage FROM ltp_raw)"
    )
    parse_lineages(con, source_sql, "id", "lineage", "ltp_lineage", keep=("lineage",))
    n = con.execute("SELECT count(*) FROM ltp_lineage").fetchone()[0]
    log.info("ltp_lineage: %d rows", n)


# --- NCBI ------------------------------------------------------------------------------


def ncbi_names_query(taxdump=None):
    """SQL for every NCBI name (all classes) with its node's rank. With no taxdump,
    miint downloads the current dump and caches it."""
    source = "" if taxdump is None else literal(taxdump)
    return (
        "SELECT n.taxid, n.name, n.name_class, t.rank "
        f"FROM read_ncbi_taxdump_names({source}) AS n "
        f"JOIN read_ncbi_taxdump({source}) AS t ON t.node_index = n.taxid"
    )


def load_ncbi(con, taxdump=None):
    """Create ncbi_names(taxid, name, name_class, rank). Needs miint."""
    con.execute(f"CREATE TABLE ncbi_names AS {ncbi_names_query(taxdump)}")
    n = con.execute("SELECT count(*) FROM ncbi_names").fetchone()[0]
    log.info("ncbi_names: %d rows", n)


# --- release shortcuts -----------------------------------------------------------------


def ltp_release_url(con, release, listing=LTP_RELEASES, downloads=LTP_RELEASES):
    """The download URL of an LTP release's csv, looked up in LTP's release listing.

    The release must be listed exactly once, and must have exactly one file named
    '<release>.csv', ignoring case."""
    query = f"""
        WITH listed AS (
            SELECT r.id::VARCHAR AS id, r.files AS files
            FROM (SELECT unnest(releases) AS r FROM read_json({literal(listing)}))
        ),
        release_files AS (
            SELECT f.id::VARCHAR AS file_id, f.name
            FROM listed, unnest(listed.files) AS u(f)
            WHERE listed.id = $release
        )
        SELECT
            (SELECT string_agg(DISTINCT id, ', ' ORDER BY id) FROM listed),
            (SELECT count(*) FROM listed WHERE id = $release),
            (SELECT list(file_id) FROM release_files
             WHERE lower(name) = lower($release || '.csv')),
            (SELECT string_agg(coalesce(name, '(no name)'), ', ') FROM release_files)"""
    try:
        known, times, found, files = con.execute(query, {"release": release}).fetchone()
    except duckdb.Error as error:
        raise ValueError(
            f"cannot read LTP's release listing {listing}: {error}"
        ) from error
    if times == 0:
        raise ValueError(f"LTP release {release} is not in {listing}; it lists {known}")
    if times > 1:
        raise ValueError(f"LTP release {release} is listed {times} times in {listing}")
    if found is None or len(found) != 1:
        raise ValueError(
            f"LTP release {release} has no single file {release}.csv; "
            f"its files are {files}"
        )
    return f"{downloads}/{found[0]}"


def cache_root(cache_dir=None):
    """Where release files are cached: cache_dir, else $MIINTAX_CACHE_DIR, else
    $XDG_CACHE_HOME/miintax, else ~/.cache/miintax."""
    if cache_dir is not None:
        return Path(cache_dir).expanduser()
    if os.environ.get("MIINTAX_CACHE_DIR"):
        return Path(os.environ["MIINTAX_CACHE_DIR"]).expanduser()
    if os.environ.get("XDG_CACHE_HOME"):
        return Path(os.environ["XDG_CACHE_HOME"]).expanduser() / "miintax"
    return Path.home() / ".cache" / "miintax"


def _cached(con, path, query, source=None):
    """path, after writing query's rows to it as parquet unless it already exists.
    query may be a callable giving the SQL, so a cached file needs no network.

    source, when given, says where the rows come from. It is stored in the parquet's
    metadata, and a cached file written from another source is refused rather than
    reused.

    The rows go to '<path>.part' first and are renamed into place, so path never holds
    a partial file. A leftover .part is overwritten by the next attempt."""
    path = Path(path)
    if path.is_file():
        if source is not None:
            written = con.execute(
                f"SELECT decode(value) FROM parquet_kv_metadata({literal(path)}) "
                f"WHERE decode(key) = {literal(_SOURCE_KEY)}"
            ).fetchall()
            written = written[0][0] if written else None
            if written != source:
                raise ValueError(
                    f"{path} was written from {written}, not {source}; "
                    "use another cache directory"
                )
        return path
    if callable(query):
        query = query()
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    options = "FORMAT parquet"
    if source is not None:
        options += f", KV_METADATA {{{_SOURCE_KEY}: {literal(source)}}}"
    # Download whole files rather than issue many range requests: 4x faster for GTDB.
    # The caller's setting is put back afterwards.
    previous = con.execute("SELECT current_setting('force_download')").fetchone()[0]
    con.execute("SET force_download = true")
    try:
        con.execute(f"COPY ({query}) TO {literal(partial)} ({options})")
    finally:
        con.execute(f"SET force_download = {str(bool(previous)).lower()}")
    partial.replace(path)
    log.info("cached %s", path)
    return path


def cache_table(con, query, path, source=None):
    """SQL reading the parquet cache at path, written from query if it doesn't exist.
    See _cached for source."""
    return f"SELECT * FROM read_parquet({literal(_cached(con, path, query, source))})"


def load_gtdb_release(con, release, cache_dir=None, base=GTDB_BASE):
    """load_gtdb on a GTDB release, such as 232 or '214.1'. miint downloads its files
    from base, which has GTDB's layout and is served over HTTP(S), and keeps them as
    served in the gtdb directory of the cache, where later runs read them.

    miint's settings for the server and the cache are changed for this read only; the
    caller's are restored afterwards."""
    settings = {
        "miint_gtdb_url": str(base),
        "miint_gtdb_cache_dir": str(cache_root(cache_dir) / "gtdb"),
    }
    previous = {
        name: con.execute(f"SELECT current_setting({literal(name)})").fetchone()[0]
        for name in settings
    }
    argument = f"release := {literal(str(release))}"
    inputs = [
        (_gtdb_reader(argument, True), f"GTDB release {release} qc_failed", True),
        (_gtdb_reader(argument, False), f"GTDB release {release} metadata", False),
    ]
    try:
        for name, value in settings.items():
            con.execute(f"SET {name} = {literal(value)}")
        _load_gtdb(con, inputs, f"GTDB release {release}")
    finally:
        for name, value in previous.items():
            con.execute(f"SET {name} = {literal(value)}")


def load_ltp_release(
    con, release, cache_dir=None, listing=LTP_RELEASES, downloads=LTP_RELEASES
):
    """load_ltp on an LTP release's csv, read once into the cache in pltax's LTP
    parquet layout."""
    path = cache_root(cache_dir) / "ltp" / f"{release}.parquet"
    try:
        _cached(
            con,
            path,
            lambda: _ltp_csv(ltp_release_url(con, release, listing, downloads)),
            source=listing,
        )
    except duckdb.Error as error:
        raise ValueError(f"cannot read LTP release {release}: {error}") from error
    load_ltp(con, path)
