"""Reading the inputs: GTDB metadata, LTP and NCBI names, by path or URL, plus release
shortcuts that download GTDB's and LTP's files once into a cache, and NCBI's current
taxdump, downloaded once a day into the same cache.

A faithful port of pltax's GTDB and LTP readers. Every read goes through DuckDB. miint
reads GTDB's files, and downloads and caches a GTDB release; LTP's are read by DuckDB,
httpfs handling URLs, and cached as parquet.

Each loader records the files it read in build_inputs(role, source, release, path,
bytes, sha256), so a build can say exactly what it was made from: the role, the source
it was given (a path, a URL, a release's server or listing), the release where there is
one, the file read (absolute) or, for an LTP release, whose csv isn't kept, the csv's
URL, and the size and SHA-256 of those bytes, computed by DuckDB.
"""

import contextlib
import datetime
import logging
import os
import tempfile
import urllib.parse
from pathlib import Path

import duckdb

from miintax.constants import RANKS, TAGS
from miintax.invariants import counted
from miintax.lineage import (
    field,
    parse_gtdb_lineages,
    parse_lineages,
    remove_tag,
    trim,
    unreadable,
    unsplit_names,
)
from miintax.sql import (
    duplicates,
    glob_escape,
    identifier,
    literal,
    path_literal,
    sample,
)

log = logging.getLogger(__name__)

GTDB_BASE = "https://data.gtdb.ecogenomic.org/releases"
# LTP's release API: the listing, and each file at <listing>/<file id>.
LTP_RELEASES = "https://biocom.uib.es/opucheck-backend/api/releases"
# NCBI's current taxdump.
NCBI_TAXDUMP = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"

# The parquet metadata key recording where a cached file was read from, and those
# recording the LTP csv a release's cache was written from: its URL, size and SHA-256.
_SOURCE_KEY = "miintax_source"
_CSV_KEYS = ("miintax_csv_url", "miintax_csv_bytes", "miintax_csv_sha256")

# The roles of a build's inputs, in the order a ledger lists them.
ROLES = ("GTDB metadata", "LTP", "NCBI taxdump", "tree", "LTP corrections", "overrides")

# The metadata files miint reads from a GTDB directory, by name.
_GTDB_METADATA = r"^(bac120|ar53|ar122)_metadata_r[0-9]+\.tsv(\.gz)?$"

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

# A non-breaking space, or UTF-8's bytes for one (C2 A0) read as cp1252: 'Â' and
# U+00A0. LTP 10_2024 has both, in species names.
_NON_BREAKING = r"\x{C2}\x{A0}|\x{A0}"


def _create(con, table, query, what):
    """CREATE TABLE table AS query, naming what was being read if DuckDB fails."""
    try:
        con.execute(f"CREATE TABLE {table} AS {query}")
    except duckdb.Error as error:
        raise ValueError(f"cannot read {what}: {error}") from error


def g_accession(x):
    """SQL for the G-id of GTDB accession x, NULL when x has no nine-digit number."""
    return f"nullif('G' || regexp_extract({x}, {literal(_G_DIGITS)}, 1), 'G')"


# --- the inputs read --------------------------------------------------------------------


def _is_url(path):
    return "://" in str(path)


def _local(path):
    """path as read: a URL as it is, a local path with '~' expanded, made absolute."""
    path = str(path)
    return path if _is_url(path) else os.path.abspath(os.path.expanduser(path))


def _add_input(con, role, source, release, path, size, sha256):
    """Add one row to build_inputs, creating it if this is the build's first input."""
    if role not in ROLES:
        raise ValueError(f"unknown input role {role!r}")
    con.execute(
        "CREATE TABLE IF NOT EXISTS build_inputs (role VARCHAR, source VARCHAR, "
        "release VARCHAR, path VARCHAR, bytes BIGINT, sha256 VARCHAR)"
    )
    con.execute(
        "INSERT INTO build_inputs VALUES (?, ?, ?, ?, ?, ?)",
        [role, str(source), release, path, size, sha256],
    )


def checksum(con, path):
    """(size, SHA-256) of the file at path, read by DuckDB. Raise ValueError if path
    names no file, or another file than itself: read_blob gives no row for a missing
    file, and path is escaped so its glob can match only itself."""
    try:
        found = con.execute(
            "SELECT filename, octet_length(content), sha256(content) "
            f"FROM read_blob({path_literal(path)})"
        ).fetchall()
    except duckdb.Error as error:
        raise ValueError(f"cannot read {path} for its checksum: {error}") from error
    if [name for name, _, _ in found] != [str(path)]:
        raise ValueError(
            f"cannot read {path} for its checksum: it names "
            f"{[name for name, _, _ in found]}"
        )
    return found[0][1:]


def record_input(con, role, source, path, release=None, copy=None):
    """Record in build_inputs that the build read the file at path, as role, given
    source: its absolute path (a URL as it is), its size and its SHA-256. For a URL
    the build read through fetched, copy is the downloaded copy it read, which is
    checksummed in its place."""
    path = _local(path)
    size, sha256 = checksum(con, path if copy is None else copy)
    _add_input(con, role, source, release, path, size, sha256)


@contextlib.contextmanager
def fetched(con, source):
    """The path to read source from, while the context lasts: a local path as it is,
    or a URL's file downloaded once, so the build reads and checksums the same bytes
    and fetches a large file once. The copy keeps the URL's file name, from which
    miint tells a GTDB file's domain and compression, in a temporary directory that is
    removed afterwards."""
    if not _is_url(source):
        yield source
        return
    name = urllib.parse.urlsplit(str(source)).path.rstrip("/").rpartition("/")[2]
    with tempfile.TemporaryDirectory(prefix="miintax-") as directory:
        copy = Path(directory) / (name or "download")
        _download(con, str(source), copy)
        yield str(copy)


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


# The metadata columns that link a genome to its NCBI species and say whether it is
# that species' type strain.
_TYPE_COLUMNS = ("ncbi_species_taxid", "gtdb_type_designation_ncbi_taxa")


def _gtdb_input(con, reader, what):
    """SQL for one GTDB metadata input, read by reader, a miint call, as (accession,
    gtdb_taxonomy, subset, ncbi_species_taxid, gtdb_type_designation_ncbi_taxa)."""
    query, columns = _normalized(con, reader, what)
    for column in ("accession", "gtdb_taxonomy", *_TYPE_COLUMNS):
        if column not in columns:
            raise ValueError(
                f"{what} has no column {column!r}; found: {', '.join(columns)}"
            )
    domain = TAGS[RANKS[0]]
    subset = (
        f"CASE split_part(gtdb_taxonomy, ';', 1) "
        f"WHEN {literal(domain + 'Archaea')} THEN 'archaea' "
        f"WHEN {literal(domain + 'Bacteria')} THEN 'bacteria' END"
    )
    taxid, designation = _TYPE_COLUMNS
    return (
        f"SELECT accession, gtdb_taxonomy, {subset} AS subset, "
        f"{taxid}::BIGINT AS {taxid}, {designation}::VARCHAR AS {designation} "
        f"FROM ({query})"
    )


def load_gtdb(con, metadata):
    """Create gtdb_raw(accession, gtdb_taxonomy, subset, ncbi_species_taxid,
    gtdb_type_designation_ncbi_taxa) from the GTDB metadata, and
    gtdb_lineage(id, accession, subset, ncbi_species_taxid,
    gtdb_type_designation_ncbi_taxa, lineage, lin) from it.

    Each input is a file, a URL, or a directory holding one release's files, read by
    miint. A metadata file is named for its domain, as GTDB names them
    (bac120_metadata_r232.tsv.gz, ar53_metadata_r232.tsv.gz). GTDB's qc_failed file
    isn't read: GTDB failed those genomes' QC and no longer classifies them.

    subset is the row's domain. A genome's NCBI species taxid and its type designation
    link LTP records to their type strains.

    gtdb_lineage leaves out records with only a domain, which would tell tax2tree
    nothing and give an LTP record's name no label to agree with; they stay in
    gtdb_raw, and their number is logged. A G-id on more than one row of gtdb_lineage
    (the RS_ and GB_ versions of an assembly) raises ValueError, naming the ids. Rows
    without a G-id are kept, and logged. An input that gives no genome raises
    ValueError, naming it: GTDB's metadata files are never empty."""
    names = ", ".join(str(source) for source in metadata)
    with contextlib.ExitStack() as stack:
        copies = [
            stack.enter_context(_unglobbed(stack.enter_context(fetched(con, source))))
            for source in metadata
        ]
        _load_gtdb(
            con,
            [
                (f"read_gtdb_metadata(source := {literal(copy)})", str(source))
                for source, copy in zip(metadata, copies, strict=True)
            ],
            f"GTDB ({names})",
        )
        for source, copy in zip(metadata, copies, strict=True):
            if _is_url(source):
                record_input(con, "GTDB metadata", source, source, copy=copy)
                continue
            for path in _gtdb_files(con, source):
                record_input(con, "GTDB metadata", source, path)


@contextlib.contextmanager
def _unglobbed(path):
    """path, or while the context lasts a link to it named without glob characters.
    miint's GTDB reader checks that a source exists as it is named, but reads it with
    read_csv, which takes a glob, so 'in[1]/x.tsv' would read 'in1/x.tsv' where one
    exists, and an escaped path fails its check. A file's link keeps its name, from
    which miint tells its domain; a directory's is 'gtdb'."""
    if _is_url(path) or glob_escape(path) == str(path):
        yield path
        return
    with tempfile.TemporaryDirectory(prefix="miintax-") as directory:
        name = "gtdb" if os.path.isdir(path) else Path(path).name
        link = Path(directory) / name
        link.symlink_to(os.path.abspath(path))
        yield str(link)


def _gtdb_files(con, source):
    """The files miint reads for a local GTDB metadata source: the file itself, or in
    a directory the metadata files, named as GTDB names them, sorted by name. Raise
    ValueError, naming it, for a directory in which none is named: miint refuses one,
    so its rule and this copy of it would differ."""
    path = _local(source)
    if not os.path.isdir(path):
        return [path]
    pattern = literal(glob_escape(os.path.join(path, "")) + "*")
    files = [
        row[0]
        for row in con.execute(
            f"SELECT file FROM glob({pattern}) "
            f"WHERE regexp_matches(parse_filename(file), {literal(_GTDB_METADATA)}) "
            "ORDER BY file"
        ).fetchall()
    ]
    if not files:
        raise ValueError(
            f"no GTDB metadata file is named in {path}, which miint read: miintax "
            "names them by miint's rule, which must have changed"
        )
    return files


def _load_gtdb(con, inputs, what):
    """load_gtdb on inputs, each (miint reader call, its name for errors). what names
    them all in an error."""
    if not inputs:
        raise ValueError("no GTDB inputs")
    # Each input's rows are numbered while they're read, to count them without a
    # second read.
    parts = [
        f"SELECT *, {i} AS gtdb_input FROM ({_gtdb_input(con, reader, name)})"
        for i, (reader, name) in enumerate(inputs)
    ]
    _create(con, "gtdb_raw", " UNION ALL ".join(parts), what)
    # GTDB's metadata files are never empty: an input without a genome was misread.
    given = {
        i for (i,) in con.execute("SELECT DISTINCT gtdb_input FROM gtdb_raw").fetchall()
    }
    empty = [name for i, (_, name) in enumerate(inputs) if i not in given]
    if empty:
        raise ValueError(
            f"GTDB metadata {', '.join(empty)} gave no genome, which GTDB's files "
            "always have: it was misread, or it isn't GTDB's metadata"
        )
    con.execute("ALTER TABLE gtdb_raw DROP COLUMN gtdb_input")

    outside = sample(con, "SELECT accession FROM gtdb_raw WHERE subset IS NULL")
    if outside:
        raise ValueError(
            f"GTDB metadata rows outside d__Archaea and d__Bacteria: {outside}"
        )

    n, accessions, first = unreadable(con, "gtdb_raw", "accession", "gtdb_taxonomy")
    if n:
        raise ValueError(
            f"{what}: {counted(n, 'lineage')} that miint's parse_lineage can't read; "
            f"accessions: {accessions}; the first: {first}"
        )
    source = (
        f"(SELECT {g_accession('accession')} AS id, accession, subset, "
        f"{', '.join(_TYPE_COLUMNS)}, gtdb_taxonomy AS lineage FROM gtdb_raw)"
    )
    parse_gtdb_lineages(
        con,
        source,
        "id",
        "lineage",
        "gtdb_lineage",
        keep=("accession", "subset", *_TYPE_COLUMNS, "lineage"),
    )
    # GTDB's own names follow the rules gtdb_label applies, so one it can't split
    # means GTDB's files were misread, not a name to leave out.
    n, names = unsplit_names(con, "gtdb_lineage", "accession", "lineage")
    if n:
        raise ValueError(
            f"{what}: {counted(n, 'name')} that miint's gtdb_label can't split into a "
            f"base and a suffix: {names}"
        )

    for subset, n in con.execute(
        "SELECT subset, count(*) FROM gtdb_raw GROUP BY subset ORDER BY subset"
    ).fetchall():
        log.info("gtdb_raw: %d %s rows", n, subset)
    # Every record counts here: two for one assembly are an error whatever they hold.
    duplicated = duplicates(con, "gtdb_lineage")
    if duplicated:
        raise ValueError(f"gtdb_lineage: duplicate ids: {duplicated}")
    # Judged on the lineage as GTDB wrote it.
    only_a_domain = " AND ".join(
        f"coalesce({remove_tag(field('lineage', r), r)}, '') = ''" for r in RANKS[1:]
    )
    left_out = con.execute(
        f"DELETE FROM gtdb_lineage WHERE {only_a_domain}"
    ).fetchone()[0]
    log.info("gtdb_lineage: records with only a domain, left out: %d", left_out)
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
        f"SELECT * FROM read_csv({path_literal(source)}, delim = '\t', header = false, "
        f"quote = '\"', escape = '\"', encoding = 'windows-1252', auto_detect = false, "
        f"columns = {{{columns}}})"
    )


def normalized(x):
    """SQL for LTP value x with every non-breaking space a space, trimmed of
    whitespace."""
    return trim(f"regexp_replace({x}, {literal(_NON_BREAKING)}, ' ', 'g')")


def ltp_records():
    """SQL for ltp_raw's records as (accession, species, lineage), normalized: the
    species and each rank of the lineage."""
    lineage = (
        "array_to_string(list_transform(string_split(lineage, ';'), "
        f"lambda part: {normalized('part')}), ';')"
    )
    return (
        f"SELECT accession, {normalized('species')} AS species, {lineage} AS lineage "
        "FROM ltp_raw"
    )


def build_ltp_lineage(con, records, target="ltp_lineage"):
    """Create target(id, lineage, lin) from records, SQL for (accession, species,
    lineage): each lineage with its species appended, NULL if either is NULL, and its
    struct."""
    parse_lineages(
        con,
        f"(SELECT accession AS id, lineage || ';' || species AS lineage "
        f"FROM ({records}))",
        "id",
        "lineage",
        target,
        keep=("lineage",),
    )


def load_ltp(con, source):
    """Create ltp_raw(accession, species, lineage) from LTP's csv, or from a parquet in
    pltax's LTP cache layout, as read, and ltp_lineage(id, lineage, lin) from its
    records, normalized; and record the file in build_inputs. A URL is downloaded
    once (fetched)."""
    with fetched(con, source) as copy:
        _load_ltp(con, copy, name=source)
        record_input(con, "LTP", source, source, copy=copy)


def _load_ltp(con, source, name=None):
    """load_ltp without recording the file: an LTP release records its csv. name, if
    given, names the input in errors in place of source."""
    if str(source).endswith(".parquet"):
        rows = f"read_parquet({path_literal(source)})"
    else:
        rows = f"({_ltp_csv(source)})"
    name = source if name is None else name
    _create(
        con,
        "ltp_raw",
        "SELECT accession_ltp AS accession, lineage_ltp_species AS species, "
        f"lineage_ltp AS lineage FROM {rows}",
        f"{name} as LTP",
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
            f"{name} has control characters U+0080-U+009F, which cp1252 never "
            f"decodes to: "
            f"{outside}"
        )

    build_ltp_lineage(con, ltp_records())
    n = con.execute("SELECT count(*) FROM ltp_lineage").fetchone()[0]
    log.info("ltp_lineage: %d rows", n)


# --- NCBI ------------------------------------------------------------------------------


def ncbi_names_query(taxdump):
    """SQL for every NCBI name (all classes) with its node's rank, from taxdump, a
    .tar.gz or an extracted directory. A rank is read as the lineage column miint's
    lineage_rank gives it, so 'superkingdom', which taxdumps before 2025 have, and
    'domain' both read as 'domain'; a rank outside the lineage columns ('no rank',
    'clade', ...) stays as NCBI writes it."""
    source = literal(taxdump)
    return (
        "SELECT n.taxid, n.name, n.name_class, "
        "coalesce(lineage_rank(t.rank), t.rank) AS rank "
        f"FROM read_ncbi_taxdump_names({source}) AS n "
        f"JOIN read_ncbi_taxdump({source}) AS t ON t.node_index = n.taxid"
    )


def utc_today():
    """Today's date, in UTC: the day NCBI's current taxdump is filed under."""
    return datetime.datetime.now(datetime.UTC).date()


def _download(con, url, path):
    """Write the file at url to path, as served, through '<path>.part', so path never
    holds a partial file. Raise ValueError, naming url, if it can't be read."""
    try:
        found = con.execute(
            f"SELECT content FROM read_blob({path_literal(url)})"
        ).fetchall()
    except duckdb.Error as error:
        raise ValueError(f"cannot download {url}: {error}") from error
    if len(found) != 1:
        raise ValueError(f"cannot download {url}: it names {len(found)} files")
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    partial.write_bytes(found[0][0])
    partial.replace(path)
    log.info("downloaded %s to %s", url, path)


def _taxdump_files(taxdump):
    """The files miint reads for taxdump: a .tar.gz itself, or in a directory its
    names.dmp and nodes.dmp."""
    path = _local(taxdump)
    if os.path.isdir(path):
        return [os.path.join(path, name) for name in ("names.dmp", "nodes.dmp")]
    return [path]


def load_ncbi(con, taxdump=None, cache_dir=None, url=NCBI_TAXDUMP):
    """Create ncbi_names(taxid, name, name_class, rank) from taxdump, and record its
    files in build_inputs. Needs miint.

    With no taxdump, NCBI's current dump is downloaded from url, as served, into the
    cache (cache_root) as ncbi/taxdump-YYYY-MM-DD.tar.gz, under today's UTC date, and
    read from there; a day's dump already cached is reused. Its source is url and its
    release the date. A taxdump given as a URL is downloaded once (fetched)."""
    if taxdump is None:
        day = utc_today().isoformat()
        path = cache_root(cache_dir) / "ncbi" / f"taxdump-{day}.tar.gz"
        if not path.is_file():
            _download(con, url, path)
        _load_ncbi(con, str(path))
        record_input(con, "NCBI taxdump", url, str(path), day)
        return
    with fetched(con, taxdump) as copy:
        _load_ncbi(con, copy)
        if _is_url(taxdump):
            record_input(con, "NCBI taxdump", taxdump, taxdump, copy=copy)
            return
        for path in _taxdump_files(taxdump):
            record_input(con, "NCBI taxdump", taxdump, path)


def _load_ncbi(con, taxdump):
    """Create ncbi_names from taxdump, a local .tar.gz or directory."""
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
            FROM (SELECT unnest(releases) AS r FROM read_json({path_literal(listing)}))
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
            _check_source(con, path, source)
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


def _kv_metadata(con, path):
    """The key-value metadata of the parquet file at path, as a dict of text."""
    return dict(
        con.execute(
            f"SELECT decode(key), decode(value) FROM parquet_kv_metadata({path_literal(path)})"
        ).fetchall()
    )


def _check_source(con, path, source):
    """Raise ValueError unless the cached parquet at path was written from source."""
    written = _kv_metadata(con, path).get(_SOURCE_KEY)
    if written != source:
        raise ValueError(
            f"{path} was written from {written}, not {source}; "
            "use another cache directory"
        )


def cache_table(con, query, path, source=None):
    """SQL reading the parquet cache at path, written from query if it doesn't exist.
    See _cached for source."""
    cached = _cached(con, path, query, source)
    return f"SELECT * FROM read_parquet({path_literal(cached)})"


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
    reader = f"read_gtdb_metadata(release := {literal(str(release))})"
    inputs = [(reader, f"GTDB release {release} metadata")]
    try:
        for name, value in settings.items():
            con.execute(f"SET {name} = {literal(value)}")
        _load_gtdb(con, inputs, f"GTDB release {release}")
    finally:
        for name, value in previous.items():
            con.execute(f"SET {name} = {literal(value)}")
    for path in _gtdb_release_files(settings["miint_gtdb_cache_dir"], release):
        record_input(con, "GTDB metadata", base, path, str(release))


def _gtdb_release_files(cache, release):
    """The metadata files of GTDB release release that miint keeps in cache, as it
    names them: under '<major>.<minor>' (a release without a minor number is '.0'),
    the bacterial file, then the archaeal, each '<prefix>_r<major>.tsv.gz'. miint
    doesn't expose the paths it read, so these follow its cache layout."""
    major, _, minor = str(release).partition(".")
    directory = Path(cache) / f"{major}.{minor or '0'}"
    return [
        directory / f"{prefix}_metadata_r{major}.tsv.gz"
        for prefix in ("bac120", "ar53")
    ]


def load_ltp_release(
    con, release, cache_dir=None, listing=LTP_RELEASES, downloads=LTP_RELEASES
):
    """load_ltp on an LTP release's csv, read once into the cache in pltax's LTP
    parquet layout, and recorded in build_inputs as the csv downloaded: the parquet
    keeps the listing it was looked up in, and the csv's URL, size and SHA-256.

    A cached release written from another listing, or before miintax kept the csv's
    checksum, is refused, naming the file."""
    path = cache_root(cache_dir) / "ltp" / f"{release}.parquet"
    if path.is_file():
        _check_source(con, path, listing)
        metadata = _kv_metadata(con, path)
        if not all(key in metadata for key in _CSV_KEYS):
            raise ValueError(
                f"{path} was cached before miintax kept the checksum of LTP's csv, so "
                "a build from it can't say what it read: remove it, and the next "
                "build downloads the csv again"
            )
    else:
        try:
            _cache_ltp_release(
                con, path, ltp_release_url(con, release, listing, downloads), listing
            )
        except duckdb.Error as error:
            raise ValueError(f"cannot read LTP release {release}: {error}") from error
        metadata = _kv_metadata(con, path)
    _load_ltp(con, path)
    url, size, sha256 = (metadata[key] for key in _CSV_KEYS)
    _add_input(con, "LTP", listing, release, url, int(size), sha256)


def _cache_ltp_release(con, path, url, listing):
    """Download LTP's csv from url once, and write it to path as parquet, keeping the
    listing and the csv's URL, size and SHA-256 in its metadata. The csv goes to
    '<path>.csv.part' and the parquet to '<path>.part', which is renamed into place,
    so path never holds a partial file; the csv is removed afterwards."""
    found = con.execute(
        "SELECT content, octet_length(content), sha256(content) "
        f"FROM read_blob({path_literal(url)})"
    ).fetchall()
    if len(found) != 1:
        raise ValueError(
            f"cannot download LTP's csv {url}: it names {len(found)} files"
        )
    content, size, sha256 = found[0]
    path.parent.mkdir(parents=True, exist_ok=True)
    csv = path.with_name(path.name + ".csv.part")
    partial = path.with_name(path.name + ".part")
    metadata = dict(zip(_CSV_KEYS, (url, str(size), sha256), strict=True))
    metadata[_SOURCE_KEY] = listing
    pairs = ", ".join(f"{key}: {literal(value)}" for key, value in metadata.items())
    csv.write_bytes(content)
    try:
        con.execute(
            f"COPY ({_ltp_csv(csv)}) TO {literal(partial)} "
            f"(FORMAT parquet, KV_METADATA {{{pairs}}})"
        )
    finally:
        csv.unlink()
    partial.replace(path)
    log.info("cached %s", path)
