"""Release shortcuts: GTDB and LTP files chosen by release, downloaded once and cached.
miint downloads and caches GTDB's files; LTP's are read through DuckDB and cached as
parquet. "Remote" here is a local directory laid out like the server, which DuckDB
reads with the same SQL, or for GTDB, which miint downloads over HTTP only, the same
directory served on the loopback interface. No test touches the network."""

import hashlib
import json
import re
from pathlib import Path

import duckdb
import pytest
from input_files import recorded, write_metadata, write_tsv

from miintax.db import connect
from miintax.sources import (
    GTDB_BASE,
    LTP_RELEASES,
    cache_root,
    cache_table,
    load_gtdb,
    load_gtdb_release,
    load_ltp,
    load_ltp_release,
    ltp_release_url,
)

BAC = (
    "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;"
    "s__Bacillus subtilis"
)
ARC = (
    "d__Archaea;p__Thermoproteota;c__Nitrososphaeria;o__Nitrososphaerales;"
    "f__Nitrosopumilaceae;g__Nitrosopumilus;s__Nitrosopumilus maritimus"
)


def rows(con, query):
    return con.execute(query).fetchall()


def same_tables(a, b, *tables):
    """Assert two connections hold the same rows in each table."""
    for table in tables:
        ours = sorted(rows(a, f"SELECT * FROM {table}"), key=str)
        assert ours == sorted(rows(b, f"SELECT * FROM {table}"), key=str), table


# --- GTDB ------------------------------------------------------------------------------


def test_gtdb_base_is_gtdbs_release_server(con):
    """miintax reads GTDB releases from GTDB's own server by default, the server miint
    also uses by default. miint knows the layout of a release under it."""
    assert GTDB_BASE == "https://data.gtdb.ecogenomic.org/releases"
    default = con.execute("SELECT current_setting('miint_gtdb_url')").fetchone()[0]
    assert default == GTDB_BASE


# The release's metadata files, which miintax reads, and its qc_failed file, which it
# doesn't.
GTDB_FILES = ("bac120_metadata_r232.tsv.gz", "ar53_metadata_r232.tsv.gz")
QC_FAILED = "auxillary_files/qc_failed_r232.tsv"


def gtdb_server(tmp_path):
    """A local directory laid out like GTDB's release 232: metadata at the release root
    and qc_failed under auxillary_files (GTDB's spelling)."""
    base = tmp_path / "gtdb"
    release = base / "release232" / "232.0"
    (release / "auxillary_files").mkdir(parents=True)
    write_metadata(
        release / "bac120_metadata_r232.tsv.gz", [("GB_GCA_000000003.1", BAC)]
    )
    write_metadata(release / "ar53_metadata_r232.tsv.gz", [("RS_GCF_000000002.1", ARC)])
    write_tsv(
        release / QC_FAILED,
        ["Accession", "GTDB taxonomy"],
        [["GCA_000000001.1", BAC]],
    )
    return str(base)


def assert_reads_like_the_files(cache, base, local):
    """Assert load_gtdb_release on base gives the same tables as load_gtdb on the
    release's files in local, the directory base serves."""
    release = f"{local}/release232/232.0"
    metadata = [f"{release}/{name}" for name in GTDB_FILES]
    with connect() as a, connect() as b:
        load_gtdb_release(a, 232, cache_dir=cache, base=base)
        load_gtdb(b, metadata)
        same_tables(a, b, "gtdb_raw", "gtdb_lineage")


def test_load_gtdb_release_reads_like_load_gtdb_and_caches(tmp_path, serve):
    """A release shortcut gives the same tables as the same metadata files given as
    paths. miint keeps each file it reads, as served, in the gtdb directory of
    miintax's cache, so later runs read the cache and need no network: here the
    server is gone by then. qc_failed, which miintax doesn't read, isn't
    downloaded."""
    local = gtdb_server(tmp_path)
    base, server = serve(local)
    cache = tmp_path / "cache"
    assert_reads_like_the_files(cache, base, local)
    for name in GTDB_FILES:
        assert (cache / "gtdb" / "232.0" / name).is_file(), name
    assert not (cache / "gtdb" / "232.0" / QC_FAILED.rsplit("/", 1)[-1]).exists()
    # Closed, not just stopped, so a request is refused rather than left waiting.
    server.shutdown()
    server.server_close()
    assert_reads_like_the_files(cache, base, local)


INPUTS = (
    "SELECT role, source, release, path, bytes, sha256 FROM build_inputs ORDER BY path"
)


def test_a_gtdb_release_records_each_file_it_read(tmp_path, serve):
    """A GTDB release's inputs are the metadata files miint keeps in the cache, as
    served: each with the release, the server it came from and its SHA-256, which is
    the served file's. A build from the cache records the same."""
    local = gtdb_server(tmp_path)
    base, server = serve(local)
    cache = tmp_path / "cache"
    with connect() as con:
        load_gtdb_release(con, 232, cache_dir=cache, base=base)
        downloaded = rows(con, INPUTS)
    expected = [
        recorded("GTDB metadata", base, cache / "gtdb" / "232.0" / name, "232")
        for name in sorted(GTDB_FILES)
    ]
    assert downloaded == expected
    served = Path(local) / "release232" / "232.0"
    assert [row[-1] for row in expected] == [
        recorded("GTDB metadata", base, served / name)[-1]
        for name in sorted(GTDB_FILES)
    ]
    server.shutdown()
    server.server_close()
    with connect() as con:
        load_gtdb_release(con, 232, cache_dir=cache, base=base)
        assert rows(con, INPUTS) == expected


def test_load_gtdb_release_leaves_miints_settings_as_they_were(con, tmp_path, serve):
    """load_gtdb_release points miint's GTDB server and cache at its own for its read
    only; the caller's settings are restored."""
    base, _ = serve(gtdb_server(tmp_path))
    con.execute("SET miint_gtdb_url = 'https://mirror.example/gtdb'")
    con.execute(f"SET miint_gtdb_cache_dir = '{tmp_path / 'callers'}'")
    load_gtdb_release(con, 232, cache_dir=tmp_path / "cache", base=base)
    settings = con.execute(
        "SELECT current_setting('miint_gtdb_url'), "
        "current_setting('miint_gtdb_cache_dir')"
    ).fetchone()
    assert settings == ("https://mirror.example/gtdb", str(tmp_path / "callers"))


def test_load_gtdb_release_restores_miints_settings_after_a_failure(con, tmp_path):
    """The settings are restored when the release can't be read, too."""
    base = tmp_path / "empty"
    base.mkdir()
    before = con.execute(
        "SELECT current_setting('miint_gtdb_url'), "
        "current_setting('miint_gtdb_cache_dir')"
    ).fetchone()
    with pytest.raises(ValueError, match="GTDB release 232"):
        load_gtdb_release(con, 232, cache_dir=tmp_path / "cache", base=str(base))
    after = con.execute(
        "SELECT current_setting('miint_gtdb_url'), "
        "current_setting('miint_gtdb_cache_dir')"
    ).fetchone()
    assert after == before


# --- LTP -------------------------------------------------------------------------------


def listing_entry(release, label, *files):
    return {
        "id": release,
        "label": label,
        "latest": None,
        "files": [
            {"id": fid, "label": name, "kind": "dataset", "name": name, "size": "0 KB"}
            for fid, name in files
        ],
    }


# Shaped like LTP's real listing: the duplicated LTP_02_2026, an LTPlus-only release,
# and the lowercase ltp_12_2020.csv are all real.
LISTING = {
    "releases": [
        listing_entry("LTP_02_2026", "July 2026", ("07_26_03", "ltplus_10_2022.csv")),
        listing_entry(
            "LTP_02_2026", "February 2026", ("02_26_02", "ltplus_10_02_2026.csv")
        ),
        listing_entry(
            "LTP_10_2024",
            "October 2024",
            ("01_24_1", "LTP_10_2024.arb"),
            ("01_24_3", None),
            ("01_24_2", "LTP_10_2024.csv"),
        ),
        listing_entry("LTP_12_2020", "December 2020", ("12_20_2", "ltp_12_2020.csv")),
        listing_entry("LTP_01_2099", "LTPlus only", ("01_99_1", "ltplus_01_2099.csv")),
    ]
}


def ltp_server(tmp_path, csv=b"A1\tBacillus subtilis\tBacteria;Bacillota\tx\t\n"):
    """A local stand-in for LTP's API: the release listing, and a downloads directory
    holding LTP_10_2024's csv under its file id."""
    listing = tmp_path / "listing.json"
    listing.write_text(json.dumps(LISTING))
    downloads = tmp_path / "downloads"
    downloads.mkdir()
    (downloads / "01_24_2").write_bytes(csv)
    return str(listing), str(downloads)


def test_ltp_releases_api():
    """LTP's site moved and now lists releases, and serves files by id, through one
    API."""
    assert LTP_RELEASES == "https://biocom.uib.es/opucheck-backend/api/releases"


@pytest.mark.parametrize(
    "release, file_id", [("LTP_10_2024", "01_24_2"), ("LTP_12_2020", "12_20_2")]
)
def test_ltp_release_url_finds_the_release_csv(con, tmp_path, release, file_id):
    """File ids are opaque, so the download URL is looked up in the listing: the one
    file named '<release>.csv', ignoring case."""
    listing, downloads = ltp_server(tmp_path)
    url = ltp_release_url(con, release, listing=listing, downloads=downloads)
    assert url == f"{downloads}/{file_id}"


def test_an_unknown_ltp_release_raises(con, tmp_path):
    """A release missing from the listing fails, listing the known ones."""
    listing, downloads = ltp_server(tmp_path)
    with pytest.raises(ValueError, match=r"LTP_99_9999.*LTP_10_2024"):
        ltp_release_url(con, "LTP_99_9999", listing=listing, downloads=downloads)


def test_a_duplicated_ltp_release_raises(con, tmp_path):
    """LTP's listing names two different releases LTP_02_2026; neither is guessed."""
    listing, downloads = ltp_server(tmp_path)
    with pytest.raises(ValueError, match="listed 2 times"):
        ltp_release_url(con, "LTP_02_2026", listing=listing, downloads=downloads)


def test_an_ltp_release_without_its_csv_raises(con, tmp_path):
    """Releases from 2026 on ship an LTPlus csv under another name, in a format not yet
    checked against pltax's reader. It fails, listing the release's files."""
    listing, downloads = ltp_server(tmp_path)
    with pytest.raises(ValueError, match="ltplus_01_2099.csv"):
        ltp_release_url(con, "LTP_01_2099", listing=listing, downloads=downloads)


def test_load_ltp_release_reads_like_load_ltp_and_caches(tmp_path):
    """A release shortcut gives the same tables as the downloaded csv given as a path,
    and caches the release in pltax's LTP parquet layout."""
    listing, downloads = ltp_server(tmp_path)
    cache = tmp_path / "cache"
    with connect() as a, connect() as b:
        load_ltp_release(
            a, "LTP_10_2024", cache_dir=cache, listing=listing, downloads=downloads
        )
        load_ltp(b, f"{downloads}/01_24_2")
        same_tables(a, b, "ltp_raw", "ltp_lineage")
        cached = cache / "ltp" / "LTP_10_2024.parquet"
        assert [d[0] for d in a.execute(f"SELECT * FROM '{cached}'").description] == [
            "accession_ltp",
            "lineage_ltp_species",
            "lineage_ltp",
            "_unused1",
            "_unused2",
        ]


def test_an_ltp_release_records_its_csvs_checksum(tmp_path):
    """An LTP release's input is its csv as downloaded, which the cache doesn't keep:
    its size and SHA-256 are computed when it is downloaded and kept in the cached
    parquet, so a build from the cache records the same. The source is the listing
    the release was looked up in, and the path the csv's URL."""
    csv = b"A1\tBacillus subtilis\tBacteria;Bacillota\tx\t\n"
    listing, downloads = ltp_server(tmp_path, csv=csv)
    cache = tmp_path / "cache"
    expected = [
        (
            "LTP",
            listing,
            "LTP_10_2024",
            f"{downloads}/01_24_2",
            len(csv),
            hashlib.sha256(csv).hexdigest(),
        )
    ]
    with connect() as con:
        load_ltp_release(
            con, "LTP_10_2024", cache_dir=cache, listing=listing, downloads=downloads
        )
        assert rows(con, INPUTS) == expected
    Path(downloads, "01_24_2").rename(Path(downloads, "moved"))
    with connect() as con:
        load_ltp_release(
            con, "LTP_10_2024", cache_dir=cache, listing=listing, downloads=downloads
        )
        assert rows(con, INPUTS) == expected


def test_an_ltp_release_cached_without_its_checksum_is_refused(tmp_path):
    """A release cached before miintax kept the csv's checksum can't say what was
    read: it is refused, naming the file, which can be removed so that the next build
    downloads the csv again. The file is left as it was."""
    listing, downloads = ltp_server(tmp_path)
    cached = tmp_path / "cache" / "ltp" / "LTP_10_2024.parquet"
    cached.parent.mkdir(parents=True)
    with connect() as con:
        con.execute(
            "COPY (SELECT 'A1' AS accession_ltp, 'Bacillus subtilis' AS "
            "lineage_ltp_species, 'Bacteria' AS lineage_ltp, 'x' AS _unused1, "
            f"NULL::VARCHAR AS _unused2) TO '{cached}' "
            f"(FORMAT parquet, KV_METADATA {{miintax_source: '{listing}'}})"
        )
    before = cached.read_bytes()
    with connect() as con, pytest.raises(ValueError) as failure:
        load_ltp_release(
            con,
            "LTP_10_2024",
            cache_dir=tmp_path / "cache",
            listing=listing,
            downloads=downloads,
        )
    assert re.search(re.escape(str(cached)), str(failure.value))
    assert "remove it" in str(failure.value)
    assert cached.read_bytes() == before


def test_an_ltp_release_outside_cp1252_raises_naming_the_release(tmp_path):
    """A byte cp1252 leaves undefined fails while caching too, naming the release."""
    listing, downloads = ltp_server(tmp_path, csv=b"A1\tFoo \x81bar\tBacteria\tx\t\n")
    with duckdb.connect() as con, pytest.raises(ValueError, match="LTP_10_2024"):
        load_ltp_release(
            con,
            "LTP_10_2024",
            cache_dir=tmp_path / "cache",
            listing=listing,
            downloads=downloads,
        )


# --- the cache -------------------------------------------------------------------------


def test_cache_table_writes_once_then_reuses(con, tmp_path):
    """The first call reads the source and writes the cache. Later calls read only the
    cache: here the source no longer exists and the call still succeeds."""
    source = write_tsv(tmp_path / "m.tsv", ["accession"], [["a"]])
    path = tmp_path / "cache" / "m.parquet"
    reader = cache_table(con, f"SELECT * FROM read_csv('{source}')", path)
    assert path.is_file()
    assert rows(con, reader) == [("a",)]
    missing = f"SELECT * FROM read_csv('{tmp_path / 'gone.tsv'}')"
    assert rows(con, cache_table(con, missing, path)) == [("a",)]


def test_a_failed_cache_write_leaves_no_cache_file(con, tmp_path):
    """A download that fails must not leave a file that a later run would trust."""
    path = tmp_path / "cache" / "m.parquet"
    missing = f"SELECT * FROM read_csv('{tmp_path / 'gone.tsv'}')"
    with pytest.raises(duckdb.Error):
        cache_table(con, missing, path)
    assert not path.exists()


def test_cache_root(tmp_path, monkeypatch):
    """An explicit directory wins, then MIINTAX_CACHE_DIR, then the XDG cache
    directory, then ~/.cache. Never the current directory, which is where pltax put
    its cache."""
    monkeypatch.delenv("MIINTAX_CACHE_DIR", raising=False)
    monkeypatch.delenv("XDG_CACHE_HOME", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    assert cache_root() == tmp_path / "home" / ".cache" / "miintax"
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "xdg"))
    assert cache_root() == tmp_path / "xdg" / "miintax"
    monkeypatch.setenv("MIINTAX_CACHE_DIR", str(tmp_path / "env"))
    assert cache_root() == tmp_path / "env"
    assert cache_root(tmp_path / "arg") == tmp_path / "arg"


# --- review fixes ----------------------------------------------------------------------


@pytest.mark.parametrize("before", [True, False])
def test_cache_table_leaves_force_download_as_it_was(con, tmp_path, before):
    """Caching turns on whole-file downloads for its own read only; the caller's
    setting is restored, whatever it was."""
    con.execute(f"SET force_download = {str(before).lower()}")
    source = write_tsv(tmp_path / "m.tsv", ["accession"], [["a"]])
    cache_table(con, f"SELECT * FROM read_csv('{source}')", tmp_path / "m.parquet")
    setting = con.execute("SELECT current_setting('force_download')").fetchone()[0]
    assert setting is before


def test_a_failed_gtdb_release_names_the_release(con, tmp_path):
    """A release whose files can't be read fails with a ValueError naming the release,
    as the LTP shortcut does."""
    base = tmp_path / "empty"
    base.mkdir()
    with pytest.raises(ValueError, match="GTDB release 232"):
        load_gtdb_release(con, 232, cache_dir=tmp_path / "cache", base=str(base))


def test_a_failed_gtdb_release_names_the_release_once(con, tmp_path):
    """The error names the release and the file that failed once, rather than
    repeating the release in nested messages."""
    base = tmp_path / "empty"
    base.mkdir()
    with pytest.raises(ValueError) as failure:
        load_gtdb_release(con, 232, cache_dir=tmp_path / "cache", base=str(base))
    assert str(failure.value).count("GTDB release 232") == 1, failure.value


def test_a_cache_written_from_another_ltp_listing_is_refused(tmp_path):
    """The same holds for LTP: the cached release records the listing it came from."""
    (tmp_path / "first").mkdir()
    (tmp_path / "second").mkdir()
    first = ltp_server(tmp_path / "first")
    second = ltp_server(tmp_path / "second")
    cache = tmp_path / "cache"
    with connect() as con:
        load_ltp_release(
            con, "LTP_10_2024", cache_dir=cache, listing=first[0], downloads=first[1]
        )
    with duckdb.connect() as con, pytest.raises(ValueError, match="written from"):
        load_ltp_release(
            con, "LTP_10_2024", cache_dir=cache, listing=second[0], downloads=second[1]
        )
