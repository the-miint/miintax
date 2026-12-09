"""build(): every stage, from the inputs to the taxonomy tables, on one connection."""

import importlib.metadata
import logging
import time

from miintax.corrections import LTP_CORRECTIONS, correct_ltp, follow_current_names
from miintax.db import installed_version
from miintax.exact import exact_pass
from miintax.ledger import build_ledger
from miintax.output import build_outputs
from miintax.overrides import read_overrides
from miintax.phylo import phylo_pass
from miintax.sources import (
    load_gtdb,
    load_gtdb_release,
    load_ltp,
    load_ltp_release,
    load_ncbi,
)
from miintax.tree import load_tree
from miintax.typestrain import type_strain_pass

log = logging.getLogger(__name__)


def build(
    con,
    *,
    tree,
    gtdb_metadata=(),
    gtdb_release=None,
    ltp=None,
    ltp_release=None,
    taxdump=None,
    cache_dir=None,
    ltp_corrections=LTP_CORRECTIONS,
    overrides=None,
):
    """Build the taxonomy on con from the inputs, keeping every stage's table.

    GTDB comes from its metadata files (gtdb_metadata, a list) or from a release
    (gtdb_release), and LTP from its csv (ltp) or a release
    (ltp_release): exactly one of each. A release is downloaded once into cache_dir,
    by default the miintax cache. taxdump is a .tar.gz or an extracted directory;
    without one, NCBI's current dump is downloaded into cache_dir, once a day. tree is
    a Newick file.
    ltp_corrections is a file of corrections to LTP's records, by default miintax's
    own; an empty file corrects nothing. overrides is a file of curated lineages for
    tree tips, one line per tip; without one, the build overrides nothing.

    The arguments are checked before any input is read. Then build_info records the
    miintax, DuckDB and miint the build runs with; GTDB, LTP and the NCBI
    names are loaded, LTP's records corrected and their genera brought to their
    current names, the tree and the overrides loaded, the exact,
    polyphyletic and type-strain passes run,
    the taxonomy tables and provenance are built, the overrides applied last, and
    their invariants checked, into
    invariant_violations, and the ledger is built: a row per record read, and every
    decision on it. Each loader records the files it read in build_inputs.
    write_outputs writes the two files, and write_ledger then the ledger."""
    if bool(gtdb_metadata) == (gtdb_release is not None):
        raise ValueError("give exactly one of gtdb_metadata and gtdb_release")
    if (ltp is None) == (ltp_release is None):
        raise ValueError("give exactly one of ltp and ltp_release")

    start = time.perf_counter()
    _record_versions(con)
    if gtdb_release is None:
        load_gtdb(con, gtdb_metadata)
    else:
        load_gtdb_release(con, gtdb_release, cache_dir=cache_dir)
    if ltp_release is None:
        load_ltp(con, ltp)
    else:
        load_ltp_release(con, ltp_release, cache_dir=cache_dir)
    load_ncbi(con, taxdump, cache_dir=cache_dir)
    correct_ltp(con, ltp_corrections)
    follow_current_names(con)
    load_tree(con, tree)
    read_overrides(con, overrides)
    exact_pass(con)
    phylo_pass(con)
    type_strain_pass(con)
    build_outputs(con)
    build_ledger(con)
    log.info("build: %.1f s", time.perf_counter() - start)


def _record_versions(con):
    """Create build_info(item, version): the miintax, DuckDB and miint versions con
    runs, so an output can be traced to them."""
    duckdb_version = con.execute("SELECT library_version FROM pragma_version()")
    versions = [
        ("miintax", importlib.metadata.version("miintax")),
        ("duckdb", duckdb_version.fetchone()[0]),
        ("miint", installed_version(con)),
    ]
    con.execute("CREATE TABLE build_info (item VARCHAR, version VARCHAR)")
    con.executemany("INSERT INTO build_info VALUES (?, ?)", versions)
