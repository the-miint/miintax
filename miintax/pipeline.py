"""build(): every stage, from the inputs to the taxonomy tables, on one connection."""

import logging
import time

from miintax.exact import exact_pass
from miintax.output import build_outputs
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
    gtdb_qc_failed=None,
    gtdb_release=None,
    ltp=None,
    ltp_release=None,
    taxdump=None,
    cache_dir=None,
):
    """Build the taxonomy on con from the inputs, keeping every stage's table.

    GTDB comes from its files (gtdb_metadata, a list, and optionally gtdb_qc_failed) or
    from a release (gtdb_release), and LTP from its csv (ltp) or a release
    (ltp_release): exactly one of each. A release is downloaded once into cache_dir,
    by default the miintax cache. taxdump is a .tar.gz or an extracted directory;
    without one, miint reads NCBI's current dump. tree is a Newick file.

    The arguments are checked before any input is read. Then GTDB, LTP, the NCBI names
    and the tree are loaded, the exact, polyphyletic and type-strain passes run, and
    the taxonomy tables and provenance are built and their invariants checked, into
    invariant_violations; write_outputs writes the files."""
    if bool(gtdb_metadata) == (gtdb_release is not None):
        raise ValueError("give exactly one of gtdb_metadata and gtdb_release")
    if gtdb_qc_failed is not None and not gtdb_metadata:
        raise ValueError("gtdb_qc_failed needs gtdb_metadata")
    if (ltp is None) == (ltp_release is None):
        raise ValueError("give exactly one of ltp and ltp_release")

    start = time.perf_counter()
    if gtdb_release is None:
        load_gtdb(con, gtdb_metadata, gtdb_qc_failed)
    else:
        load_gtdb_release(con, gtdb_release, cache_dir=cache_dir)
    if ltp_release is None:
        load_ltp(con, ltp)
    else:
        load_ltp_release(con, ltp_release, cache_dir=cache_dir)
    load_ncbi(con, taxdump)
    load_tree(con, tree)
    exact_pass(con)
    phylo_pass(con)
    type_strain_pass(con)
    build_outputs(con)
    log.info("build: %.1f s", time.perf_counter() - start)
