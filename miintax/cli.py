"""The miintax command line: `miintax build`.

A usage error exits 2 before any input is read or the database is created. A build
never reuses an output: an existing database or TSV is a usage error. miint is loaded
before the database is created, so a miint that fails to load leaves nothing behind. A
failure during the build exits 1, printing the reason; the database is kept as far as
the build got, for inspection.
"""

import argparse
import logging
import os
import sys

import duckdb

from miintax.db import MiintUnavailable, connect
from miintax.output import write_outputs
from miintax.pipeline import build

# The failures a build reports as 'miintax: error: <message>', without a traceback.
_FAILURES = (ValueError, OSError, MiintUnavailable, duckdb.Error)


def _parser():
    """The parser for miintax, and its build subcommand's."""
    parser = argparse.ArgumentParser(
        prog="miintax",
        description="Build the Greengenes2 backbone taxonomy with DuckDB and miint.",
    )
    commands = parser.add_subparsers(dest="command", required=True)
    build_parser = commands.add_parser(
        "build",
        help="build the taxonomy files",
        description=(
            "Combine GTDB's genome taxonomy with LTP's type-strain taxonomy for the "
            "tips of the tree, and write PREFIX.primary.tsv and "
            "PREFIX.secondary.tsv for tax2tree."
        ),
    )
    gtdb = build_parser.add_argument_group(
        "GTDB", "GTDB's files, or a release: one or the other"
    )
    gtdb.add_argument(
        "--gtdb-metadata",
        action="append",
        default=[],
        metavar="PATH",
        help=(
            "a metadata file named as GTDB names it (bac120_metadata_r232.tsv.gz), a "
            "URL, or a directory holding one release's files; repeatable"
        ),
    )
    gtdb.add_argument(
        "--gtdb-qc-failed", metavar="PATH", help="qc_failed, with --gtdb-metadata"
    )
    gtdb.add_argument(
        "--gtdb-release",
        metavar="R",
        help="GTDB release R's files (e.g. 232), downloaded once into the cache",
    )
    ltp = build_parser.add_argument_group("LTP", "LTP's csv, or a release")
    ltp.add_argument("--ltp", metavar="PATH", help="LTP's csv, or a URL")
    ltp.add_argument(
        "--ltp-release",
        metavar="LTP_MM_YYYY",
        help="that LTP release's csv, downloaded once into the cache",
    )
    build_parser.add_argument(
        "--taxdump",
        metavar="PATH",
        help="the NCBI taxdump, a .tar.gz or a directory; without it, NCBI's current one",
    )
    build_parser.add_argument(
        "--tree", required=True, metavar="NEWICK", help="the tree, in Newick"
    )
    build_parser.add_argument(
        "--output",
        required=True,
        metavar="PREFIX",
        help="write PREFIX.primary.tsv and PREFIX.secondary.tsv",
    )
    build_parser.add_argument(
        "--database",
        metavar="PATH",
        help=(
            "the DuckDB database to keep every stage in (default PREFIX.duckdb), "
            "which must not exist; ':memory:' keeps none"
        ),
    )
    build_parser.add_argument(
        "--miint-extension",
        metavar="PATH",
        help="a local miint build to load (default: $MIINT_EXTENSION, or miint's "
        "repository)",
    )
    return parser, build_parser


def _check(build_parser, args):
    """Report a usage error, which exits 2, unless the arguments make one build whose
    outputs don't exist yet. Return the database path."""
    if bool(args.gtdb_metadata) == (args.gtdb_release is not None):
        build_parser.error("give exactly one of --gtdb-metadata and --gtdb-release")
    if args.gtdb_qc_failed is not None and not args.gtdb_metadata:
        build_parser.error("--gtdb-qc-failed needs --gtdb-metadata")
    if (args.ltp is None) == (args.ltp_release is None):
        build_parser.error("give exactly one of --ltp and --ltp-release")
    directory = os.path.dirname(args.output) or "."
    if not os.path.isdir(directory):
        build_parser.error(f"the output directory {directory} does not exist")
    if os.path.isdir(args.output) or args.output.endswith(("/", os.sep)):
        build_parser.error(
            f"--output names a directory, not a file prefix: {args.output}"
        )
    database = args.database or f"{args.output}.duckdb"
    if database != ":memory:" and os.path.lexists(database):
        build_parser.error(f"{database} exists: remove it or pass --database")
    for name in ("primary", "secondary"):
        path = f"{args.output}.{name}.tsv"
        if os.path.lexists(path):
            build_parser.error(f"{path} exists: remove it or choose another --output")
    return database


def main(argv=None):
    """Run the command line on argv (default sys.argv[1:]) and return the exit
    status."""
    parser, build_parser = _parser()
    args = parser.parse_args(argv)
    database = _check(build_parser, args)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(name)s: %(message)s",
        stream=sys.stderr,
    )
    try:
        if database != ":memory:":
            # Load miint without the database first, so a failure creates no file.
            connect(extension=args.miint_extension).close()
        with connect(database, extension=args.miint_extension) as con:
            build(
                con,
                tree=args.tree,
                gtdb_metadata=args.gtdb_metadata,
                gtdb_qc_failed=args.gtdb_qc_failed,
                gtdb_release=args.gtdb_release,
                ltp=args.ltp,
                ltp_release=args.ltp_release,
                taxdump=args.taxdump,
            )
            write_outputs(con, args.output)
    except _FAILURES as error:
        print(f"miintax: error: {error}", file=sys.stderr)
        if database != ":memory:" and os.path.exists(database):
            print(
                f"miintax: {database} keeps the stages built before the failure; "
                "remove it, or pass another --database, to rerun",
                file=sys.stderr,
            )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
