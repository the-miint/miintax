"""The miintax command line: `miintax build`, `miintax check` and `miintax diff`.

build: a usage error exits 2 before any input is read or the database is created. A
build never reuses an output: an existing database, TSV or ledger is a usage error,
and the ledger is written after the two TSVs, only with them. A ledger that can't be
written fails the build before either TSV is written. miint is loaded before the
database is created, so a miint that fails to load leaves nothing behind. A failure during the build exits 1, printing the reason; the database is kept
as far as the build got, for inspection. Outputs that violate an invariant are a
failure, unless --allow-violations.

check and diff exit as diff(1) does: 0 when every invariant holds or the outputs are
identical, 1 when one is violated or they differ, and 2 when they can't tell: a usage
error, or an input that can't be read.
"""

import argparse
import logging
import os
import sys

import duckdb

from miintax.corrections import LTP_CORRECTIONS
from miintax.db import MiintUnavailable, connect
from miintax.diff import SIDES, diff_outputs, read_side
from miintax.diff import report as diff_report
from miintax.invariants import InvariantViolations, check_invariants
from miintax.invariants import report as invariant_report
from miintax.ledger import check_ledger, write_ledger
from miintax.output import read_outputs, write_outputs
from miintax.pipeline import build
from miintax.sql import literal
from miintax.tree import load_tree

# The failures reported as 'miintax: error: <message>', without a traceback.
_FAILURES = (ValueError, OSError, MiintUnavailable, duckdb.Error)


def _parser():
    """The parser for miintax, and its subcommands' parsers by name."""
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
            "PREFIX.secondary.tsv for tax2tree, and PREFIX.ledger.tsv.gz: every "
            "record read, what was decided about it and why, and the inputs' "
            "checksums."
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
    ltp.add_argument(
        "--ltp-corrections",
        default=LTP_CORRECTIONS,
        metavar="PATH",
        help=(
            "corrections to LTP's records, one JSON object per line (default: "
            "miintax's own); an empty file corrects nothing"
        ),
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
        "--overrides",
        metavar="PATH",
        help=(
            "curated lineages for tips of the tree, one JSON object per line, one "
            "line per tip (default: none)"
        ),
    )
    build_parser.add_argument(
        "--output",
        required=True,
        metavar="PREFIX",
        help=(
            "write PREFIX.primary.tsv and PREFIX.secondary.tsv, and beside them "
            "PREFIX.ledger.tsv.gz, every record read and what was decided about it"
        ),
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
        "--allow-violations",
        action="store_true",
        help=(
            "write the files even if they violate an invariant (see miintax check); "
            "for measuring a build, not for a release"
        ),
    )

    check_parser = commands.add_parser(
        "check",
        help="check an output's invariants",
        description=(
            "Check the invariants of PREFIX.primary.tsv and PREFIX.secondary.tsv: "
            "each label has one parent, each id appears once per file, every id is a "
            "tip of the tree, no rank is empty above a set one, and every name is one "
            "tax2tree accepts. Exits 0 if all hold, 1 if any is violated, 2 if the "
            "check can't be made."
        ),
    )
    check_parser.add_argument("prefix", metavar="PREFIX", help="the output to check")
    check_parser.add_argument(
        "--tree", required=True, metavar="NEWICK", help="the tree, in Newick"
    )
    check_parser.add_argument(
        "--details",
        metavar="PATH",
        help="write every violation to PATH, which must not exist, as a TSV",
    )

    diff_parser = commands.add_parser(
        "diff",
        help="compare two outputs",
        description=(
            "Compare the outputs at prefixes OLD and NEW line by line, with each "
            "side's provenance from its database. Exits 0 if they are identical, 1 "
            "if they differ, 2 if they can't be compared."
        ),
    )
    diff_parser.add_argument("old", metavar="OLD", help="the old output's prefix")
    diff_parser.add_argument("new", metavar="NEW", help="the new output's prefix")
    for side in SIDES:
        diff_parser.add_argument(
            f"--{side}-database",
            metavar="PATH",
            help=f"the {side} output's database (default {side.upper()}.duckdb, if it "
            "exists)",
        )
    diff_parser.add_argument(
        "--details",
        metavar="PATH",
        help="write every changed line to PATH, which must not exist, as a TSV",
    )

    for command in (build_parser, check_parser, diff_parser):
        command.add_argument(
            "--miint-extension",
            metavar="PATH",
            help="a local miint build to load (default: $MIINT_EXTENSION, or miint's "
            "repository)",
        )
    return parser, {"build": build_parser, "check": check_parser, "diff": diff_parser}


def _check_build(build_parser, args):
    """Report a usage error, which exits 2, unless the arguments make one build whose
    outputs don't exist yet. Return the database path."""
    if bool(args.gtdb_metadata) == (args.gtdb_release is not None):
        build_parser.error("give exactly one of --gtdb-metadata and --gtdb-release")
    if (args.ltp is None) == (args.ltp_release is None):
        build_parser.error("give exactly one of --ltp and --ltp-release")
    if not os.path.isfile(args.ltp_corrections):
        build_parser.error(f"--ltp-corrections: no file {args.ltp_corrections}")
    if args.overrides is not None and not os.path.isfile(args.overrides):
        build_parser.error(f"--overrides: no file {args.overrides}")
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
    for name in ("primary.tsv", "secondary.tsv", "ledger.tsv.gz"):
        path = f"{args.output}.{name}"
        if os.path.lexists(path):
            build_parser.error(f"{path} exists: remove it or choose another --output")
    return database


def _build(build_parser, args):
    """Run miintax build, and return its exit status."""
    database = _check_build(build_parser, args)
    try:
        if database != ":memory:":
            # Load miint without the database first, so a failure creates no file.
            connect(extension=args.miint_extension).close()
        with connect(database, extension=args.miint_extension) as con:
            build(
                con,
                tree=args.tree,
                gtdb_metadata=args.gtdb_metadata,
                gtdb_release=args.gtdb_release,
                ltp=args.ltp,
                ltp_release=args.ltp_release,
                taxdump=args.taxdump,
                ltp_corrections=args.ltp_corrections,
                overrides=args.overrides,
            )
            # A ledger that can't be written must not leave the two files without
            # one, which the next build would refuse to overwrite.
            check_ledger(con, args.output)
            write_outputs(con, args.output, allow_violations=args.allow_violations)
            write_ledger(con, args.output)
    except _FAILURES as error:
        print(f"miintax: error: {error}", file=sys.stderr)
        if database != ":memory:" and os.path.exists(database):
            if isinstance(error, InvariantViolations):
                kept = "every stage, and the violations in invariant_violations"
            else:
                kept = "the stages built before the failure"
            print(
                f"miintax: {database} keeps {kept}; remove it, or pass another "
                "--database, to rerun",
                file=sys.stderr,
            )
        return 1
    return 0


def _refuse_existing_details(parser, args):
    """Report a usage error, which exits 2, if --details names a file that exists:
    it is never overwritten, since a slip could name an output's own TSV."""
    if args.details and os.path.lexists(args.details):
        parser.error(f"{args.details} exists: remove it or choose another --details")


def _write_details(con, query, path):
    """Write query's rows to path as a TSV with a header, NULL as an empty field."""
    con.execute(
        f"COPY ({query}) TO {literal(path)} (FORMAT csv, DELIMITER '\t', HEADER true)"
    )


def _check(check_parser, args):
    """Run miintax check, and return its exit status."""
    _refuse_existing_details(check_parser, args)
    try:
        with connect(extension=args.miint_extension) as con:
            read_outputs(con, args.prefix, "lines")
            load_tree(con, args.tree)
            check_invariants(con)
            print(invariant_report(con))
            if args.details:
                _write_details(
                    con,
                    "SELECT * FROM invariant_violations "
                    "ORDER BY invariant, file, id, label",
                    args.details,
                )
            violated = con.execute(
                "SELECT count(*) FROM invariant_violations"
            ).fetchone()[0]
    except _FAILURES as error:
        print(f"miintax: error: {error}", file=sys.stderr)
        return 2
    return 1 if violated else 0


def _diff(diff_parser, args):
    """Run miintax diff, and return its exit status."""
    _refuse_existing_details(diff_parser, args)
    try:
        with connect(extension=args.miint_extension) as con:
            for side in SIDES:
                prefix = getattr(args, side)
                database = read_side(
                    con, side, prefix, getattr(args, f"{side}_database")
                )
                source = f"provenance: {database}" if database else "no provenance"
                print(f"{side}: {prefix} ({source})")
            diff_outputs(con)
            print(diff_report(con))
            if args.details:
                _write_details(
                    con, "SELECT * FROM output_diff ORDER BY file, id", args.details
                )
            changed = con.execute("SELECT count(*) FROM output_diff").fetchone()[0]
    except _FAILURES as error:
        print(f"miintax: error: {error}", file=sys.stderr)
        return 2
    return 1 if changed else 0


def main(argv=None):
    """Run the command line on argv (default sys.argv[1:]) and return the exit
    status."""
    parser, commands = _parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.command == "build" else logging.WARNING,
        format="%(asctime)s %(name)s: %(message)s",
        stream=sys.stderr,
    )
    if args.command == "build":
        return _build(commands["build"], args)
    if args.command == "check":
        return _check(commands["check"], args)
    return _diff(commands["diff"], args)


if __name__ == "__main__":
    sys.exit(main())
