# miintax

miintax builds the [Greengenes2](https://ftp.microbio.me/greengenes_release/) backbone
taxonomy. It combines GTDB's genome taxonomy with LTP's type-strain 16S taxonomy, using
GTDB names, for the tips of the GG2 placement tree. The result is the input to tax2tree.

miintax runs on [DuckDB](https://duckdb.org) with the
[duckdb-miint](https://github.com/the-miint/duckdb-miint) extension. It replaces pltax, the
earlier polars implementation, and reproduces its output apart from documented
differences. pltax is in this repository's history at commit `8340342`.

**Status:** the port is done, with the tools for measuring changes (`check` and
`diff`), and the fixes to pltax's known defects have begun. An LTP record whose type
strain has a genome in GTDB now takes GTDB's lineage for that genome; the other records
are placed by their names and the tree, and a record of a genus GTDB splits, left above
genus, takes the ranks all of that genus's GTDB genomes share. The secondary file
completes records from LTP as one taxonomy with the primary file, so a build of today's
inputs holds every invariant below. LTP's typos and outdated names are corrected, each
correction checked against NCBI and GTDB at every build. Lineages now use miint's
shared lineage schema, and miint makes four of the five invariant checks. `DESIGN.md`
has the design, the milestones and their status.

## Usage

```bash
miintax build \
  --gtdb-metadata bac120_metadata_r232.tsv.gz --gtdb-metadata ar53_metadata_r232.tsv.gz \
  --ltp LTP_10_2024.csv --taxdump taxdump.tar.gz --tree placement.rt.nwk --output gg2
```

This writes `gg2.primary.tsv` and `gg2.secondary.tsv` for tax2tree, and keeps every
stage in `gg2.duckdb`, with the miintax, DuckDB and miint versions it ran with in
`build_info`. miintax reads GTDB's metadata only: GTDB's `qc_failed` file, of
genomes that failed GTDB's quality checks, isn't used. `--gtdb-release 232` and
`--ltp-release LTP_10_2024` download a release once into a cache instead. `miintax build
--help` lists every option.

LTP's records are corrected from `miintax/data/ltp-corrections.ndjson`: spelling fixes,
and renamings that both NCBI and GTDB confirm. Each correction states the value it
expects; one that no longer matches LTP fails the build, and one the inputs don't
confirm is skipped with a warning. `--ltp-corrections PATH` uses another file, and an
empty file corrects nothing.

Before writing, a build checks that its outputs hold five invariants, all but the
third with duckdb-miint's `taxonomy_violations`, the checks tax2tree makes of its input:
- each label has exactly one parent, over both files;
- each id appears once per file;
- every id is a tip of the tree;
- no rank is empty above a set one;
- every name is one tax2tree accepts: none is empty, has whitespace at either end,
  starts with a rank prefix or holds `;`.

If one is violated, the build writes neither file, exits 1 and says which. The
violations stay in `invariant_violations` in the database. `--allow-violations` writes
the files anyway, for measuring a build rather than for a release.

```bash
miintax check gg2 --tree placement.rt.nwk          # the invariant report for any output
miintax diff old new --details changes.tsv         # what changed between two outputs
```

`check` reads only the two files and the tree, so it works on pltax's output too.
`diff` compares two outputs line by line, explaining each change with the provenance in
each side's database (`old.duckdb`, `new.duckdb`) where there is one. Both exit 0 when
all is well (every invariant holds, or the outputs are identical), 1 when not, and 2
when they couldn't tell.

## Development

```bash
conda create -n miintax -c conda-forge python=3.12 pip
conda activate miintax
pip install -e '.[dev]'                              # includes pytest-xdist, which pytest needs
pytest                                               # unit tests, in parallel
pytest -n 0                                          # the same, serially
MIINTAX_PARITY_DIR=/path/to/miintax-parity pytest    # also the parity tests
ruff check . && ruff format --check .
```

miint v1.2.0 or later is required. On first use it is installed from miint's release
builds at `https://ftp.microbio.me/pub/miint/tagged` (`MIINT_REPOSITORY` names another
repository) into miintax's own extension directory,
`~/.cache/miintax/duckdb-extensions` (`MIINT_EXTENSION_DIRECTORY` moves it). Or
`MIINT_EXTENSION` names a local build, which must be built for the same DuckDB version
as the installed `duckdb` package (currently 2.0.0).
