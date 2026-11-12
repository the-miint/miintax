# miintax

miintax builds the [Greengenes2](https://ftp.microbio.me/greengenes_release/) backbone
taxonomy. It combines GTDB's genome taxonomy with LTP's type-strain 16S taxonomy, using
GTDB names, for the tips of the GG2 placement tree. The result is the input to tax2tree.

miintax runs on [DuckDB](https://duckdb.org) with the
[duckdb-miint](https://github.com/the-miint/duckdb-miint) extension. It replaces pltax, the
earlier polars implementation, and reproduces its output apart from documented
differences. pltax is in this repository's history at commit `8340342`.

**Status:** the port is done; fixes to pltax's known defects come next. `DESIGN.md` has
the design, the milestones and their status.

## Usage

```bash
miintax build \
  --gtdb-metadata bac120_metadata_r232.tsv.gz --gtdb-metadata ar53_metadata_r232.tsv.gz \
  --gtdb-qc-failed qc_failed_r232.tsv --ltp LTP_10_2024.csv \
  --taxdump taxdump.tar.gz --tree placement.rt.nwk --output gg2
```

This writes `gg2.primary.tsv` and `gg2.secondary.tsv` for tax2tree, and keeps every
stage in `gg2.duckdb`. `--gtdb-release 232` and `--ltp-release LTP_10_2024` download a
release once into a cache instead. `miintax build --help` lists every option.

## Development

```bash
conda create -n miintax -c conda-forge python=3.12 pip
conda activate miintax
pip install -e '.[dev]'
pytest                                               # unit tests
MIINTAX_PARITY_DIR=/path/to/miintax-parity pytest    # also the parity tests
ruff check . && ruff format --check .
```

miint is required. It is installed from its repository on first use, or loaded from a
local build that `MIINT_EXTENSION` names, which must be built for the same DuckDB version
as the installed `duckdb` package (currently 2.0.0).
