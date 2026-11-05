# miintax

miintax builds the [Greengenes2](https://ftp.microbio.me/greengenes_release/) backbone
taxonomy. It combines GTDB's genome taxonomy with LTP's type-strain 16S taxonomy, using
GTDB names, for the tips of the GG2 placement tree. The result is the input to tax2tree.

miintax runs on [DuckDB](https://duckdb.org) with the
[duckdb-miint](https://github.com/the-miint/duckdb-miint) extension. It replaces pltax, the
earlier polars implementation in `pltax/`, which is kept until the port is verified.

**Status:** under construction. `DESIGN.md` has the design, the milestones and their
status.

## Development

```bash
conda create -n miintax -c conda-forge python=3.12 pip
conda activate miintax
pip install -e '.[dev]'
pytest                                               # unit tests
MIINT_EXTENSION=/path/to/miint.duckdb_extension pytest   # also runs tests that need miint
ruff check . && ruff format --check .
```

`MIINT_EXTENSION` must point at a miint build for the same DuckDB version as the
installed `duckdb` package (currently 2.0.0).
