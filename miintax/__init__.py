"""Build the Greengenes2 backbone taxonomy with DuckDB and duckdb-miint."""

from miintax.db import connect
from miintax.pipeline import build

__all__ = ["build", "connect"]
