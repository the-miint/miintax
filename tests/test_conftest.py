"""The test run's guarantees: every test connection has miint, and a run without
miint stops with the reason instead of skipping tests."""

import re

import pytest
from conftest import require_miint

from miintax.db import MIINT_FUNCTIONS


def test_every_test_connection_has_miint(con):
    """miint is a core dependency, so the con fixture is miintax's own connection,
    with every miint function miintax calls."""
    names = con.execute("SELECT function_name FROM duckdb_functions()").fetchall()
    assert set(MIINT_FUNCTIONS) <= {name for (name,) in names}


def test_require_miint_stops_the_run_with_the_reason(tmp_path, monkeypatch):
    """Without miint the run stops before any test runs, saying why. Skipping instead
    would let a run without miint pass."""
    missing = tmp_path / "nope.duckdb_extension"
    monkeypatch.setenv("MIINT_EXTENSION", str(missing))
    with pytest.raises(pytest.UsageError, match=re.escape(str(missing))):
        require_miint()
