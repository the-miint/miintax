"""Fixtures for the test tiers.

unit    Plain in-memory DuckDB. Needs nothing else, and is always run.
miint   Marked @pytest.mark.miint. Needs MIINT_EXTENSION: the path to a miint
        .duckdb_extension built for the installed duckdb.
parity  Marked @pytest.mark.parity. Needs MIINTAX_PARITY_DIR: the pltax reference
        directory (miintax-parity/), whose files are checked against its
        manifest.json before use.

A tier whose variable is unset is skipped, and the reason appears in pytest's
summary.
"""

import functools
import os

import duckdb
import pytest
from reference import ParityReference

_TIERS = {
    "miint": (
        "MIINT_EXTENSION",
        "MIINT_EXTENSION is not set; point it at a miint .duckdb_extension built for "
        "the installed duckdb",
    ),
    "parity": (
        "MIINTAX_PARITY_DIR",
        "MIINTAX_PARITY_DIR is not set; point it at the pltax reference directory "
        "(miintax-parity/)",
    ),
}


def pytest_runtest_setup(item):
    """Skip a tier's tests when its variable is unset. The marker is the one place a
    test's tier is declared."""
    for marker, (variable, reason) in _TIERS.items():
        if item.get_closest_marker(marker) and not os.environ.get(variable):
            pytest.skip(reason)


def _require_marker(request, marker):
    if request.node.get_closest_marker(marker) is None:
        pytest.fail(f"tests using this fixture must be marked @pytest.mark.{marker}")


@pytest.fixture
def con():
    """An in-memory DuckDB connection without miint."""
    with duckdb.connect() as connection:
        yield connection


@pytest.fixture
def miint_extension(request):
    """The configured miint extension path. Only miint-marked tests may use it, so
    that the skip in pytest_runtest_setup covers every test that needs miint."""
    _require_marker(request, "miint")
    return os.environ["MIINT_EXTENSION"]


@functools.cache
def _reference(root):
    """One ParityReference per directory, so the manifest is read and each file
    hashed once per test run."""
    return ParityReference(root)


@pytest.fixture
def parity_file(request):
    """A function from a parity reference file's name to its path, verified against
    manifest.json (see tests/reference.py)."""
    _require_marker(request, "parity")
    return _reference(os.environ["MIINTAX_PARITY_DIR"]).path


@pytest.fixture
def parity_input(request):
    """A function from a manifest input's name (e.g. 'ltp_csv') to its path, verified
    against manifest.json (see tests/reference.py)."""
    _require_marker(request, "parity")
    return _reference(os.environ["MIINTAX_PARITY_DIR"]).input
