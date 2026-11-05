"""Fixtures for the test tiers (DESIGN.md §5.1).

unit   Plain in-memory DuckDB. Needs nothing else, and is always run.
miint  Marked @pytest.mark.miint. Needs MIINT_EXTENSION: the path to a miint
       .duckdb_extension built for the installed duckdb. When it is unset these tests
       are skipped, and the reason appears in pytest's summary.
"""

import os

import pytest

_NO_MIINT = (
    "MIINT_EXTENSION is not set; point it at a miint .duckdb_extension built for the "
    "installed duckdb"
)


def pytest_runtest_setup(item):
    """Skip every miint-marked test when no extension is configured. The marker is
    the one place a test's tier is declared."""
    if item.get_closest_marker("miint") and not os.environ.get("MIINT_EXTENSION"):
        pytest.skip(_NO_MIINT)


@pytest.fixture
def miint_extension(request):
    """The configured miint extension path. Only miint-marked tests may use it, so
    that the skip in pytest_runtest_setup covers every test that needs miint."""
    if request.node.get_closest_marker("miint") is None:
        pytest.fail("tests using miint_extension must be marked @pytest.mark.miint")
    return os.environ["MIINT_EXTENSION"]
