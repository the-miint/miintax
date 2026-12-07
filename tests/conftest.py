"""Fixtures for the test tiers.

unit    Every test not marked otherwise. Connections come from miintax.db.connect, so
        miint is loaded: the local build MIINT_EXTENSION names, or else miint
        installed from MIINT_REPOSITORY (by default miint's tagged release builds at
        ftp.microbio.me) into miintax's own extension directory. miint is required.
        Without it the run stops before any test, with the reason.
parity  Marked @pytest.mark.parity. Needs MIINTAX_PARITY_DIR: the pltax reference
        directory (miintax-parity/), whose files are checked against its
        manifest.json before use, and the input directories beside it, checked
        against their SHA256SUMS. Without it these tests are skipped, and the
        reason appears in pytest's summary.
"""

import functools
import http.server
import os
import threading

import pytest
from reference import ParityReference

from miintax.db import connect

_NO_PARITY_DIR = (
    "MIINTAX_PARITY_DIR is not set; point it at the pltax reference directory "
    "(miintax-parity/)"
)


# The extensions DuckDB installs itself the first time a query needs them: encodings
# for LTP's cp1252, httpfs for the release shortcuts.
_AUTOLOADED = ("encodings", "httpfs")


def require_miint():
    """Raise pytest.UsageError, with the reason, unless connect() loads miint. Then
    install the extensions DuckDB would otherwise install on first use: on an empty
    extension directory, the parallel workers would each install them at once, and
    all but one fail on the directory's lock."""
    try:
        con = connect()
    except Exception as error:
        message = f"miint is required, and failed to load:\n{error}"
        raise pytest.UsageError(message) from error
    with con:
        for extension in _AUTOLOADED:
            con.execute(f"INSTALL {extension}")


def pytest_sessionstart(session):
    """Stop the run before collection unless miint loads. A skip would let a run
    without miint pass. (pytest --help doesn't start a session, so it needs no
    miint.) With pytest-xdist this runs in the controller before any worker starts,
    so the workers find every extension installed."""
    require_miint()


def pytest_runtest_setup(item):
    """Skip the parity tests when MIINTAX_PARITY_DIR is unset. The marker is the one
    place a test's tier is declared."""
    if item.get_closest_marker("parity") and not os.environ.get("MIINTAX_PARITY_DIR"):
        pytest.skip(_NO_PARITY_DIR)


@pytest.fixture
def con():
    """An in-memory connection from miintax.db.connect, with miint loaded."""
    with connect() as connection:
        yield connection


class QuietHandler(http.server.SimpleHTTPRequestHandler):
    """Serves files from a directory, without logging each request, and keeps each
    request's method and path in its server's requests."""

    def send_head(self):
        self.server.requests.append((self.command, self.path))
        return super().send_head()

    def log_message(self, format, *args):
        pass


@pytest.fixture
def serve():
    """A function serving a directory over HTTP on the loopback interface and returning
    (its URL, the server); the server's requests lists each request it answered, as
    (method, path). miint downloads a GTDB release only over HTTP(S), and an input
    given as a URL is read over HTTP, so this stands in for a remote server. Every
    server is shut down after the test."""
    servers = []

    def start(directory):
        handler = functools.partial(QuietHandler, directory=str(directory))
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        server.requests = []
        threading.Thread(target=server.serve_forever, daemon=True).start()
        servers.append(server)
        return f"http://127.0.0.1:{server.server_port}", server

    yield start
    for server in servers:
        server.shutdown()
        server.server_close()


@functools.cache
def _reference(root):
    """One ParityReference per directory, so the manifest is read and each file
    hashed once per test run."""
    return ParityReference(root)


def _parity_reference(request):
    """The reference in MIINTAX_PARITY_DIR. Only parity-marked tests may use it, so
    that the skip in pytest_runtest_setup covers every test that needs it."""
    if request.node.get_closest_marker("parity") is None:
        pytest.fail("tests using this fixture must be marked @pytest.mark.parity")
    return _reference(os.environ["MIINTAX_PARITY_DIR"])


@pytest.fixture
def parity_file(request):
    """A function from a parity reference file's name to its path, verified against
    manifest.json (see tests/reference.py)."""
    return _parity_reference(request).path


@pytest.fixture
def parity_input(request):
    """A function from a manifest input's name (e.g. 'ltp_csv') to its path, verified
    against manifest.json (see tests/reference.py)."""
    return _parity_reference(request).input


@pytest.fixture
def parity_directory(request):
    """A function from a directory's path relative to the parity reference (e.g.
    '../gtdb-r232') to its path, once its files match its SHA256SUMS (see
    tests/reference.py)."""
    return _parity_reference(request).directory
