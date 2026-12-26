"""Skips for the tests that need an optional dependency of OSET (pyproject.toml extras).

WFDB-x (extra ``wfdb-x``: pip install wfdb-x) reads WFDB records. Without it the WFDB readers raise an
ImportError with the install command (oset._optional.require_wfdbx), so the examples and notebooks that read
WFDB records are skipped instead of failing; the rest of the suite runs as usual.

The third-party tools kept in third_party/ with their own terms are extras too (wavedet: the wavedet port,
package oset_wavedet; bdf: the BDF reader, package oset_eeg_read_bdf). A test that fails because one of them is
not installed is reported as skipped by the hook of conftest.py (missing_tool: only the import error itself, never
another error raised while it was handled); a notebook cell that fails for that reason calls skip_if_missing_tool.
"""

import re

import pytest

# code that reads WFDB records: WFDB-x itself, or the OSET functions that read only WFDB records with it
# (load_and_preprocess_ecg and extract_ecg_features also read OSET MAT-file records without WFDB-x, and the examples
# and notebooks that use them read the sample record ecg_0006.mat, so they are not listed)
WFDB_USERS = re.compile(r"\b(wfdbx|read_samp|wfdb_desc)\b")


def skip_without_optional(source):
    """Skip the calling test if `source` (the code of an example or a notebook) reads WFDB records and WFDB-x is
    not installed."""
    if WFDB_USERS.search(source):
        pytest.importorskip("wfdbx", reason='reads WFDB records: needs WFDB-x (pip install wfdb-x)')

# the optional third-party packages: import name -> extra
OPTIONAL_TOOLS = {"oset_wavedet": "wavedet", "oset_eeg_read_bdf": "bdf"}
# their folders (installed with pip install ./third_party/<folder>/python, from the repository root)
TOOL_FOLDERS = {"oset_wavedet": "wavedet", "oset_eeg_read_bdf": "eeg-read-bdf"}


def _installed(name):
    import importlib.util

    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


# Availability is decided once, when this module is first imported (by conftest.py, when the test session starts),
# before any test can monkeypatch sys.modules (a test that sets sys.modules["oset_wavedet"] = None to simulate the
# missing extra must not make the hook believe it).
INSTALLED_TOOLS = {name: _installed(name) for name in OPTIONAL_TOOLS}


def missing_tool(exc):
    """The optional third-party package whose absence raised `exc`, or None.

    Only an import error is a missing tool: `exc` is the tool's ModuleNotFoundError itself, or an ImportError that
    OSET raised *from* it (explicit chaining, `raise ... from err`, as oset._optional and the 12-lead fusion do),
    and the package is really not installed. Anything else is a failure, whatever it chains: a failed assertion
    (including pytest.raises(match=...) that did not match, whose context is the expected ImportError), another
    pytest outcome, and any other exception raised while the import error was being handled (a TypeError or
    KeyError in the code that runs only without the tool is a bug of that code; `__context__`, the implicit
    "during handling" chain, is never followed)."""
    if isinstance(exc, (AssertionError, pytest.fail.Exception, pytest.skip.Exception, pytest.xfail.Exception)):
        return None
    seen = set()
    while isinstance(exc, ImportError) and id(exc) not in seen:
        seen.add(id(exc))
        name = getattr(exc, "name", None)
        if isinstance(exc, ModuleNotFoundError) and name in OPTIONAL_TOOLS:
            return None if INSTALLED_TOOLS[name] else name
        exc = exc.__cause__
    return None


def skip_if_missing_tool(err):
    """Skip the calling test if `err` (e.g. a notebook's CellExecutionError) is the ModuleNotFoundError of an
    optional third-party package that is not installed."""
    import importlib.util

    text = f"{getattr(err, 'ename', '')} {getattr(err, 'evalue', '')} {err}"
    if "ModuleNotFoundError" not in text:
        return
    for name, extra in OPTIONAL_TOOLS.items():
        if (f"oset[{extra}]" in text or name in text or name.replace("_", "-") in text) and \
                importlib.util.find_spec(name) is None:
            pytest.skip(f"needs {name}, an optional package of OSET (pip install ./third_party/{TOOL_FOLDERS[name]}/python)")
