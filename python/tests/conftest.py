import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import pytest

matplotlib.use("Agg")  # functions that plot run headless in the tests
sys.path.insert(0, str(Path(__file__).parent))


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


# The third-party tools kept in third_party/ with their own terms are optional extras of OSET (pyproject.toml):
# the wavedet port (oset_wavedet, extra "wavedet") and the BDF reader (oset_eeg_read_bdf, extra "bdf"). Without
# them, their OSET entry points raise a ModuleNotFoundError naming the package (oset._optional). A test that fails
# with that error while the package is really not installed is reported as skipped, not failed: this covers the
# tests that reach the tools indirectly (the parity cases, the 12-lead delineation and features, whose default
# fusion runs wavedet, the ecg-diagnosis contract). With the packages installed nothing is skipped.
from optional_deps import OPTIONAL_TOOLS, TOOL_FOLDERS


def _installed(name):
    import importlib.util

    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


# Availability is decided once, when the test session starts, before any test can monkeypatch sys.modules (a test
# that sets sys.modules["oset_wavedet"] = None to simulate the missing extra must not make the hook believe it).
INSTALLED_TOOLS = {name: _installed(name) for name in OPTIONAL_TOOLS}


def _missing_tool(exc):
    """The optional third-party package whose absence raised `exc` (or one of its causes), or None.

    A failed assertion (including pytest.raises(match=...) that did not match, whose context is the expected
    ImportError) or another pytest outcome is never a missing tool: the test failed, whatever it chains."""
    if isinstance(exc, (AssertionError, pytest.fail.Exception, pytest.skip.Exception, pytest.xfail.Exception)):
        return None
    seen = set()
    while exc is not None and id(exc) not in seen:
        seen.add(id(exc))
        name = getattr(exc, "name", None)
        if isinstance(exc, ModuleNotFoundError) and name in OPTIONAL_TOOLS:
            return None if INSTALLED_TOOLS[name] else name
        exc = exc.__cause__ or exc.__context__
    return None


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    rep = outcome.get_result()
    if call.excinfo is None or rep.outcome != "failed":
        return
    name = _missing_tool(call.excinfo.value)
    if name is not None:
        rep.outcome = "skipped"
        rep.longrepr = (str(item.path), item.location[1] or 0,
                        f"Skipped: needs {name}, an optional package of OSET (pip install ./third_party/{TOOL_FOLDERS[name]}/python)")
