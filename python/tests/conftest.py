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
# fusion runs wavedet, the ecg-diagnosis contract). With the packages installed nothing is skipped. The rule is
# optional_deps.missing_tool: only the import error itself (or an ImportError raised from it) is a missing tool;
# any other error raised while it was handled is a failure (v5.1.0).
from optional_deps import TOOL_FOLDERS, missing_tool


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    rep = outcome.get_result()
    if call.excinfo is None or rep.outcome != "failed":
        return
    name = missing_tool(call.excinfo.value)
    if name is not None:
        rep.outcome = "skipped"
        rep.longrepr = (str(item.path), item.location[1] or 0,
                        f"Skipped: needs {name}, an optional package of OSET (pip install ./third_party/{TOOL_FOLDERS[name]}/python)")
