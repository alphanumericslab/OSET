"""The conftest hook that reports a missing optional tool as a skip must never turn a failed assertion into a skip.

The hook (python/tests/conftest.py) is run on a small scratch test suite in a subprocess, with a copy of the conftest and of
optional_deps.py, so the outcomes are those pytest itself reports.
"""

import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parents[1]

SCRATCH = '''
import sys
import pytest


def _raise_missing():
    raise ModuleNotFoundError("No module named 'oset_wavedet'; pip install ./third_party/wavedet/python",
                              name="oset_wavedet")


def test_mismatched_message_fails(monkeypatch):
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)   # as if the extra were not installed
    with pytest.raises(ModuleNotFoundError, match="a message that is not the one raised"):
        _raise_missing()


def test_assertion_after_import_error_fails(monkeypatch):
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)
    try:
        _raise_missing()
    except ModuleNotFoundError:
        assert False, "an assertion that fails while handling the import error"


def test_missing_tool(monkeypatch):
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)
    _raise_missing()
'''


def _outcomes(tmp_path):
    for f in ("conftest.py", "optional_deps.py"):
        shutil.copy(TESTS / f, tmp_path / f)
    (tmp_path / "test_scratch.py").write_text(SCRATCH)
    run = subprocess.run([sys.executable, "-m", "pytest", "-q", "-rA", "-p", "no:cacheprovider", "test_scratch.py"],
                         cwd=tmp_path, capture_output=True, text=True, check=False)
    out = {}
    for line in run.stdout.splitlines():
        for word in ("PASSED", "FAILED", "SKIPPED"):
            if line.startswith(word):
                name = next((n for n in ("test_mismatched_message_fails", "test_assertion_after_import_error_fails",
                                         "test_missing_tool") if n in line), None)
                if name is None and word == "SKIPPED":   # -rA prints skips as "SKIPPED [1] path:line: reason"
                    name = "test_missing_tool"
                out[name] = word
    return out, run


def test_failed_assertion_is_never_a_skip(tmp_path):
    out, run = _outcomes(tmp_path)
    assert out.get("test_mismatched_message_fails") == "FAILED", run.stdout
    assert out.get("test_assertion_after_import_error_fails") == "FAILED", run.stdout
    assert run.returncode != 0


def test_missing_tool_decided_before_the_test(tmp_path):
    # A real ModuleNotFoundError of the tool is a skip only if the tool is really not installed; the test's own
    # monkeypatching of sys.modules does not count.
    out, run = _outcomes(tmp_path)
    installed = importlib.util.find_spec("oset_wavedet") is not None
    assert out.get("test_missing_tool") == ("FAILED" if installed else "SKIPPED"), run.stdout
