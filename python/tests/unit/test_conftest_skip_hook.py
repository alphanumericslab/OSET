"""The conftest hook that reports a missing optional tool as a skip must never turn a failed assertion into a skip.

The hook (python/tests/conftest.py) is run on a small scratch test suite in a subprocess, with a copy of the conftest and of
optional_deps.py, so the outcomes are those pytest itself reports.
"""

import importlib.util
import re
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


def test_bug_while_handling_missing_tool():
    try:
        _raise_missing()
    except ModuleNotFoundError:
        raise TypeError("a bug in the code that runs only without the tool")


def test_wrong_exception_type_expected():
    with pytest.raises(ValueError):   # an input validation should have raised first
        _raise_missing()


def test_import_error_raised_from_missing_tool():
    try:
        _raise_missing()
    except ModuleNotFoundError as err:   # explicit chaining, as oset._optional and the 12-lead fusion do
        raise ImportError("the feature needs oset_wavedet") from err
'''

NAMES = ("test_mismatched_message_fails", "test_assertion_after_import_error_fails", "test_missing_tool",
         "test_bug_while_handling_missing_tool", "test_wrong_exception_type_expected",
         "test_import_error_raised_from_missing_tool")


def _outcomes(tmp_path):
    for f in ("conftest.py", "optional_deps.py"):
        shutil.copy(TESTS / f, tmp_path / f)
    (tmp_path / "test_scratch.py").write_text(SCRATCH)
    run = subprocess.run([sys.executable, "-m", "pytest", "-v", "-p", "no:cacheprovider", "test_scratch.py"],
                         cwd=tmp_path, capture_output=True, text=True, check=False)
    out = {}
    for line in run.stdout.splitlines():   # -v prints "test_scratch.py::<name> PASSED|FAILED|SKIPPED ..."
        m = re.match(r"test_scratch\.py::(\w+) (PASSED|FAILED|SKIPPED)", line)
        if m:
            out[m.group(1)] = m.group(2)
    assert set(out) == set(NAMES), run.stdout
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


def test_error_while_handling_a_missing_tool_is_never_a_skip(tmp_path):
    # v5.1.0 (audit 14-01): only the import error itself (or an ImportError raised *from* it) is a missing tool; a
    # TypeError raised while it is handled is a failure in any environment.
    out, run = _outcomes(tmp_path)
    assert out.get("test_bug_while_handling_missing_tool") == "FAILED", run.stdout
    installed = importlib.util.find_spec("oset_wavedet") is not None
    # pytest.raises(ValueError) around a call that stops at the missing tool: what reaches the hook is the tool's
    # own ModuleNotFoundError, exactly as in any test that needs the tool, so it is a skip without the tool (the
    # test cannot tell anything there) and it is run, and fails, with the tool installed.
    assert out.get("test_wrong_exception_type_expected") == ("FAILED" if installed else "SKIPPED"), run.stdout
    assert out.get("test_import_error_raised_from_missing_tool") == ("FAILED" if installed else "SKIPPED"), run.stdout
