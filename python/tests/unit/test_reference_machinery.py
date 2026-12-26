"""The parity and example comparators can fail (v5.1.0, audit 14-03, 14-09, 14-10, 14-11, 14-12, X-11).

Each test feeds a comparator of python/tests/reference.py (used by test_parity.py, test_examples.py and the
match-level measurement) a broken input and expects a mismatch; the last tests check the rules of the case files
that keep an output from being silently left out.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

TESTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TESTS))
import reference
from reference import Case, compare, compare_outputs, example_mismatch, expected_error

ROOT = TESTS.parents[1]
CLOSE = {"name": "y", "compare": "close", "rtol": 1e-10, "atol": 0.0}


def _case(outputs, **kw):
    outs = [{"compare": "close", "rtol": 1e-10, "atol": 0.0, "name": n} for n in outputs]
    return Case("f/c", "f", "oset.generic.f", "c", [], outs, **kw)


# ------------------------------------------------------------------ number of outputs (14-03)
def test_missing_output_is_a_mismatch():
    case = _case(["a", "b"])
    ref = {"out_a": np.array([[1.0, 2.0]]), "out_b": np.array([[3.0]])}
    assert compare_outputs(case, (np.array([1.0, 2.0]), 3.0), ref) == []
    short = compare_outputs(case, np.array([1.0, 2.0]), ref)          # one value returned, two listed
    assert len(short) == 1 and "returns 1 output" in short[0] and "lists 2" in short[0]
    empty = compare_outputs(case, (), ref)                             # a stub returning nothing
    assert len(empty) == 1 and "returns 0 output" in empty[0]
    assert compare_outputs(_case(["a"]), (), {"out_a": np.array([[1.0]])})   # one numeric output required


def test_a_list_is_one_output_and_extra_outputs_are_allowed():
    ref = {"out_a": np.array([[1.0, 2.0]])}
    assert compare_outputs(_case(["a"]), [1.0, 2.0], ref) == []      # a list is a single output, not two
    # more values than listed: the case lists the first outputs only, as a MATLAB call with one output argument
    assert compare_outputs(_case(["a"]), (np.array([1.0, 2.0]), "extra", 5), ref) == []
    wrong = compare_outputs(_case(["a"]), (np.array([1.0, 2.5]), "extra"), ref)
    assert len(wrong) == 1 and wrong[0].startswith("a ")


# ------------------------------------------------------------------ shapes, fields, tolerance (14-09)
def test_orientation_and_singleton_dimensions_are_compared():
    row = np.arange(5.0).reshape(1, 5)
    assert compare(np.arange(5.0), row, CLOSE) is None                 # 1-D: no orientation
    assert compare(np.arange(5.0), row.T, CLOSE) is None
    assert compare(row.copy(), row, CLOSE) is None
    assert "shape" in compare(np.arange(5.0).reshape(5, 1), row, CLOSE)      # a column is not a row
    assert "shape" in compare(np.arange(5.0).reshape(1, 1, 5), row, CLOSE)   # nor a 1 x 1 x 5 array
    assert compare(np.arange(5.0).reshape(1, 5, 1), row, CLOSE) is None      # MATLAB drops trailing singletons
    assert compare(np.arange(5.0).reshape(5, 1), row, {**CLOSE, "squeeze": True}) is None   # declared in the case
    assert "shape" in compare(np.zeros((2, 3)), np.zeros((3, 2)), CLOSE)


def _struct(**fields):
    s = np.zeros((1, 1), dtype=[(k, "O") for k in fields])
    for k, v in fields.items():
        s[k][0, 0] = np.atleast_2d(np.asarray(v, dtype=float))
    return s


def test_extra_and_missing_struct_fields_are_mismatches():
    expected = _struct(a=[1.0, 2.0])
    assert compare({"a": np.array([1.0, 2.0])}, expected, CLOSE) is None
    extra = compare({"a": np.array([1.0, 2.0]), "b": 3.0}, expected, CLOSE)
    assert extra is not None and "b" in extra
    assert compare({"a": np.array([1.0, 2.0]), "b": 3.0}, expected, {**CLOSE, "python_only": ["b"]}) is None
    missing = compare({}, expected, CLOSE)
    assert missing is not None and "missing" in missing
    assert reference.max_rel_error({"a": np.array([1.0, 2.0]), "b": 3.0}, expected, CLOSE) == np.inf


def test_cells_must_have_the_same_number_of_elements():
    cells = np.empty((1, 2), dtype=object)
    cells[0, 0], cells[0, 1] = np.array([[1.0]]), np.array([[2.0]])
    o = {**CLOSE, "compare": "cell"}
    assert compare([1.0, 2.0], cells, o) is None
    assert "cells" in compare([1.0, 2.0, 3.0], cells, o)
    assert "cells" in compare([1.0], cells, o)
    assert compare([1.0, 2.0 + 1e-13], cells, o) is None
    assert compare([1.0, 2.0 + 1e-13], cells, {**CLOSE, "compare": "cell:exact"}) is not None


def test_elementwise_tolerance_checks_the_small_entries():
    a, e = np.array([1e6, 0.0]), np.array([[1e6, 1e-3]])
    loose = {**CLOSE, "rtol": 1e-8}
    assert compare(a, e, loose) is None            # tolerance relative to the largest entry: 1e-2
    assert compare(a, e, {**loose, "elementwise": True}) is not None
    assert compare(np.array([1e6, 1e-3 * (1 + 1e-9)]), e, {**loose, "elementwise": True}) is None


# ------------------------------------------------------------------ expected errors (14-11)
def test_expected_error_checks_the_message():
    def bad_index(x):
        return [1, 2][x]            # an IndexError raised by a bug, before any validation

    def validates(x):
        raise ValueError("fc must be in the open interval (0, 0.5).")

    case = _case(["y"], expect_error=True, error_match="fc must be in the open interval")
    assert expected_error(case, validates, [1]) is None
    assert "does not match" in expected_error(case, bad_index, [5])
    assert "expected an error" in expected_error(case, lambda x: x, [1])
    assert "TypeError" in expected_error(case, lambda x: x + "a", [1])
    no_match = _case(["y"], expect_error=True)
    assert "error_match" in expected_error(no_match, validates, [1])


# ------------------------------------------------------------------ paired examples (X-11)
def test_example_comparison_sees_complex_and_infinite_mismatches():
    z = np.array([1 + 1j, 2 - 1j])
    assert example_mismatch("z", z, z.reshape(1, 2), 1e-12) is None
    assert example_mismatch("z", z.conj(), z, 1e-12) is not None             # same real part, other phase
    assert example_mismatch("z", np.abs(z) * np.exp(1j * 0.3), np.abs(z), 1e-6) is not None   # phase only
    e = np.array([1.0, np.inf, 3.0])
    assert example_mismatch("x", np.array([1.0, np.inf, 3.0]), e, 1e-12) is None
    assert "infinities" in example_mismatch("x", np.array([1.0, -np.inf, 3.0]), e, 1e-12)     # wrong sign
    assert example_mismatch("x", np.array([1.0, np.inf, 3.5]), e, 1e-6) is not None   # wrong value beside an Inf
    assert "infinities" in example_mismatch("x", np.array([1.0, 2.0, 3.0]), e, 1e-6)
    assert "NaN" in example_mismatch("x", np.array([1.0, np.nan]), np.array([1.0, 2.0]), 1e-6)
    assert example_mismatch("x", np.zeros(3), np.zeros((3, 2)), 1e-6) is not None
    assert example_mismatch("x", np.array([1.0, 2.0 + 1e-9]), np.array([1.0, 2.0]), 1e-6) is None


def test_unlisted_paired_example_is_reported(tmp_path):
    sys.path.insert(0, str(TESTS))
    import test_examples
    for lang, ext in (("python", "py"), ("matlab", "m")):
        d = tmp_path / lang / "examples" / "generic"
        d.mkdir(parents=True)
        for name in ("example_listed", "example_reasoned", "example_forgotten", "example_no_reason"):
            (d / f"{name}.{ext}").write_text("x = 1\n")
    (tmp_path / "python" / "examples" / "generic" / "example_python_only.py").write_text("x = 1\n")
    ref = tmp_path / "tests" / "reference" / "examples"
    ref.mkdir(parents=True)
    (ref / "generic__example_listed.mat").write_bytes(b"")
    spec = [{"example": "generic/example_listed", "vars": {"x": "x"}, "rtol": 1e-12},
            {"example": "generic/example_reasoned", "vars": {}, "reason": "plots only"},
            {"example": "generic/example_no_reason", "vars": {}},
            {"example": "generic/example_no_reference", "vars": {"x": "x"}, "rtol": 1e-12}]
    problems = test_examples.unlisted_examples(tmp_path, spec)
    assert len(problems) == 3
    assert any("example_forgotten" in p and "does not list" in p for p in problems)
    assert any("example_no_reason" in p and "reason" in p for p in problems)
    assert any("example_no_reference" in p and "no MATLAB reference" in p for p in problems)
    assert test_examples.unlisted_examples(tmp_path, spec[:2] + [
        {"example": "generic/example_forgotten", "vars": {}, "reason": "r"},
        {"example": "generic/example_no_reason", "vars": {}, "reason": "r"}]) == []


# ------------------------------------------------------------------ rules of the case files (14-10, 14-11)
def _matlab_outputs(function):
    """The output names of a shipped MATLAB function (its declaration), without varargout."""
    import re
    hits = list((ROOT / "matlab" / "tools").rglob(f"{function}.m"))
    if not hits:
        return None
    m = re.search(r"^\s*function\s+(?:\[([^\]]*)\]|(\w+))\s*=", hits[0].read_text(errors="replace"), re.MULTILINE)
    if not m:
        return []
    return [x for x in re.split(r"[,\s]+", (m.group(1) or m.group(2)).strip()) if x and x != "varargout"]


def case_file_problems(spec):
    """What a parity case file leaves unchecked without saying why: an expect_error case without "error_match";
    an output that is "skip" in every case without a "reason" on one of them; outputs of the MATLAB function that
    no case lists, unless the file gives the reason ("unlisted_outputs": {"<name>": "<reason>"})."""
    fn, out = spec["function"], []
    cases = [c for c in spec["cases"] if not c.get("expect_error")]
    for c in spec["cases"]:
        if c.get("expect_error") and not str(c.get("error_match", "")).strip():
            out.append(f"{fn}/{c['name']}: expect_error without \"error_match\"")
    kinds, reasons = {}, {}
    for c in cases:
        for o in c["outputs"]:
            kinds.setdefault(o["name"], []).append(o.get("compare", "close"))
            if str(o.get("reason", "")).strip():
                reasons[o["name"]] = o["reason"]
    for name, ks in kinds.items():
        if all(k == "skip" for k in ks) and name not in reasons:
            out.append(f"{fn}: output {name} is skipped in every case, without a \"reason\"")
    declared = _matlab_outputs(spec.get("matlab", fn))
    if cases and declared:
        listed = max(len(c["outputs"]) for c in cases)
        for name in declared[listed:]:
            if not str(spec.get("unlisted_outputs", {}).get(name, "")).strip():
                out.append(f"{fn}: output {name} is listed by no case (add it to a case, or the reason to "
                           "\"unlisted_outputs\")")
    return out


def test_case_file_rules_can_fail():
    spec = {"function": "notch_filter_kalman", "domain": "generic", "cases": [
        {"name": "a", "args": [], "outputs": [{"name": "y1"}, {"name": "y2", "compare": "skip"}]},
        {"name": "b", "args": [], "outputs": [{"name": "y1"}, {"name": "y2", "compare": "skip"}]},
        {"name": "e", "args": [], "outputs": [{"name": "y1"}], "expect_error": True}]}
    problems = case_file_problems(spec)
    assert any("y2 is skipped in every case" in p for p in problems)
    assert any("expect_error without" in p for p in problems)
    assert any("output Pbar is listed by no case" in p for p in problems)    # the MATLAB function returns six
    spec["cases"][0]["outputs"][1]["reason"] = "why"
    spec["cases"][2]["error_match"] = "message"
    spec["unlisted_outputs"] = {n: "why" for n in ("Pbar", "Phat", "PSmoothed", "Kgain")}
    assert case_file_problems(spec) == []


def test_no_case_file_leaves_an_output_unchecked_without_a_reason():
    problems = []
    for path in sorted((ROOT / "tests" / "reference" / "cases").glob("*.json")):
        problems += case_file_problems(json.loads(path.read_text()))
    assert not problems, "\n".join(problems)


def test_parity_test_fails_on_a_dropped_output(monkeypatch):
    """test_parity itself (not only the comparator): a function that returns one value for a case of two."""
    import test_parity
    case = next(c for c in test_parity.CASES
                if not c.expect_error and c.random is None
                and sum(o["compare"] != "skip" for o in c.outputs) >= 2)
    real = reference.resolve(case.python)
    monkeypatch.setattr(test_parity, "resolve", lambda dotted: (lambda *a: real(*a)[0]))
    with pytest.raises(AssertionError, match="Python returns 1 output"):
        test_parity.test_parity.__wrapped__(case) if hasattr(test_parity.test_parity, "__wrapped__") \
            else test_parity.test_parity(case)
