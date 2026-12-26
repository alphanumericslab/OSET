"""Shared parity-case machinery (Python side). Mirrors tests/reference/+oset_ref.

What a comparison checks (compare, compare_outputs; the same rules in +oset_ref/compare.m and
matlab/tests/test_parity.m, where they apply to MATLAB against its own reference outputs):
- the number of outputs: the function must return at least as many values as the case lists (a case may list
  only the first outputs, as a MATLAB call with fewer output arguments does);
- the shape: a 1-D Python output matches a MATLAB row or column of the same length; an output with two or more
  dimensions must have MATLAB's shape (an (N, 1) array does not match a 1-by-N row), unless the output is
  marked "squeeze": true (singleton dimensions dropped on both sides; give the reason in the case's note);
- the values: "close" (|a - e| <= rtol * max|e| + atol; with "elementwise": true, rtol * |e| + atol per element,
  for outputs that span many decades), "exact", "index" (0-based Python, 1-based MATLAB), "sign_rows" /
  "sign_cols", "cell[:kind]" (same number of cells), struct "fields" (per-field kind, "*": the default; a key of
  the Python dict that the MATLAB struct does not have is a mismatch unless listed in "python_only");
- an expected error (expected_error): a ValueError or IndexError whose message matches the case's "error_match"
  (a regular expression, searched; required for every "expect_error" case).
"""

from __future__ import annotations

import importlib
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import scipy.io as sio

REF = Path(__file__).resolve().parents[2] / "tests" / "reference"


@dataclass
class Case:
    id: str
    func: str
    python: str
    name: str
    args: list
    outputs: list
    expect_error: bool = False
    random: int | None = None  # rng seed of a random case (MATLAB draws replayed)
    error_match: str | None = None  # regular expression that the message of an expected error must match
    spec: dict = field(default_factory=dict, repr=False)


def load_cases() -> list[Case]:
    cases = []
    for path in sorted((REF / "cases").glob("*.json")):
        spec = json.loads(path.read_text())
        fn = spec["function"]
        py = spec.get("python", f"oset.{spec['domain']}.{fn}")
        for c in spec["cases"]:
            outs = [{"compare": "close", "rtol": 1e-10, "atol": 0.0, **o} for o in c["outputs"]]
            cases.append(Case(f"{fn}/{c['name']}", fn, py, c["name"], c["args"], outs,
                              c.get("expect_error", False), c.get("random"), c.get("error_match"), spec))
    return cases


def resolve(dotted: str):
    module, _, attr = dotted.rpartition(".")
    return getattr(importlib.import_module(module), attr)


def _squeeze(v):
    v = np.asarray(v)
    return v.reshape(-1) if v.ndim == 2 and 1 in v.shape else v


def decode_arg(a):
    """Inverse of the JSON encoding documented in +oset_ref/decode_arg.m (0-based indexes)."""
    if isinstance(a, list):
        return np.asarray(a, dtype=float)
    if not isinstance(a, dict):
        return a
    if "value" in a:
        v = a["value"]
        v = np.asarray(v, dtype=float) if isinstance(v, list) else v
        return v - 1 if a.get("as_index") else v  # 1-based (fractional) sample indexes, kept float
    if "input" in a:
        v = sio.loadmat(REF / "inputs" / f"{a['input']}.mat")["data"]
        if v.dtype == object:  # MATLAB cell array -> list of float arrays (vectors squeezed)
            if v.ndim == 2 and min(v.shape) > 1:  # 2-D cell -> list of rows
                return [[_squeeze(np.asarray(e, dtype=float)) for e in row] for row in v]
            return [_squeeze(np.asarray(e, dtype=float)) for e in v.ravel()]
        if v.dtype.names:  # MATLAB struct -> dict of float vectors
            d = {k: np.asarray(v[k][0, 0], dtype=float).ravel() for k in v.dtype.names}
            return {k: x - 1 for k, x in d.items()} if a.get("as_index") else d
        v = v.astype(float)
        if "row" in a:
            v = v[a["row"] - 1, :]
        v = _squeeze(v) if v.ndim == 2 else v
        if "slice" in a:
            lo, hi = a["slice"]
            v = v[..., lo - 1:hi]
        if a.get("column"):
            v = v.ravel()
        if a.get("as_index"):
            v = v.astype(int) - 1
        return v
    if "range" in a:
        lo, hi = a["range"]
        return np.arange(lo - 1, hi)
    if "index" in a:
        return np.asarray(a["index"], dtype=int) - 1
    if "struct" in a:
        def conv(v):
            if isinstance(v, list) and v and all(isinstance(e, (int, float)) for e in v):
                return np.asarray(v, dtype=float)
            if isinstance(v, dict):
                return {k: conv(x) for k, x in v.items()}
            return v
        st = a["struct"]
        return [conv(d) for d in st] if isinstance(st, list) else conv(st)
    if "cell" in a:
        return list(a["cell"])
    if "special" in a:
        return float(a["special"])
    if "func" in a:
        return a["func"]
    if "path" in a:
        return str(REF / "inputs" / a["path"])
    raise ValueError(f"Unknown argument encoding: {a}")


def golden(case: Case) -> dict:
    return sio.loadmat(REF / "data" / case.func / f"{case.name}.mat")


def _close(a, e, rtol, atol, elementwise=False):
    """|a - e| <= rtol * max|e| + atol over finite values (elementwise: rtol * |e| + atol, element by element);
    NaN/Inf must match exactly."""
    if a.shape != e.shape:
        return False
    fin = np.isfinite(e)
    if not np.array_equal(np.isfinite(a), fin) or not np.array_equal(a[~fin], e[~fin],
                                                                       equal_nan=True):
        return False
    if elementwise:
        tol = rtol * np.abs(e[fin]) + atol
    else:
        tol = rtol * (np.max(np.abs(e[fin])) if fin.any() else 0) + atol
    return bool(np.all(np.abs(a[fin] - e[fin]) <= tol))


def expected_error(case: Case, func, args) -> str | None:
    """Run an "expect_error" case: None if `func(*args)` raises a ValueError or IndexError whose message matches
    the case's "error_match" (regular expression, searched), else a message (no error, another error, another
    message, or a case without "error_match": an error raised by a bug before the intended validation must not
    satisfy the case)."""
    import re

    if not case.error_match:
        return f"{case.id}: an expect_error case needs \"error_match\" (a regular expression for the message)"
    try:
        func(*args)
    except (ValueError, IndexError) as err:
        if re.search(case.error_match, str(err)):
            return None
        return f"{case.id}: the error message {str(err)!r} does not match {case.error_match!r}"
    except Exception as err:  # noqa: BLE001 - reported as the wrong kind of error
        return f"{case.id}: expected a ValueError or IndexError, got {type(err).__name__}: {err}"
    return f"{case.id}: expected an error"


def example_mismatch(name, actual, expected, rtol) -> str | None:
    """Compare a variable of a Python example with the value of its MATLAB twin (python/tests/test_examples.py):
    None if they agree, else a message. Complex values are compared as complex (a difference in the imaginary
    part or in the phase counts), the NaN pattern and the positions and signs of the infinities must be the
    same, and the finite values must agree within rtol * max|finite MATLAB values| (an infinity does not widen
    the tolerance)."""
    actual, expected = np.asarray(actual), np.asarray(expected)
    dt = complex if np.iscomplexobj(actual) or np.iscomplexobj(expected) else float
    try:
        a, e = np.squeeze(actual.astype(dt)), np.squeeze(expected.astype(dt))
    except (TypeError, ValueError):
        return f"{name}: not numeric ({actual.dtype} vs MATLAB {expected.dtype})"
    if a.shape != e.shape:
        return f"{name}: {a.shape} vs MATLAB {e.shape}"
    if not np.array_equal(np.isnan(a), np.isnan(e)):
        return f"{name}: NaN patterns differ"
    inf = np.isinf(e)
    if not np.array_equal(np.isinf(a), inf) or not np.array_equal(a[inf], e[inf]):
        return f"{name}: the infinities differ (position or sign)"
    fin = np.isfinite(e)
    if not fin.any():
        return None
    d, scale = np.max(np.abs(a[fin] - e[fin])), np.max(np.abs(e[fin]))
    if d <= rtol * scale:
        return None
    return f"{name}: max rel diff {d / scale if scale > 0 else np.inf:.2e} (tolerance {rtol:g})"


def as_outputs(res) -> tuple:
    """The values returned by a function as a tuple (a single value, a list included, is one output)."""
    return res if isinstance(res, tuple) else (res,)


def missing_outputs(case: Case, res: tuple) -> str | None:
    """A message if the function returned fewer values than the case lists, else None. More values than listed
    are accepted: a case may list only the first outputs, as a MATLAB call with fewer output arguments does."""
    if len(res) < len(case.outputs):
        return (f"{case.id}: Python returns {len(res)} output(s), the case lists {len(case.outputs)} "
                f"({', '.join(o['name'] for o in case.outputs)})")
    return None


def compare_outputs(case: Case, res, ref: dict) -> list[str]:
    """Compare what a Python function returned (`res`) with the MATLAB reference outputs `ref` (golden(case)) of
    a case: the list of mismatches, empty when every listed output that is not "skip" matches. Returning fewer
    values than the case lists is a mismatch (no output is left uncompared)."""
    res = as_outputs(res)
    short = missing_outputs(case, res)
    if short:
        return [short]
    return [msg for o, r in zip(case.outputs, res)
            if o["compare"] != "skip" and (msg := compare(r, ref[f"out_{o['name']}"], o))]


def _matlab_shape(shape):
    """A shape as MATLAB reports it: at least two dimensions, no trailing singleton dimension beyond the second."""
    shape = tuple(shape)
    while len(shape) > 2 and shape[-1] == 1:
        shape = shape[:-1]
    return shape


def _shape_mismatch(actual, expected, o) -> bool:
    """True if an output with two or more dimensions does not have MATLAB's shape (orientation and singleton
    dimensions included). A 0-D or 1-D Python output has no orientation: it is compared after squeezing, like
    an output marked "squeeze": true."""
    if o.get("squeeze") or actual.ndim < 2 or expected.ndim < 2:
        return False
    return _matlab_shape(actual.shape) != _matlab_shape(expected.shape)


def compare(actual, expected, o) -> str | None:
    """Return None if the output matches its golden value, else a message."""
    if o["compare"] == "skip":
        return None
    if o["compare"].startswith("cell"):  # MATLAB cell array (object array) vs list; "cell:index"
        cells = expected.ravel()
        elem = o["compare"].partition(":")[2] or "close"
        if len(actual) != len(cells):
            return f"{o['name']}: {len(actual)} cells vs MATLAB {len(cells)}"
        for k, (a_k, e_k) in enumerate(zip(actual, cells)):
            msg = compare(a_k, e_k, {**o, "name": f"{o['name']}[{k}]", "compare": elem})
            if msg:
                return msg
        return None
    if isinstance(actual, list) and getattr(expected, "dtype", None) is not None \
            and expected.dtype.names:  # MATLAB struct array vs list of dicts
        cells = expected.ravel()
        if len(actual) != len(cells):
            return f"{o['name']}: {len(actual)} structs vs MATLAB {len(cells)}"
        for k, (a_k, e_k) in enumerate(zip(actual, cells)):
            msg = compare(a_k, e_k.reshape(1, 1), {**o, "name": f"{o['name']}({k + 1})"})
            if msg:
                return msg
        return None
    if isinstance(actual, dict):  # MATLAB struct (numpy structured array) vs dict
        kinds = o.get("fields", {})  # per-field comparison ("*": default), else "close"
        if expected.dtype.names is None:
            return f"{o['name']}: a dict vs a MATLAB value that is not a struct"
        extra = sorted(set(actual) - set(expected.dtype.names) - set(o.get("python_only", [])))
        if extra:  # a key that MATLAB does not return (list it in "python_only" if it is meant)
            return f"{o['name']}: keys {extra} are not fields of the MATLAB struct"
        missing = sorted(set(expected.dtype.names) - set(actual))
        if missing:
            return f"{o['name']}: fields {missing} of the MATLAB struct are missing"
        for k in expected.dtype.names:
            kind = kinds.get(k, kinds.get("*", "close"))
            msg = compare(actual[k], expected[k][0, 0], {**o, "name": f"{o['name']}.{k}",
                                                        "compare": kind})
            if msg:
                return msg
        return None
    if isinstance(actual, str):  # MATLAB char array
        e = np.asarray(expected)
        e = "".join(e.ravel().tolist()) if e.dtype.kind == "U" else str(e)
        return None if actual == e else f"{o['name']}: {actual!r} vs MATLAB {e!r}"
    if actual is None or (isinstance(actual, list) and not actual):
        actual = np.zeros((0,))
    actual, expected = np.asarray(actual), np.asarray(expected)
    dt = complex if np.iscomplexobj(actual) or np.iscomplexobj(expected) else float
    a = np.squeeze(actual.astype(dt))
    e = np.squeeze(expected.astype(dt))
    if a.size == 0 and e.size == 0:
        return None
    if a.shape != e.shape or _shape_mismatch(actual, expected, o):
        return f"{o['name']}: shape {actual.shape} vs MATLAB {expected.shape}"
    kind, rtol, atol, elem = o["compare"], o["rtol"], o["atol"], bool(o.get("elementwise"))
    if kind == "exact":
        ok = np.array_equal(a, e, equal_nan=True)
    elif kind == "index":  # 0-based Python vs 1-based MATLAB indexes (NaN = missing)
        ok = np.array_equal(a + 1, e, equal_nan=True)
    elif kind == "close":
        ok = _close(a, e, rtol, atol, elem)
    elif kind == "sign_rows":
        ok = all(_close(a[i], e[i], rtol, atol, elem) or _close(-a[i], e[i], rtol, atol, elem)
                 for i in range(e.shape[0]))
    elif kind == "sign_cols":
        ok = all(_close(a[:, i], e[:, i], rtol, atol, elem) or _close(-a[:, i], e[:, i], rtol, atol, elem)
                 for i in range(e.shape[1]))
    else:
        raise ValueError(f"Unknown comparison {kind}")
    if ok:
        return None
    with np.errstate(invalid="ignore"):
        d = np.abs(a - e) if kind != "index" else np.abs(a + 1 - e)
    fin = np.isfinite(d)
    return (f"{o['name']} ({kind}): max abs diff {np.max(d[fin]) if fin.any() else np.nan:.3g}, "
            f"max|MATLAB| {np.nanmax(np.abs(e)):.3g}")


def max_rel_error(actual, expected, o) -> float | None:
    """Largest |Python - MATLAB| / max|MATLAB| over an output (0.0: bit-identical; inf: shape,
    NaN-pattern or text mismatch; None: not compared). Mirrors compare()."""
    if o["compare"] == "skip":
        return None
    if o["compare"].startswith("cell"):
        cells = expected.ravel()
        if len(actual) != len(cells):
            return np.inf
        elem = o["compare"].partition(":")[2] or "close"
        errs = [max_rel_error(a_k, e_k, {**o, "compare": elem}) for a_k, e_k in zip(actual, cells)]
        return max([e for e in errs if e is not None], default=0.0)
    if isinstance(actual, list) and getattr(expected, "dtype", None) is not None \
            and expected.dtype.names:
        cells = expected.ravel()
        if len(actual) != len(cells):
            return np.inf
        errs = [max_rel_error(a_k, e_k.reshape(1, 1), o) for a_k, e_k in zip(actual, cells)]
        return max([e for e in errs if e is not None], default=0.0)
    if isinstance(actual, dict):
        kinds = o.get("fields", {})
        if expected.dtype.names is None or set(expected.dtype.names) - set(actual) or \
                set(actual) - set(expected.dtype.names) - set(o.get("python_only", [])):
            return np.inf
        errs = [max_rel_error(actual[k], expected[k][0, 0],
                              {**o, "compare": kinds.get(k, kinds.get("*", "close"))})
                for k in expected.dtype.names]
        return max([e for e in errs if e is not None], default=0.0)
    if isinstance(actual, str):
        e = np.asarray(expected)
        e = "".join(e.ravel().tolist()) if e.dtype.kind == "U" else str(e)
        return 0.0 if actual == e else np.inf
    if actual is None or (isinstance(actual, list) and not actual):
        actual = np.zeros((0,))
    actual, expected = np.asarray(actual), np.asarray(expected)
    dt = complex if np.iscomplexobj(actual) or np.iscomplexobj(expected) else float
    a, e = np.squeeze(actual.astype(dt)), np.squeeze(expected.astype(dt))
    if a.size == 0 and e.size == 0:
        return 0.0
    if a.shape != e.shape or _shape_mismatch(actual, expected, o):
        return np.inf
    if o["compare"] == "index":
        a = a + 1

    def rel(x, y):
        fin = np.isfinite(y)
        if not np.array_equal(np.isfinite(x), fin) or not np.array_equal(x[~fin], y[~fin], equal_nan=True):
            return np.inf
        if not fin.any():
            return 0.0
        scale = np.max(np.abs(y[fin]))
        d = np.max(np.abs(x[fin] - y[fin]))
        return 0.0 if d == 0 else (d / scale if scale > 0 else np.inf)

    if o["compare"] == "sign_rows":
        return max(min(rel(a[i], e[i]), rel(-a[i], e[i])) for i in range(e.shape[0]))
    if o["compare"] == "sign_cols":
        return max(min(rel(a[:, i], e[:, i]), rel(-a[:, i], e[:, i])) for i in range(e.shape[1]))
    return rel(a, e)
