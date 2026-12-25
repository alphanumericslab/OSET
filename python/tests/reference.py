"""Shared parity-case machinery (Python side). Mirrors tests/reference/+oset_ref."""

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
                              c.get("expect_error", False), c.get("random"), spec))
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


def _close(a, e, rtol, atol):
    """|a - e| <= rtol * max|e| + atol over finite values; NaN/Inf must match exactly."""
    if a.shape != e.shape:
        return False
    fin = np.isfinite(e)
    if not np.array_equal(np.isfinite(a), fin) or not np.array_equal(a[~fin], e[~fin],
                                                                       equal_nan=True):
        return False
    tol = rtol * (np.max(np.abs(e[fin])) if fin.any() else 0) + atol
    return bool(np.all(np.abs(a[fin] - e[fin]) <= tol))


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
    if a.shape != e.shape:
        return f"{o['name']}: shape {a.shape} vs MATLAB {e.shape}"
    kind, rtol, atol = o["compare"], o["rtol"], o["atol"]
    if kind == "exact":
        ok = np.array_equal(a, e, equal_nan=True)
    elif kind == "index":  # 0-based Python vs 1-based MATLAB indexes (NaN = missing)
        ok = np.array_equal(a + 1, e, equal_nan=True)
    elif kind == "close":
        ok = _close(a, e, rtol, atol)
    elif kind == "sign_rows":
        ok = all(_close(a[i], e[i], rtol, atol) or _close(-a[i], e[i], rtol, atol)
                 for i in range(e.shape[0]))
    elif kind == "sign_cols":
        ok = all(_close(a[:, i], e[:, i], rtol, atol) or _close(-a[:, i], e[:, i], rtol, atol)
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
    if a.shape != e.shape:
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
