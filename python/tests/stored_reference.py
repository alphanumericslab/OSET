"""Stored reference cases of the functions from the ecg-diagnosis project (Python side): the call and its output.

The Python reference outputs of these functions are computed once (tests/reference/make_python_reference.py) and
committed in tests/reference/python_data/<function>/<case>.mat, together with the call that produced them, so that
another implementation (the MATLAB ports) can repeat the call from the file alone and compare its output.

File format (MATLAB v5 MAT-file, readable by MATLAB and scipy.io):
    tree      char: JSON skeleton of the output; every numeric leaf is {"$": k}, the value is variable v<k>
    args      char (optional): JSON skeleton of the positional arguments of the call, a {"$list": [...]}
    kwargs    char (optional): JSON skeleton of the keyword arguments of the call, a {"$dict": [[name, value], ...]}
    v<k>      the k-th numeric leaf (double, int64 or uint8 for logical), stored as a matrix; the leaves of tree, args
              and kwargs are numbered in one sequence (tree first)
    shape<k>  its shape (empty for a scalar)
    kind<k>   char: "float", "int" or "bool" (the Python type of the leaf)
JSON skeleton: a dict is {"$dict": [[key, value], ...]} (keys are strings or numbers), a list or tuple is
{"$list": [...]}, None is null, strings and booleans are themselves; a numeric leaf is {"$": k, "scalar": b} (b true
for a Python or NumPy scalar, false for an array). NaN is a float leaf like any other number.
Record reference (args and kwargs only): an input that is an unmodified slice of a sample record of
datasets/sample-data is not stored; its node is
    {"record": <name>, "field": <field>, "slice": [entry, ...], "kind": "float"}
meaning RECORDS[<name>] (a file of datasets/sample-data), variable <field>, converted to double, one slice entry per
dimension of the variable: [start, stop] keeps the indexes start:stop (0-based, stop excluded; in MATLAB
start+1:stop), a single integer i keeps index i and drops the dimension (a row of the record is [i, [start, stop]];
in MATLAB row i+1).
The files without args and kwargs (written before the calls were stored) are read as before; `load` returns the
output only, `load_call` the call ((args, kwargs), or None when the file holds no call).

Indexes: inputs and outputs are as in Python, sample indexes 0-based. Which arguments and output entries are sample
indexes is listed per function in the INDEX_ARGS and INDEX_OUTPUTS of the cases module (ecg_reference_cases for
python_data, ecg_measure_reference_cases for python_data_measure), exported to index_map.json in the data folder.
`index_nodes(obj, path)` reads the nodes at a location of the index-map grammar; `check_index_args` and
`check_index_outputs` are the checks of a cases module's tables, shared by the tests.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import functools
import json
from pathlib import Path

import numpy as np
import scipy.io as sio

REF_DATA = Path(__file__).resolve().parents[2] / "tests" / "reference" / "python_data"
SAMPLES = Path(__file__).resolve().parents[2] / "datasets" / "sample-data"
# record name -> (file of datasets/sample-data, variable): the records an input may refer to
RECORDS = {"ecg_0006": ("ecg_0006.mat", "data")}


@functools.cache
def record_field(name: str, field: str) -> np.ndarray:
    """Variable `field` of sample record `name`, as double (read only)."""
    a = np.asarray(sio.loadmat(SAMPLES / RECORDS[name][0])[field], dtype=float)
    a.setflags(write=False)
    return a


def find_record_slice(a):
    """The record-reference node of `a` if it is an unmodified slice of a record: a 2-D block (contiguous rows and
    columns) or a 1-D stretch of one row (contiguous columns); else None."""
    if not isinstance(a, np.ndarray) or a.dtype != np.float64 or a.ndim not in (1, 2) or a.size == 0:
        return None
    if a.ndim == 1:
        for name, (_, field) in RECORDS.items():
            src = record_field(name, field)
            nc = a.size
            if src.ndim != 2 or nc > src.shape[1]:
                continue
            for r in range(src.shape[0]):
                for c0 in np.flatnonzero(src[r, :src.shape[1] - nc + 1] == a[0]):
                    if np.array_equal(src[r, c0:c0 + nc], a):
                        return {"record": name, "field": field, "slice": [r, [int(c0), int(c0) + nc]],
                                "kind": "float"}
        return None
    for name, (_, field) in RECORDS.items():
        src = record_field(name, field)
        nr, nc = a.shape
        if nr > src.shape[0] or nc > src.shape[1]:
            continue
        for r0 in range(src.shape[0] - nr + 1):
            starts = np.flatnonzero(src[r0, :src.shape[1] - nc + 1] == a[0, 0])
            for c0 in starts:
                if np.array_equal(src[r0:r0 + nr, c0:c0 + nc], a):
                    return {"record": name, "field": field, "slice": [[r0, r0 + nr], [int(c0), int(c0) + nc]],
                            "kind": "float"}
    return None


def _kind(dtype) -> str:
    if dtype == bool:
        return "bool"
    if np.issubdtype(dtype, np.integer):
        return "int"
    if np.issubdtype(dtype, np.floating):
        return "float"
    raise TypeError(f"unsupported dtype {dtype}")


def encode(obj, leaves=None, refs=False):
    """(JSON skeleton, list of numeric leaves) of an output; the leaves are appended to `leaves` if given. With refs,
    an unmodified slice of a sample record becomes a record-reference node."""
    leaves = [] if leaves is None else leaves

    def enc(o):
        if o is None or isinstance(o, str):
            return o
        if isinstance(o, (bool, np.bool_)) and np.ndim(o) == 0:
            return bool(o)
        if isinstance(o, dict):
            return {"$dict": [[k if isinstance(k, str) else (int(k) if isinstance(k, (int, np.integer)) else float(k)),
                               enc(v)] for k, v in o.items()]}
        if isinstance(o, (list, tuple)):
            return {"$list": [enc(v) for v in o]}
        a = np.asarray(o)
        if a.dtype == object:
            return {"$list": [enc(v) for v in a.tolist()]}
        if refs:
            node = find_record_slice(o)
            if node is not None:
                return node
        leaves.append(a)
        return {"$": len(leaves) - 1, "scalar": a.ndim == 0 and not isinstance(o, np.ndarray)}

    return enc(obj), leaves


def save(path: Path, obj, call=None) -> None:
    """Write output `obj` and, if given, the call (args, kwargs) that produced it."""
    leaves = []
    tree, _ = encode(obj, leaves)
    out = {"tree": json.dumps(tree)}
    if call is not None:
        args, kwargs = call
        out["args"] = json.dumps(encode(list(args), leaves, refs=True)[0])
        out["kwargs"] = json.dumps(encode(dict(kwargs), leaves, refs=True)[0])
    for k, a in enumerate(leaves):
        kind = _kind(a.dtype)
        out[f"v{k}"] = a.astype(np.uint8 if kind == "bool" else np.int64 if kind == "int" else np.float64)
        out[f"shape{k}"] = np.asarray(a.shape, dtype=float)
        out[f"kind{k}"] = kind
    path.parent.mkdir(parents=True, exist_ok=True)
    sio.savemat(path, out, do_compression=True, oned_as="row")


def load(path: Path):
    """The stored output."""
    m = sio.loadmat(path, squeeze_me=False)
    return _decode(json.loads(str(m["tree"][0])), m)


def load_call(path: Path):
    """The stored call (args list, kwargs dict), or None if the file holds none."""
    m = sio.loadmat(path, squeeze_me=False)
    if "args" not in m:
        return None
    return _decode(json.loads(str(m["args"][0])), m), _decode(json.loads(str(m["kwargs"][0])), m)


def _decode(tree, m):
    def dec(o):
        if isinstance(o, dict):
            if "record" in o:
                idx = tuple(e if isinstance(e, int) else slice(e[0], e[1]) for e in o["slice"])
                return record_field(o["record"], o["field"])[idx].copy()
            if "$dict" in o:
                return {k: dec(v) for k, v in o["$dict"]}
            if "$list" in o:
                return [dec(v) for v in o["$list"]]
            k = o["$"]
            shape = tuple(int(s) for s in np.asarray(m[f"shape{k}"]).ravel())
            kind = str(m[f"kind{k}"][0])
            a = np.asarray(m[f"v{k}"]).reshape(shape)
            a = a.astype(bool) if kind == "bool" else a.astype(np.int64) if kind == "int" else a.astype(float)
            if o.get("scalar"):
                return {"bool": bool, "int": int, "float": float}[kind](a)
            return a
        return o

    return dec(tree)


def compare(actual, expected, rtol=0.0, atol=0.0, where="out", scaled=False):
    """Raise AssertionError at the first difference; exact by default (rtol = atol = 0, NaN equal to NaN).

    Floating-point arrays pass when |actual - expected| <= rtol * |expected| + atol elementwise, or, with scaled,
    when |actual - expected| <= rtol * max|expected| + atol over the array (as +oset_ref/compare.m)."""
    if isinstance(expected, dict):
        assert isinstance(actual, dict), f"{where}: dict expected, got {type(actual).__name__}"
        assert set(map(_key, actual)) == set(map(_key, expected)), \
            f"{where}: keys {sorted(map(str, actual))} != {sorted(map(str, expected))}"
        act = {_key(k): v for k, v in actual.items()}
        for k, v in expected.items():
            compare(act[_key(k)], v, rtol, atol, f"{where}[{k!r}]", scaled)
        return
    if isinstance(expected, list):
        if isinstance(actual, np.ndarray) and actual.dtype == object:
            actual = actual.tolist()
        assert isinstance(actual, (list, tuple)), f"{where}: sequence expected, got {type(actual).__name__}"
        assert len(actual) == len(expected), f"{where}: length {len(actual)} != {len(expected)}"
        for i, (a, e) in enumerate(zip(actual, expected)):
            compare(a, e, rtol, atol, f"{where}[{i}]", scaled)
        return
    if expected is None or isinstance(expected, (str, bool)):
        assert actual == expected and type(actual) is type(expected) or (
            isinstance(expected, bool) and isinstance(actual, np.bool_) and bool(actual) == expected), \
            f"{where}: {actual!r} != {expected!r}"
        return
    a, e = np.asarray(actual), np.asarray(expected)
    assert a.shape == e.shape, f"{where}: shape {a.shape} != {e.shape}"
    assert _kind(a.dtype) == _kind(e.dtype), f"{where}: kind {_kind(a.dtype)} != {_kind(e.dtype)}"
    if rtol == 0 and atol == 0 or _kind(e.dtype) != "float":
        ok = np.array_equal(a, e, equal_nan=_kind(e.dtype) == "float")
        assert ok, f"{where}: values differ (max abs diff {_maxdiff(a, e)})"
    elif scaled:
        finite = np.isfinite(e)
        assert np.array_equal(a[~finite], e[~finite], equal_nan=True), f"{where}: NaN or Inf differ"
        tol = rtol * float(np.abs(e[finite]).max(initial=0.0)) + atol
        assert np.all(np.abs(a[finite] - e[finite]) <= tol), \
            f"{where}: max abs diff {_maxdiff(a, e)} > {tol} (rtol {rtol} * max|expected| + atol {atol})"
    else:
        np.testing.assert_allclose(a, e, rtol=rtol, atol=atol, equal_nan=True, err_msg=where)


def _key(k):
    return k if isinstance(k, str) else float(k)


def _maxdiff(a, e):
    with np.errstate(invalid="ignore"):
        d = np.abs(np.asarray(a, dtype=float) - np.asarray(e, dtype=float))
    d = d[np.isfinite(d)]
    return float(d.max()) if d.size else float("nan")


# The checks of a cases module's index map, shared by the tests of the reference cases.
def index_nodes(obj, path):
    """The nodes at a location of the index-map grammar (segments joined by "/": a dict key, a list, tuple or 1-D
    array position, or "*" for every element or value); "" is `obj` itself. A missing key or position gives none."""
    segments = path.split("/") if path else []

    def walk(o, segs):
        if not segs:
            return [o]
        head, rest = segs[0], segs[1:]
        if isinstance(o, dict):
            values = list(o.values()) if head == "*" else [o[head]] if head in o else []
        elif isinstance(o, (list, tuple)) or (isinstance(o, np.ndarray) and o.ndim == 1):
            values = list(o) if head == "*" else [o[int(head)]] if int(head) < len(o) else []
        else:
            values = []
        return [n for v in values for n in walk(v, rest)]

    return walk(obj, segments)


def check_index_args(func, params, entry):
    """Every location of an INDEX_ARGS entry names a parameter of `func` (params: the signature's names, in
    order), positions and names agree, and the kinds and conditions refer to listed locations."""
    by_pos = set()
    for loc in entry["args"]:
        head, _, rest = str(loc).partition("/")
        by_pos.add((params[int(head)], rest))
    by_name = set()
    for loc in entry["kwargs"]:
        head, _, rest = loc.partition("/")
        assert head in params, f"{func}: {head} is not a parameter"
        by_name.add((head, rest))
    assert by_pos == by_name, f"{func}: positions {sorted(by_pos)} != names {sorted(by_name)}"
    locations = {str(v) for v in entry["args"]} | set(entry["kwargs"])
    assert set(entry["kinds"]) <= locations, f"{func}: a kind for an unlisted location"
    assert set(entry["kinds"].values()) <= {"position", "line"}
    for loc, cond in entry.get("conditions", {}).items():
        assert loc in locations and cond["param"] in params, f"{func}: condition of {loc}"


def check_index_outputs(func, outputs, paths):
    """Every output path of INDEX_OUTPUTS reaches a node in at least one of the stored `outputs`, and every node it
    reaches holds numbers or None only."""
    def numeric(n):
        if isinstance(n, list):
            return all(numeric(v) for v in n)
        return n is None or (isinstance(n, (int, float, np.ndarray)) and not isinstance(n, bool)
                             and (not isinstance(n, np.ndarray) or n.dtype.kind in "if"))

    for path, kind in paths.items():
        assert kind in {"sample", "position", "line"}
        nodes = [n for o in outputs for n in index_nodes(o, path)]
        assert nodes, f"{func}: output path {path!r} reaches nothing"
        for n in nodes:
            assert numeric(n), f"{func}: {path!r} reaches a {type(n).__name__}"
