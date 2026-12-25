"""
MATLAB semantics for line-by-line ports of heuristic MATLAB code (private).

The LSIM delineators decide many things through MATLAB behaviours that NumPy does not share:
1-based indexing that raises on invalid indexes (their try/catch fallbacks depend on it), max
and min that ignore NaN, empty results of find, and arrays or cell arrays that grow when an
element beyond their end is assigned. These helpers keep MATLAB's 1-based sample numbers and
reproduce those behaviours, so that the Python port takes the same branches as the MATLAB code.

Revision History:
    2026: First release (for the Python port of the LSIM delineators)
    2026: rng and mx/mn return an empty array for an empty operand, as MATLAB (rng gave [nan], mx/mn raised)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import numpy as np

from oset._compat import colon as _colon


class MatlabError(Exception):
    """An error MATLAB would raise (invalid index, empty operand, ...)."""


def rng(a, b):
    """MATLAB a:b (float array; empty when b < a)."""
    # An empty bound gives an empty range, as MATLAB's []:b.
    if np.size(a) == 0 or np.size(b) == 0:
        return np.zeros(0)
    a = float(np.ravel([a])[0])
    b = float(np.ravel([b])[0])
    # A NaN bound gives NaN, as MATLAB's NaN:b.
    if np.isnan(a) or np.isnan(b):
        return np.array([np.nan])
    return _colon(a, b)


def _check(i, n):
    """0-based indexes of the 1-based MATLAB indexes i into n elements; MatlabError where MATLAB raises (a NaN,
    fractional or non-positive index, or one beyond n)."""
    i = np.asarray(i, dtype=float)
    if i.size:
        if np.any(np.isnan(i)) or np.any(i != np.floor(i)) or np.any(i < 1):
            raise MatlabError("Array indices must be positive integers or logical values.")
        if np.max(i) > n:
            raise MatlabError("Index exceeds the number of array elements.")
    return i.astype(int) - 1


def ix(v, i):
    """v(i) for a vector v and 1-based index(es) i (a scalar index gives a scalar)."""
    v = np.asarray(v)
    flat = v.ravel()
    k = _check(i, flat.size)
    return flat[k] if np.ndim(i) else flat[int(k)]


def setx(v, i, val):
    """v(i) = val in place for a vector v (no growth; MATLAB-checked indexes)."""
    k = _check(i, v.size)
    v[k] = val


def find(mask, n=None, direction="first"):
    """MATLAB find(mask[, n, direction]) for a vector: 1-based indexes (int array)."""
    idx = np.flatnonzero(np.ravel(mask)) + 1
    if n is not None:
        idx = idx[:n] if direction == "first" else idx[-n:] if idx.size else idx
    return idx


def empty(x) -> bool:
    """MATLAB isempty(x); None (a missing value) counts as empty."""
    return x is None or np.size(x) == 0


def truth(x) -> bool:
    """MATLAB if x: false when empty, else all elements nonzero."""
    if x is None:
        return False
    a = np.asarray(x)
    if a.size == 0:
        return False
    if np.any(np.isnan(a.astype(float))):
        raise MatlabError("NaN's cannot be converted to logicals.")
    return bool(np.all(a))


def sc(x) -> bool:
    """Operand of MATLAB && or ||: a logical scalar, else an error."""
    a = np.asarray(x)
    if a.size != 1:
        raise MatlabError("Operands to || and && must be convertible to logical scalar values.")
    v = float(a.ravel()[0])
    if np.isnan(v):
        raise MatlabError("NaN's cannot be converted to logicals.")
    return v != 0


def mmax(x):
    """[m, i] = max(x) of a vector: NaN ignored, first maximum, 1-based index; (NaN, 1) when all
    NaN; ([], []) when empty."""
    x = np.asarray(x, dtype=float).ravel()
    if x.size == 0:
        return np.zeros(0), np.zeros(0, dtype=int)
    if np.all(np.isnan(x)):
        return np.nan, 1
    i = int(np.nanargmax(x))
    return x[i], i + 1


def mmin(x):
    """[m, i] = min(x) of a vector (see mmax)."""
    x = np.asarray(x, dtype=float).ravel()
    if x.size == 0:
        return np.zeros(0), np.zeros(0, dtype=int)
    if np.all(np.isnan(x)):
        return np.nan, 1
    i = int(np.nanargmin(x))
    return x[i], i + 1


def max2(a, b):
    """MATLAB max(a, b): elementwise, NaN ignored, empty if an operand is empty."""
    if empty(a) or empty(b):
        return np.zeros(0)
    r = np.fmax(a, b)
    return r.item() if np.ndim(r) == 0 else r


def min2(a, b):
    """MATLAB min(a, b): elementwise, NaN ignored, empty if an operand is empty."""
    if empty(a) or empty(b):
        return np.zeros(0)
    r = np.fmin(a, b)
    return r.item() if np.ndim(r) == 0 else r


def s(x):
    """A MATLAB scalar result as a Python float (one element), else the array itself."""
    a = np.asarray(x)
    return float(a.ravel()[0]) if a.size == 1 else a


class Grow:
    """A MATLAB numeric vector that grows (zero-filled) when assigned beyond its end."""

    def __init__(self, values=None):
        self.v = [] if values is None else list(np.ravel(values).astype(float))

    def __len__(self):
        return len(self.v)

    def get(self, i):
        i = int(i)
        if i < 1:
            raise MatlabError("Array indices must be positive integers or logical values.")
        if i > len(self.v):
            raise MatlabError("Index exceeds the number of array elements.")
        return self.v[i - 1]

    def set(self, i, val):
        i = int(i)
        if i < 1:
            raise MatlabError("Array indices must be positive integers or logical values.")
        while len(self.v) < i:
            self.v.append(0.0)
        self.v[i - 1] = float(val)

    def array(self):
        return np.array(self.v, dtype=float)


class Cell:
    """A MATLAB cell vector that grows (with empty cells) when assigned beyond its end."""

    def __init__(self, n=0):
        self.v = [None] * n

    def __len__(self):
        return len(self.v)

    def get(self, i):
        i = int(i)
        if i < 1 or i > len(self.v):
            raise MatlabError("Index exceeds the number of array elements.")
        return self.v[i - 1]

    def set(self, i, val):
        i = int(i)
        while len(self.v) < i:
            self.v.append(None)
        self.v[i - 1] = val


def contains(text, pattern) -> bool:
    """if contains(text, pattern): an empty cell ([]) gives [] (false)."""
    return text is not None and pattern in text


def cond(A) -> float:
    """MATLAB cond(A) (2-norm); NaN for a matrix with NaN or Inf, as MATLAB."""
    A = np.asarray(A, dtype=float)
    if not np.all(np.isfinite(A)):
        return np.nan
    return float(np.linalg.cond(A))


def _reduce(args, fun):
    """MATLAB max or min (fun) of scalar operands: empty if an operand is empty, NaN ignored (NaN if all are
    NaN); an int when every non-NaN operand is integer-valued, so that the result can serve as an index."""
    if any(np.size(a) == 0 for a in args):
        return np.zeros(0)
    vals = [float(np.ravel([a])[0]) for a in args]
    ok = [v for v in vals if not np.isnan(v)]
    if not ok:
        return np.nan
    r = fun(ok)
    ints = all(isinstance(a, (int, np.integer)) or (isinstance(a, (float, np.floating)) and float(a).is_integer())
               for a in args if not (isinstance(a, (float, np.floating)) and np.isnan(a)))
    return int(r) if ints and float(r).is_integer() else r


def mx(*args):
    """MATLAB max(a, b, ...) of scalars: NaN ignored (NaN if all NaN); an int when all
    operands are integer-valued."""
    return _reduce(args, max)


def mn(*args):
    """MATLAB min(a, b, ...) of scalars (see mx)."""
    return _reduce(args, min)
