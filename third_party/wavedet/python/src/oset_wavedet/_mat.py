"""
_mat - MATLAB semantics for the wavedet port (private).

The wavedet code relies on MATLAB behaviours that NumPy does not share: 1-based sample numbers,
indexing that raises on an invalid index (ecg-kit's wavedet_interface.m then skips the lead), empty
results ([]) that make an `if` false and propagate through arithmetic, max/min that ignore NaN, and
round() that rounds halves away from zero. Here an empty scalar is None and sample numbers stay
1-based inside the port; the public entry point converts to 0-based. Keeping these semantics is what makes
the port give the same marks as MATLAB, including where the original's logic depends on them.

The small helpers of wavedet (modmax, zerocros, picant, picpost, buscamin, searchon, searchoff) are here too:
searchon/searchoff implement the onset and end rule of Martinez et al. 2004 (sec. II-D.2 and Appendix): from the modulus
maximum of the first (last) wave, the boundary is the first sample where |WT| falls below that maximum over K,
or the first local minimum of |WT|, whichever is nearer to the maximum.

Third-party code: derived from ecg-kit (https://github.com/marianux/ecg-kit).

Revision History:
    2002-2012: MATLAB (wavedet, ecg-kit)
    2026: Python port (ecg-diagnosis project); migrated to OSET with method help and in-code comments

Authors:
    Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna (wavedet)
    Mariano Llamedo Soria, Andres Demski (ecg-kit)
    Reza Sameni, 2026: Python port and migration to OSET

References:
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation
    on standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
    Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular signal processing. J Open
    Res Softw 2016;4:e8. doi:10.5334/jors.86

Licence:
    GPL-2.0 (the licence of ecg-kit; full text in the LICENSE file of the oset-wavedet package,
    third_party/wavedet/LICENSE).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import math

import numpy as np

E = None  # MATLAB [] (an empty scalar)


class MatlabError(Exception):
    """An error MATLAB would raise (invalid index, impossible condition)."""


def mround(x):
    """MATLAB round (halves away from zero); None stays None."""
    if x is None:
        return None
    # Element-wise for arrays (NaN stays NaN); Python's round() would round halves to even.
    if isinstance(x, np.ndarray):
        return np.sign(x) * np.floor(np.abs(x) + 0.5)
    if math.isnan(x):
        return x
    return math.copysign(math.floor(abs(x) + 0.5), x)


def add(a, b):
    """a + b with [] propagation."""
    if a is None or b is None:
        return None
    return a + b


def sub(a, b):
    """a - b with [] propagation."""
    if a is None or b is None:
        return None
    return a - b


def mmax(*v):
    """MATLAB max(a, b, ...) of scalars: [] if any operand is [], NaN ignored (NaN only if all NaN)."""
    if any(x is None for x in v):
        return None
    vals = [x for x in v if not math.isnan(x)]
    return max(vals) if vals else float("nan")


def mmin(*v):
    """MATLAB min(a, b, ...) of scalars, as mmax."""
    if any(x is None for x in v):
        return None
    vals = [x for x in v if not math.isnan(x)]
    return min(vals) if vals else float("nan")


def gt(a, b):
    """a > b; [] if an operand is [] (an `if` on it is false)."""
    if a is None or b is None:
        return None
    return a > b


def lt(a, b):
    """a < b; [] if an operand is []."""
    if a is None or b is None:
        return None
    return a < b


def ge(a, b):
    """a >= b; [] if an operand is []."""
    if a is None or b is None:
        return None
    return a >= b


def le(a, b):
    """a <= b; [] if an operand is []."""
    if a is None or b is None:
        return None
    return a <= b


def eq(a, b):
    """a == b; [] if an operand is []."""
    if a is None or b is None:
        return None
    return a == b


def ne(a, b):
    """a ~= b; [] if an operand is []."""
    if a is None or b is None:
        return None
    return a != b


def m_and(*v):
    """Element-wise & of scalars: [] if any operand is []."""
    if any(x is None for x in v):
        return None
    return all(bool(x) for x in v)


def m_or(*v):
    """Element-wise | of scalars: [] if any operand is []."""
    if any(x is None for x in v):
        return None
    return any(bool(x) for x in v)


def sc_and(a, b):
    """MATLAB a && b (b is a callable evaluated only if a is true; [] operands raise)."""
    if a is None:
        raise MatlabError("Operands to || and && must be convertible to logical scalar values.")
    if not a:
        return False
    r = b()
    if r is None:
        raise MatlabError("Operands to || and && must be convertible to logical scalar values.")
    return bool(r)


def sc_or(a, b):
    """MATLAB a || b (b callable)."""
    if a is None:
        raise MatlabError("Operands to || and && must be convertible to logical scalar values.")
    if a:
        return True
    r = b()
    if r is None:
        raise MatlabError("Operands to || and && must be convertible to logical scalar values.")
    return bool(r)


def truth(x):
    """MATLAB `if x` for a scalar or []: [] is false; NaN raises."""
    if x is None:
        return False
    if isinstance(x, float) and math.isnan(x):
        raise MatlabError("NaN's cannot be converted to logicals.")
    return bool(x)


def isempty(x):
    """MATLAB isempty for a scalar: True for []."""
    return x is None


def _idx(i, n):
    """A valid 1-based scalar index into n elements, as an int; MatlabError where MATLAB raises (an empty, NaN,
    fractional or out-of-range index)."""
    if i is None:
        raise MatlabError("empty index")
    if isinstance(i, float) and (math.isnan(i) or i != math.floor(i)):
        raise MatlabError("Array indices must be positive integers or logical values.")
    i = int(i)
    if i < 1 or i > n:
        raise MatlabError("Index exceeds the number of array elements.")
    return i


def at(x, i):
    """x(i) for a 1-D array and a scalar 1-based index; x([]) is []."""
    if i is None:
        return None
    return float(x[_idx(i, x.shape[0]) - 1])  # 1-based to 0-based


def col(w, i, s):
    """w(i, s) for the WT matrix (1-based sample i, scale s); w([], s) is []."""
    if i is None:
        return None
    return float(w[_idx(i, w.shape[0]) - 1, s - 1])  # 1-based sample and scale


def seg(w, a, b, s=None):
    """w(a:b, s) (or x(a:b) for a vector) as a NumPy view; empty if a or b is [] or b < a."""
    if a is None or b is None:
        return np.zeros(0)
    if (isinstance(a, float) and math.isnan(a)) or (isinstance(b, float) and math.isnan(b)):
        raise MatlabError("Array indices must be positive integers or logical values.")
    # A colon range a:b of non-integers covers the integers from ceil(a) to floor(b).
    a = math.ceil(a)
    b = math.floor(b)
    if b < a:
        return np.zeros(0)
    n = w.shape[0]
    if a < 1 or b > n:
        raise MatlabError("Index exceeds the number of array elements.")
    if s is None:
        return w[a - 1: b]  # 1-based inclusive a:b
    return w[a - 1: b, s - 1]


def sign(x):
    """MATLAB sign of a scalar (-1, 0, 1; NaN for NaN); [] stays []."""
    if x is None:
        return None
    return float(np.sign(x))


def mabs(x):
    """abs of a scalar; [] stays []."""
    if x is None:
        return None
    return abs(x)


# The small wavedet helpers.


def modmax(x, threshold=0.0, signo=0.0):
    """common/modmax.m with first_samp = 2: 1-based indexes of the modulus maxima of x.

    The modulus maxima of the WT mark the steepest slopes of the smoothed ECG (Martinez et al. 2004, sec. II-A);
    signo selects the maxima of one sign (+1 positive, -1 negative, 0 both).

    A modulus maximum at c (2 <= c <= lx-1) has |x(c)| >= |x(c-1)|, |x(c)| > |x(c+1)|,
    |x(c)| >= threshold and sign(x(c))*signo >= 0.
    """
    lx = x.shape[0]
    if lx <= 2:
        return np.zeros(0, dtype=int)
    if signo is None:
        signo = 0.0
    if threshold is None:
        threshold = 0.0
    a = np.abs(x)
    c = a[1:-1]
    # Interior samples only (c - 1 and c + 1 exist); signo 0 accepts either sign.
    m = (c >= a[:-2]) & (c > a[2:]) & (c >= threshold) & (np.sign(x[1:-1]) * signo >= 0)
    return np.nonzero(m)[0] + 2  # +1 for the interior slice, +1 for 1-based


def first(v):
    """v(1) of an index vector, [] if empty."""
    return int(v[0]) if v.size else None


def last(v):
    """v(end) of an index vector, [] if empty."""
    return int(v[-1]) if v.size else None


def vmax(v):
    """max(v) of a vector, [] if empty."""
    return float(np.max(v)) if v.size else None


def vmin(v):
    """min(v) of a vector, [] if empty."""
    return float(np.min(v)) if v.size else None


def zerocros(x):
    """zerocros.m: 1-based index of the first zero crossing of x (the sample of smaller modulus).

    A wave peak is a zero crossing of the WT between two modulus maxima of opposite sign (Martinez et al. 2004,
    sec. II-A). Returns [] (None) when x has no sign change.
    """
    if x.shape[0] < 2:
        return None
    # A product <= 0 of consecutive samples is a sign change or a zero (an exactly zero WT counts as a crossing).
    m = x[1:] * x[:-1]
    nz = np.nonzero(m <= 0)[0]
    if nz.size == 0:
        return None
    index = int(nz[0]) + 1  # 1-based index of the first sample of the pair
    # Of the two samples around the crossing, the one nearer to zero.
    if abs(x[index - 1]) > abs(x[index]):
        index += 1
    return index


def picant(sig, time):
    """picant.m: the peak of sig nearest to its end (sig ends at sample `time`).

    A peak is a sign change (or zero) of the first difference. Returns its sample number, [] if none.
    """
    # Search backwards from the end.
    s = sig[::-1]
    der = np.diff(s)
    if der.size < 2:
        return None
    nz = np.nonzero(der[:-1] * der[1:] <= 0)[0]
    if nz.size == 0:
        return None
    return add(time, -(int(nz[0]) + 1))  # s[k + 1] lies k + 1 samples before time


def picpost(sig, time):
    """picpost.m: the peak of sig nearest to its start (sig starts at sample `time`).

    A peak is a sign change (or zero) of the first difference. Returns its sample number, [] if none.
    """
    der = np.diff(sig)
    if der.size < 2:
        return None
    nz = np.nonzero(der[:-1] * der[1:] <= 0)[0]
    if nz.size == 0:
        return None
    return add(time, int(nz[0]) + 1)  # sig[k + 1] lies k + 1 samples after time


def buscamin(x):
    """buscamin.m: index of the first interior local minimum of |x|, 0-based in x (the 1-based index into
    x(2:end-1) that buscamin.m returns); [] if none."""
    a = np.abs(x)
    if a.size < 3:  # one interior sample and its two neighbours at least
        return None
    lm = (a[1:-1] <= a[:-2]) & (a[1:-1] <= a[2:])
    nz = np.nonzero(lm)[0]
    return int(nz[0]) + 1 if nz.size else None


def searchon(piconset, sig, K):
    """searchon.m: wave onset before piconset (sig ends at piconset).

    sig: the WT from the start of the search window to the modulus maximum at piconset; K: the threshold
    factor. Returns the sample nearest to piconset where |WT| < |WT(piconset)|/K or |WT| has a local minimum,
    the window start if neither occurs, [] if piconset is [] or the window empty.

    Inherited quirk, kept faithful as in wavedet: ind1 is a true distance from piconset, but ind2 (buscamin on the
    reversed window) is one less than the distance of the minimum, so an onset set by the local minimum lands one
    sample after it, inside the wave.
    """
    if piconset is None or sig.size == 0:
        return None
    # Threshold reference: the modulus at the maximum; search backwards from the sample before it.
    maxderon = abs(sig[-1])
    r = sig[:-1][::-1]
    nz = np.nonzero(np.abs(r) < maxderon / K)[0]
    ind1 = int(nz[0]) + 1 if nz.size else None
    ind2 = buscamin(r)
    # Neither found: the start of the window; else the nearer of the two.
    if ind1 is None and ind2 is None:
        return piconset - sig.size + 1
    if ind1 is None:
        return piconset - ind2
    if ind2 is None:
        return piconset - ind1
    return piconset - min(ind1, ind2)


def searchoff(picoffset, sig, K):
    """searchoff.m: wave end after picoffset (sig starts at picoffset).

    The mirror of searchon: the sample nearest after picoffset where |WT| < |WT(picoffset)|/K or |WT| has a
    local minimum, the window end if neither occurs, [] if picoffset is [] or the window empty.

    The same inherited quirk as searchon, kept faithful: an end set by the local minimum lands one sample before
    it, inside the wave.
    """
    if picoffset is None or sig.size == 0:
        return None
    # Threshold reference: the modulus at the maximum; search forwards from the sample after it.
    maxderoff = abs(sig[0])
    r = sig[1:]
    nz = np.nonzero(np.abs(r) < maxderoff / K)[0]
    ind1 = int(nz[0]) + 1 if nz.size else None
    ind2 = buscamin(r)
    # Neither found: the end of the window; else the nearer of the two.
    if ind1 is None and ind2 is None:
        return picoffset + sig.size - 1
    if ind1 is None:
        return picoffset + ind2
    if ind2 is None:
        return picoffset + ind1
    return picoffset + min(ind1, ind2)


def nan_if_empty(x):
    """[] as NaN, else the value as a float (the marks' arrays hold NaN where MATLAB holds [])."""
    return float("nan") if x is None else float(x)
