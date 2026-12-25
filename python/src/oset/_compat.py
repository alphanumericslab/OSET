"""
MATLAB-equivalent numerical primitives.

OSET functions are ported line by line from MATLAB. Where NumPy/SciPy defaults
differ from MATLAB built-ins (rounding of halves, filtfilt padding, sample
variance normalization, resample filter design, islocalmax semantics, ...),
the ported code calls the helpers in this module instead, so that both
languages produce the same numbers. Each helper is itself parity-tested against
the corresponding MATLAB built-in (see tests/reference/cases/_compat_*.json).

Conventions: helpers that take a MATLAB ``dim`` use MATLAB's 1-based dimension and default
to the first non-singleton dimension; indices returned to Python callers are 0-based. Unless
stated otherwise a helper covers only the call forms used inside OSET (documented in its
docstring), not every option of the MATLAB built-in.

This module is private API.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import scipy.linalg
from scipy import signal as _sig

__all__ = [
    "as_row_or_matrix",
    "colon",
    "conv2_same",
    "filter2",
    "filtfilt",
    "firpm",
    "firpmord",
    "iirnotch",
    "imgaussfilt",
    "imodwt",
    "islocalmax",
    "mmod",
    "modwt",
    "movmean",
    "movmedian",
    "movsum",
    "mround",  # noqa: F822 - oset.generic.quantization.mround, provided by __getattr__
    "prctile",
    "resample",
    "round_digits",
    "std",
    "var",
    "wden",
    "window",
]


def __getattr__(name):
    """Lazy module attribute (PEP 562) for ``mround``.

    ``_compat.mround`` is the public :func:`oset.generic.quantization.mround` (MATLAB round,
    i.e. C ``round()``, halves away from zero) itself, imported on first access because
    ``oset.generic`` imports this module and an eager import would be circular.
    """
    if name == "mround":
        from oset.generic.quantization.mround import mround

        return mround
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def std(x, axis=-1):
    """MATLAB std(x, [], dim): N-1 normalization (N when N == 1, so a single sample gives 0)."""
    x = np.asarray(x, dtype=float)
    return np.std(x, axis=axis, ddof=1 if x.shape[axis] > 1 else 0)


def var(x, axis=-1):
    """MATLAB var(x, [], dim): N-1 normalization (N when N == 1, so a single sample gives 0)."""
    x = np.asarray(x, dtype=float)
    return np.var(x, axis=axis, ddof=1 if x.shape[axis] > 1 else 0)


def round_digits(x, n):
    """MATLAB round(x, n): round half away from zero to n decimal digits.

    The value is scaled by 10**n, rounded half away from zero (NumPy's round goes to even)
    and scaled back; NaN stays NaN.
    """
    x = np.asarray(x, dtype=float)
    scale = 10.0**n
    with np.errstate(invalid="ignore"):
        r = np.sign(x) * np.floor(np.abs(x) * scale + 0.5) / scale
    return r


def as_row_or_matrix(x):
    """Float array of x without reshaping.

    A 1-D input stays 1-D (the counterpart of a MATLAB row vector); a 2-D input is read as
    channels x samples, as in the MATLAB functions.
    """
    return np.asarray(x, dtype=float)


def filtfilt(b, a, x, axis=-1):
    """MATLAB filtfilt(): odd reflection of 3*(max(len(a), len(b)) - 1) samples.

    Zero-phase filtering: the signal is extended at both ends by odd (point) reflection
    about its end values, filtered forward and backward with steady-state initial
    conditions, and the extension removed. SciPy's default pad length is
    3*max(len(a), len(b)), which differs from MATLAB's 3*(filter order) and changes the
    end samples. Like MATLAB, non-finite input is an error (SciPy would propagate NaNs).
    """
    b = np.atleast_1d(np.asarray(b, dtype=float))
    a = np.atleast_1d(np.asarray(a, dtype=float))
    if not np.all(np.isfinite(x)):
        raise ValueError("Expected input signal to be finite.")  # as MATLAB's filtfilt
    nfact = max(1, 3 * (max(len(a), len(b)) - 1))
    return _sig.filtfilt(b, a, x, axis=axis, padtype="odd", padlen=nfact)


def rat(x, tol=None):
    """MATLAB [N, D] = rat(x, tol) for a finite real scalar (continued fraction expansion).

    The continued fraction x = d1 + 1/(d2 + 1/(d3 + ...)) is expanded with MATLAB's round
    (halves away from zero) at each term, and the convergent N/D is kept as soon as
    |N/D - x| <= max(tol, eps(x)). Default tolerance 1e-6*abs(x), as MATLAB. Returns
    integers N, D with D > 0.
    """
    from oset.generic.quantization.mround import mround

    x = float(x)
    if tol is None:
        tol = 1e-6 * abs(x)
    C = np.array([[1.0, 0.0], [0.0, 1.0]])
    y = x
    while True:
        d = float(mround(y))
        y = y - d
        C = np.column_stack([C @ np.array([d, 1.0]), C[:, 0]])
        if y == 0 or abs(C[0, 0] / C[1, 0] - x) <= max(tol, np.spacing(abs(x))):
            break
        y = 1 / y
    # The sign is carried by the numerator.
    return int(C[0, 0] / np.sign(C[1, 0])), int(abs(C[1, 0]))


def resample(x, p, q, n=10, beta=5.0):
    """MATLAB resample(x, p, q, n, beta) along the last axis.

    Uses MATLAB's anti-aliasing filter: firls(2*n*max(p,q), [0 2fc 2fc 1], [1 1 0 0])
    with a Kaiser(beta) window, normalized to a DC gain of p, and MATLAB's delay
    compensation and output length. p/q is first reduced to lowest terms, as MATLAB
    does. With n = 0 the filter is a zero-order hold of length p. The output has
    ceil(N*p/q) samples for N input samples.
    """
    from fractions import Fraction

    fr = Fraction(p) / Fraction(q)
    p, q = fr.numerator, fr.denominator
    x = np.asarray(x, dtype=float)
    if p == 1 and q == 1:
        return x.copy()
    # Anti-aliasing / anti-imaging lowpass at the smaller of the two Nyquist rates (cutoff
    # 1/(2*max(p, q)) of the upsampled rate), Kaiser-windowed least-squares design.
    pqmax = max(p, q)
    if n > 0:
        fc = 1 / 2 / pqmax
        L = 2 * n * pqmax + 1
        h = _sig.firls(L, [0, 2 * fc, 2 * fc, 1], [1, 1, 0, 0]) * _sig.windows.kaiser(L, beta)
        h = p * h / np.sum(h)
    else:
        L = p
        h = np.ones(p)
    # Zero-pad the filter in front so that its group delay is an integer number of output
    # samples, and at the end so that the polyphase output covers ceil(lx*p/q) samples.
    lx = x.shape[-1]
    lhalf = (L - 1) / 2
    nz_begin = int(np.floor(q - np.mod(lhalf, q)))
    h = np.concatenate([np.zeros(nz_begin), h])
    lhalf += nz_begin
    delay = int(np.floor(np.ceil(lhalf) / q))
    nz_end = 0
    while np.ceil(((lx - 1) * p + len(h) + nz_end) / q) - delay < np.ceil(lx * p / q):
        nz_end += 1
    h = np.concatenate([h, np.zeros(nz_end)])
    # Upsample by p, filter, downsample by q, then drop the filter delay.
    y = _sig.upfirdn(h, x, p, q, axis=-1)
    ylen = int(np.ceil(lx * p / q))
    return y[..., delay:delay + ylen]


def _matlab_dim(x, dim):
    """0-based axis for a MATLAB dim (1-based); default: first non-singleton dimension."""
    if dim is None:
        nonsingleton = [i for i, n in enumerate(x.shape) if n != 1]
        return nonsingleton[0] if nonsingleton else 0
    return int(dim) - 1


def _window_bounds(k):
    """(kb, kf) samples before/after the current sample for a MATLAB moving-window length k or [kb kf].

    As in MATLAB, an odd k is centred ((k-1)/2 on each side) and an even k has one more
    sample before than after (k/2 before, k/2-1 after).
    """
    if np.isscalar(k) or np.size(k) == 1:
        k = int(np.ravel([k])[0])
        return ((k - 1) // 2, (k - 1) // 2) if k % 2 else (k // 2, k // 2 - 1)
    kb, kf = (int(v) for v in k)
    return kb, kf


def _parse_mov_args(x, args):
    """Parse the optional (dim, 'omitnan'/'includenan') arguments of the mov* helpers.

    Returns the 0-based axis (MATLAB's default dimension when dim is absent) and whether NaNs
    are omitted.
    """
    dim, omitnan = None, False
    for a in args:
        if isinstance(a, str):
            omitnan = a.lower() == "omitnan"
        else:
            dim = a
    return _matlab_dim(x, dim), omitnan


def movmean(x, k, *args):
    """MATLAB movmean(x, k[, dim][, 'omitnan']) with 'shrink' endpoints.

    k is a window length or [kb kf]; dim is MATLAB's (1-based) dimension. Near the ends the
    window is truncated ('shrink') and the mean is taken over the available samples only;
    with 'omitnan' the NaNs are excluded from both the sum and the count (a window of only
    NaNs gives NaN).
    """
    x = np.asarray(x, dtype=float)
    axis, omitnan = _parse_mov_args(x, args)
    kb, kf = _window_bounds(k)
    xm = np.moveaxis(x, axis, -1)
    n = xm.shape[-1]
    ones = np.ones(kb + kf + 1)
    nan = np.isnan(xm)

    # Window sums by full convolution with a box, cropped so that output i covers [i-kb, i+kf].
    def wsum(v):
        return np.apply_along_axis(lambda u: np.convolve(u, ones)[kf:kf + n], -1, v)

    if omitnan:
        with np.errstate(invalid="ignore", divide="ignore"):
            out = wsum(np.where(nan, 0.0, xm)) / wsum((~nan).astype(float))
    else:
        # Number of samples inside each truncated window.
        idx = np.arange(n)
        counts = np.minimum(idx + kf, n - 1) - np.maximum(idx - kb, 0) + 1
        out = wsum(xm) / counts
    return np.moveaxis(out, -1, axis)


def movsum(x, k, *args):
    """MATLAB movsum(x, k[, dim][, 'omitnan']) with 'shrink' endpoints.

    Same window convention as movmean; with 'omitnan' the NaNs contribute zero.
    """
    x = np.asarray(x, dtype=float)
    axis, omitnan = _parse_mov_args(x, args)
    kb, kf = _window_bounds(k)
    xm = np.moveaxis(x, axis, -1)
    n = xm.shape[-1]
    ones = np.ones(kb + kf + 1)
    if omitnan:
        xm = np.where(np.isnan(xm), 0.0, xm)
    out = np.apply_along_axis(lambda u: np.convolve(u, ones)[kf:kf + n], -1, xm)
    return np.moveaxis(out, -1, axis)


def movmedian(x, k, *args):
    """MATLAB movmedian(x, k[, dim][, 'omitnan']) with 'shrink' endpoints.

    Same window convention as movmean; the median of each truncated window is computed
    directly (O(n*k)). Without 'omitnan' a window containing a NaN gives NaN.
    """
    x = np.asarray(x, dtype=float)
    axis, omitnan = _parse_mov_args(x, args)
    kb, kf = _window_bounds(k)
    xm = np.moveaxis(x, axis, -1)
    n = xm.shape[-1]
    out = np.empty_like(xm)
    med = np.nanmedian if omitnan else np.median
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN windows -> NaN (as MATLAB)
        for i in range(n):
            out[..., i] = med(xm[..., max(i - kb, 0):min(i + kf, n - 1) + 1], axis=-1)
    return np.moveaxis(out, -1, axis)


def prctile(x, p, dim=None):
    """MATLAB prctile(x, p[, dim]): Hazen plotting positions, NaNs ignored.

    p is in percent (0..100). MATLAB places the sorted samples at the percentiles
    100*(i - 0.5)/n (Hazen), interpolates linearly between them and clamps outside; this
    is NumPy's 'hazen' method. The output has the size of x with dimension dim replaced
    by numel(p); for a vector x the output is a vector of numel(p) values (a scalar for a
    scalar p).
    """
    x = np.asarray(x, dtype=float)
    p = np.asarray(p, dtype=float)
    axis = _matlab_dim(x, dim)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        q = np.nanpercentile(x, np.atleast_1d(p), axis=axis, method="hazen")
    q = np.moveaxis(q, 0, axis)  # percentiles replace the reduced dimension
    if x.ndim == 1:
        return q.reshape(-1)[0] if p.ndim == 0 else q.reshape(-1)
    return q


def iirnotch(w0, bw, ab=None):
    """MATLAB iirnotch(w0, bw[, ab]): second-order IIR notch (DSP System Toolbox).

    w0 is the notch frequency and bw the bandwidth, both normalized to the Nyquist
    frequency (0 < w0 < 1); ab is the attenuation in dB at which bw is measured (default
    3.01 dB, i.e. -10*log10(0.5)). Bilinear-transform design: zeros on the unit circle at
    +/-w0, poles inside it with a radius set by bw. Returns (num, den).
    """
    ab = abs(10 * np.log10(0.5)) if ab is None else ab
    bw, w0 = bw * np.pi, w0 * np.pi
    gb = 10 ** (-ab / 20)
    beta = (np.sqrt(1 - gb**2) / gb) * np.tan(bw / 2)
    gain = 1 / (1 + beta)
    num = gain * np.array([1.0, -2 * np.cos(w0), 1.0])
    den = np.array([1.0, -2 * gain * np.cos(w0), 2 * gain - 1])
    return num, den


def firpmord(fcuts, mags, devs, fsamp=2.0):
    """MATLAB firpmord(f, a, dev[, fs]): Parks-McClellan order estimate.

    f are the band edges (Hz when fsamp is given, default fsamp = 2 so that 1 is Nyquist),
    a the desired amplitude of each band and dev the maximum allowed deviation (ripple) of
    each band. The order of each transition band is estimated by the empirical formula of
    Herrmann, Rabiner and Chan for lowpass filters, applied to the single transition
    (two bands) or to both transitions of every interior band, and the largest estimate
    is kept. Returns (n, fo, ao, w) as MATLAB, to be passed on to firpm: the order, the
    normalized band edges, the amplitude at each edge and the band weights
    max(dev)/dev. The order is made even when the last band is a passband (a type I
    filter is needed for a nonzero response at Nyquist).

    References
    ----------
    O. Herrmann, L. R. Rabiner and D. S. K. Chan, "Practical design rules for optimum
    finite impulse response low-pass digital filters," Bell System Technical Journal,
    vol. 52, no. 6, pp. 769-799, 1973.
    """
    fcuts = np.asarray(fcuts, dtype=float).ravel() / fsamp
    mags = np.asarray(mags, dtype=float).ravel()
    devs = np.asarray(devs, dtype=float).ravel()
    if np.any(fcuts > 0.5) or np.any(fcuts < 0):
        raise ValueError("Frequency edges must be within [0, fs/2]")
    nbands = len(mags)
    if len(devs) != nbands or len(fcuts) != 2 * (nbands - 1):
        raise ValueError("Inconsistent firpmord inputs")
    # Deviations relative to the band amplitude (absolute for stopbands).
    devs = devs / ((mags == 0) + mags)
    f1, f2 = fcuts[0::2], fcuts[1::2]
    n = int(np.argmin(f2 - f1))

    def remlpord(fr1, fr2, d1, d2):
        """Herrmann-Rabiner-Chan length estimate of a lowpass with transition [fr1, fr2]
        (normalized to fs = 1) and passband/stopband deviations d1, d2."""
        aa = np.array([[-4.278e-01, -4.761e-01, 0], [-5.941e-01, 7.114e-02, 0],
                       [-2.660e-03, 5.309e-03, 0]])
        l1, l2 = np.log10(d1), np.log10(d2)
        d = np.array([1, l1, l1 * l1]) @ aa @ np.array([1, l2, l2 * l2])
        fk = np.array([1.0, l1 - l2]) @ np.array([11.01217, 0.51244])
        df = abs(fr2 - fr1)
        return d / df - fk * df + 1

    if nbands == 2:
        L = remlpord(f1[n], f2[n], devs[0], devs[1])
    else:
        L = 0.0
        for i in range(1, nbands - 1):
            L = max(L, remlpord(f1[i - 1], f2[i - 1], devs[i], devs[i - 1]),
                    remlpord(f1[i], f2[i], devs[i], devs[i + 1]))
    N = int(np.ceil(L)) - 1
    ff = np.concatenate([[0.0], 2 * fcuts, [1.0]])
    am = np.zeros(2 * nbands - 1)
    am[0::2] = mags
    aa = np.concatenate([am, [0.0]]) + np.concatenate([[0.0], am])
    wts = np.max(devs) / devs
    if aa[-1] != 0 and N % 2:
        N += 1
    return N, ff, aa, wts


def firpm(n, ff, aa, w=None):
    """MATLAB firpm(n, f, a[, w]) for piecewise-constant bands (scipy.signal.remez).

    Order-n (n+1 taps) Parks-McClellan equiripple FIR. ff are the band edges normalized to
    Nyquist (as returned by firpmord) and aa the amplitude at each edge; only the first
    amplitude of each band is used, so sloped bands are not supported.
    """
    ff = np.asarray(ff, dtype=float)
    aa = np.asarray(aa, dtype=float)
    return _sig.remez(n + 1, ff, aa[0::2], weight=w, fs=2.0, maxiter=250)


_MATLAB_WINDOWS = {"hamming": "hamming", "hann": "hann", "blackman": "blackman",
                   "rectwin": "boxcar", "bartlett": "bartlett", "triang": "triang"}


def window(wname, L):
    """MATLAB window(@wname, L) for common symmetric windows (or any callable).

    Supported names: hamming, hann, hanning, blackman, rectwin, bartlett, triang (with or
    without a leading '@'). A callable is called as wname(L).
    """
    if callable(wname):
        return np.asarray(wname(L), dtype=float).ravel()
    name = str(wname).lstrip("@").lower()
    if name == "hanning":  # MATLAB hanning excludes the zero end points
        return _sig.windows.hann(L + 2, sym=True)[1:-1]
    if name not in _MATLAB_WINDOWS:
        raise ValueError(f"Unsupported window: {wname}")
    return _sig.windows.get_window(_MATLAB_WINDOWS[name], L, fftbins=False)


def _parse_nv(args):
    """Parse the islocalmax name/value options (case-insensitive) into a dict with MATLAB's defaults."""
    opts = {"maxnumextrema": np.inf, "minseparation": 0.0, "minprominence": 0.0,
            "flatselection": "center"}
    if len(args) % 2:
        raise ValueError("Name-value arguments must come in pairs")
    for name, val in zip(args[::2], args[1::2]):
        key = str(name).lower()
        if key not in opts:
            raise ValueError(f"Unsupported islocalmax option: {name}")
        opts[key] = val.lower() if isinstance(val, str) else float(val)
    return opts


def _all_local_max(a):
    """All local maxima of a (MATLAB getAllLocalMax) and the first difference of a.

    A sample is a maximum when the sign of the slope changes from + to -, ignoring flat
    steps, so a plateau maximum is marked at its first sample (FlatSelection is applied
    later). End points are never maxima.
    """
    n = len(a)
    da = np.diff(a)
    s = np.sign(da)
    mask = s != 0
    maxv = np.zeros(n, dtype=bool)
    if np.any(mask):
        # Sign changes of the non-zero slopes, mapped back to the sample that starts each run.
        sk = s[mask]
        mv = np.concatenate([[False], np.diff(sk) < 0, [False]])
        sel = np.concatenate([[True], mask])
        maxv[sel] = mv
    return maxv, da


def _prominence(a, maxv):
    """Topographic prominence of each local maximum (full-signal window).

    For a maximum at k, the nearest strictly higher sample on each side bounds a search
    range; the key col on each side is the minimum of a between k and that sample (or the
    signal end), and the prominence is a[k] minus the higher of the two cols.
    """
    n = len(a)
    p = np.zeros(n)
    idx = np.flatnonzero(maxv)
    if idx.size == 0:
        return p
    # previous/next strictly greater element via monotonic stacks
    prev_g = np.full(n, -1)
    stack = []
    for i in range(n):
        while stack and a[stack[-1]] <= a[i]:
            stack.pop()
        prev_g[i] = stack[-1] if stack else -1
        stack.append(i)
    next_g = np.full(n, n)
    stack = []
    for i in range(n - 1, -1, -1):
        while stack and a[stack[-1]] <= a[i]:
            stack.pop()
        next_g[i] = stack[-1] if stack else n
        stack.append(i)
    for k in idx:
        lo = prev_g[k] + 1 if prev_g[k] >= 0 else 0
        hi = next_g[k] - 1 if next_g[k] < n else n - 1
        left_min = np.min(a[lo:k + 1]) if prev_g[k] >= 0 else np.min(a[:k + 1])
        right_min = np.min(a[k:hi + 1]) if next_g[k] < n else np.min(a[k:])
        p[k] = a[k] - max(left_min, right_min)
    return p


def _filter_by_distance(a, p, maxv, min_sep):
    """MATLAB filterByDistance (flat selection other than 'last').

    Enforces MinSeparation: a maximum is dropped when another maximum within min_sep
    samples is more prominent (on its left, ties also drop it; on its right, only strictly
    more prominent). Distances are measured from the end of a plateau on one side to the
    start on the other, as in MATLAB. maxv is modified in place and returned.
    """
    loc = np.flatnonzero(maxv)
    d = np.flatnonzero(np.diff(a))  # positions where the signal changes (0-based i: a[i]!=a[i+1])
    n = len(loc)
    left_ix = loc.astype(float).copy()
    right_ix = left_ix.copy()
    # Right end of each (possibly flat) maximum: the last sample before the signal changes.
    for i in range(n):
        k = loc[i]
        cand = d[d >= k]
        right_ix[i] = cand[0]
    # Two-pointer sweep: [left, right] spans the maxima within min_sep of maximum i.
    left = 0
    right = 0
    for i in range(n):
        while left_ix[i] - right_ix[left] >= min_sep:
            left += 1
        right = max(i, right)
        while right <= n - 2 and left_ix[right + 1] - right_ix[i] < min_sep:
            right += 1
        left_idx = loc[left:i]
        left_idx = left_idx[maxv[left_idx]]
        left_max = np.max(p[left_idx]) if left_idx.size else None
        r_idx = loc[i + 1:right + 1]
        right_max = np.max(p[r_idx]) if r_idx.size else None
        if left_max is not None and left_max >= p[loc[i]] or right_max is not None and right_max > p[loc[i]]:
            maxv[loc[i]] = False
    return maxv


def islocalmax(x, *args):
    """MATLAB islocalmax(x, Name, Value, ...) for a real 1-D vector without NaN/Inf.

    Supported options: 'MaxNumExtrema', 'MinSeparation' (in samples),
    'MinProminence', 'FlatSelection' ('center' or 'first'). Returns a boolean vector the
    length of x. Selection follows MATLAB: minimum prominence, then minimum separation
    (keeping the more prominent maxima), then the MaxNumExtrema most prominent maxima.
    """
    return _local_max(x, args)[0]


def _local_max(x, args):
    """(tf, P) of MATLAB [tf, P] = islocalmax(x, ...); shared by islocalmax/islocalmin and their _prom forms."""
    opts = _parse_nv(args)
    a = np.asarray(x, dtype=float).ravel()
    n = len(a)
    # Fewer than three samples or an all-zero signal has no interior maximum (as MATLAB).
    if n < 3 or not np.any(a):
        return np.zeros(n, dtype=bool), np.zeros(n)
    maxv, da = _all_local_max(a)
    prefiltered = maxv.copy()
    # Prominences are only needed when a selection rule uses them.
    filter_by_num = opts["maxnumextrema"] < np.sum(maxv)
    need_p = filter_by_num or opts["minseparation"] > 0 or opts["minprominence"] > 0
    p = _prominence(a, maxv) if need_p else np.zeros(n)
    if opts["minprominence"] > 0:
        maxv &= p >= opts["minprominence"]
    if opts["minseparation"] > 0:
        maxv = _filter_by_distance(a, p, maxv, opts["minseparation"])
    # Keep the MaxNumExtrema most prominent maxima (ties in index order).
    if opts["maxnumextrema"] < np.sum(maxv):
        loc = np.flatnonzero(maxv)
        order = np.argsort(-p[loc], kind="stable")
        maxv[loc[order[int(opts["maxnumextrema"]):]]] = False
    # The returned P is the prominence of every local maximum before selection.
    P = _prominence(a, prefiltered)
    flat = da == 0
    on_flat = np.concatenate([flat, [False]]) | np.concatenate([[False], flat])
    for k in np.flatnonzero(on_flat & prefiltered):  # flat maxima: P spans the plateau
        r = k
        while r < n - 1 and flat[r]:
            r += 1
        if opts["flatselection"] == "center" and maxv[k]:
            maxv[k] = False
            maxv[(k + r) // 2] = True
        if P[k] > 0:
            P[k:r + 1] = P[k]
    return maxv, P


def islocalmax_prom(x, *args):
    """MATLAB [tf, P] = islocalmax(x, Name, Value, ...): P is the prominence of every local
    maximum (before the MinSeparation/MaxNumExtrema selection), spread over plateaus."""
    return _local_max(x, args)


def islocalmin(x, *args):
    """MATLAB islocalmin(x, Name, Value, ...): local maxima of -x, same options as islocalmax."""
    return _local_max(-np.asarray(x, dtype=float), args)[0]


def islocalmin_prom(x, *args):
    """MATLAB [tf, P] = islocalmin(x, Name, Value, ...): islocalmax_prom of -x."""
    return _local_max(-np.asarray(x, dtype=float), args)


def colon(a, d, b=None):
    """MATLAB a:d:b (or a:b): built symmetrically from both ends, exact end point.

    NumPy's arange accumulates a + k*d, which can miss b by one ulp and change
    the length or the last value compared to MATLAB. As MATLAB, the number of steps is
    computed exactly for integer start and step and with a 2*eps relative tolerance
    otherwise; the first half of the vector is a + k*d and the second half last - k*d,
    so that both end points are exact. A non-finite argument gives NaN and an empty range
    gives an empty vector.
    """
    if b is None:
        d, b = 1.0, d
    a, d, b = float(a), float(d), float(b)
    if not (np.isfinite(a) and np.isfinite(d) and np.isfinite(b)):
        return np.array([np.nan])
    if d == 0 or (a < b and d < 0) or (b < a and d > 0):
        return np.zeros(0)
    tol = 2.0 * np.finfo(float).eps * max(abs(a), abs(b))
    sig = np.sign(d)
    integer_steps = a == np.floor(a) and d == np.floor(d)
    if a == np.floor(a) and d == 1:
        n = int(np.floor(b) - a)
    elif integer_steps:
        q = np.floor(a / d)
        r = a - q * d
        n = int(np.floor((b - r) / d) - q)
    else:
        n = int(np.round((b - a) / d))
        if sig * (a + n * d - b) > tol:
            n -= 1
    last = a + n * d
    if not integer_steps and sig * (last - b) > -tol:
        last = b
    v = np.zeros(n + 1)
    k = np.arange(n // 2 + 1)
    v[n - k] = last - k * d
    v[k] = a + k * d
    if n % 2 == 0:
        v[n // 2] = a + (last - a) / 2  # MATLAB's middle element (verified empirically)
    return v


_EPS = np.finfo(float).eps


def _mmod_scalar(x, y):
    """mmod for two Python or NumPy scalars (the per-sample loops), without array overhead."""
    if y == 0:
        return np.float64(x)
    if not math.isfinite(x):
        return np.float64(np.nan)
    r = math.fmod(x, y)  # exact remainder with the sign of x (C fmod; x for an infinite y)
    if r != 0 and (r < 0) != (y < 0):
        r += y
    if math.isfinite(y) and y != round(y):
        q = x / y
        if math.isfinite(q) and abs(q - round(q)) <= _EPS * abs(q):
            r = 0.0
    return np.float64(r)


def mmod(x, y):
    """MATLAB mod(x, y): the remainder of x/y with the sign of y, x - floor(x./y).*y.

    As MATLAB's mod: the remainder is exact (C fmod, then y added when its sign differs from
    the sign of y, so mod(-1e-300, 3) = 3, as x - floor(x/y)*y rounds); a remainder within
    round-off of a multiple of y is snapped to 0 when y is not an integer, i.e. when
    abs(x/y - round(x/y)) <= eps*abs(x/y) (so mod(0.3, 0.1) = 0 and mod(-0.3, 0.1) = 0, where
    the plain formula gives about 0.1); mod(x, 0) = x; mod(x, Inf) = x for x >= 0 and Inf for
    x < 0; mod(+-Inf or NaN, y) = NaN. x and y broadcast; scalar inputs give a NumPy scalar.
    Checked against MATLAB R2024b mod (tests/reference/cases/_compat_mmod.json).
    """
    if np.ndim(x) == 0 and np.ndim(y) == 0:
        return _mmod_scalar(float(x), float(y))
    x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.fmod(x, y)  # exact remainder with the sign of x (NaN for an infinite x)
        r = np.where((r != 0) & ((r < 0) != (y < 0)), r + y, r)
        q = x / y
        near = np.abs(q - np.rint(q)) <= _EPS * np.abs(q)  # within round-off of a multiple of y
        snap = np.isfinite(y) & (y != np.rint(y)) & np.isfinite(q) & near
    r = np.where(snap, 0.0, r)
    return np.where(y == 0, x, r)


def _thselect(x, tptr):
    """MATLAB thselect(x, tptr) for a vector: wavelet threshold for unit-variance noise.

    'rigrsure': Stein's unbiased risk estimate (SURE) minimized over the candidate
    thresholds |x|; 'sqtwolog': the universal threshold sqrt(2 log n); 'heursure': the
    universal threshold when the signal-to-noise ratio is low (energy test eta < crit),
    otherwise the smaller of SURE and universal; 'minimaxi': Donoho-Johnstone minimax
    threshold (0 for n <= 32).

    References
    ----------
    D. L. Donoho and I. M. Johnstone, "Ideal spatial adaptation by wavelet shrinkage,"
    Biometrika, vol. 81, no. 3, pp. 425-455, 1994.

    D. L. Donoho and I. M. Johnstone, "Adapting to unknown smoothness via wavelet
    shrinkage," Journal of the American Statistical Association, vol. 90, no. 432,
    pp. 1200-1224, 1995.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    if tptr == "rigrsure":
        sx = np.sort(np.abs(x))
        sx2 = sx**2
        risks = ((n - 2 * np.arange(1, n + 1)) + np.cumsum(sx2) + np.arange(n - 1, -1, -1) * sx2) / n
        return sx[int(np.argmin(risks))]
    if tptr == "heursure":
        hthr = np.sqrt(2 * np.log(n))
        eta = np.sum(np.abs(x) ** 2 - n) / n  # as MATLAB: n subtracted per element
        crit = (np.log(n) / np.log(2)) ** 1.5 / np.sqrt(n)
        thr = _thselect(x, "rigrsure")
        thr = min(thr, hthr)
        return hthr if eta < crit else thr
    if tptr == "sqtwolog":
        return np.sqrt(2 * np.log(n))
    if tptr == "minimaxi":
        return 0.0 if n <= 32 else 0.3936 + 0.1829 * (np.log(n) / np.log(2))
    raise ValueError(f"Invalid threshold selection rule: {tptr}")


# Cache of MATLAB wfilters coefficients, loaded from data/matlab_wavelet_filters.json on first use.
_WAVELETS = {}


def matlab_wavelet(wname):
    """pywt.Wavelet with MATLAB's wfilters coefficients (falls back to PyWavelets).

    The stored coefficients of some wavelets differ slightly between MATLAB and
    PyWavelets (coif5 by about 1e-5); using MATLAB's filter bank keeps the decompositions
    identical. Names absent from the stored table are taken from PyWavelets.
    """
    import pywt

    if not _WAVELETS:
        import json
        from pathlib import Path

        path = Path(__file__).parent / "data" / "matlab_wavelet_filters.json"
        _WAVELETS.update(json.loads(path.read_text()))
    f = _WAVELETS.get(wname)
    if f is None:
        return pywt.Wavelet(wname)
    bank = [np.atleast_1d(f[k]).tolist() for k in ("dec_lo", "dec_hi", "rec_lo", "rec_hi")]
    return pywt.Wavelet(wname, filter_bank=bank)


def wden(x, tptr, sorh, scal, n, wname):
    """MATLAB wden(x, tptr, sorh, scal, n, wname) (Wavelet Toolbox), 'sym' extension.

    Wavelet denoising: n-level DWT of x, soft ('s') or hard ('h') thresholding of the
    detail coefficients and reconstruction. The threshold rule tptr is that of _thselect,
    scaled by a noise level estimated as median(|d|)/0.6745 from the finest details
    (scal = 'sln'), from each level (scal = 'mln') or taken as 1 (scal = 'one').
    Thresholds of the 'sqtwolog' and 'minimaxi' rules are computed from the
    full coefficient vector, as in MATLAB. The approximation coefficients are kept.
    """
    import pywt

    x = np.asarray(x, dtype=float).ravel()
    wav = matlab_wavelet(wname)
    coeffs = pywt.wavedec(x, wav, mode="symmetric", level=n)
    c_all = np.concatenate(coeffs)
    details = [coeffs[-k] for k in range(1, n + 1)]  # level 1 (finest) ... n
    # Noise level per detail level (0.6745 is the median of |N(0, 1)|).
    if scal == "one":
        s = np.ones(n)
    elif scal == "sln":
        s = np.full(n, np.median(np.abs(details[0])) / 0.6745)
    elif scal == "mln":
        s = np.array([np.median(np.abs(d)) / 0.6745 for d in details])
    else:
        raise ValueError(f"Invalid noise scaling: {scal}")
    for k in range(n):
        d = details[k]
        if tptr in ("sqtwolog", "minimaxi"):
            thr = _thselect(c_all, tptr)
        elif s[k] < np.sqrt(np.finfo(float).eps) * np.max(d):
            thr = 0.0  # negligible noise level: no thresholding (as MATLAB)
        else:
            thr = _thselect(d / s[k], tptr)
        t = thr * s[k]
        if sorh == "s":
            coeffs[-(k + 1)] = np.sign(d) * np.maximum(np.abs(d) - t, 0)
        elif sorh == "h":
            coeffs[-(k + 1)] = d * (np.abs(d) > t)
        else:
            raise ValueError(f"Invalid thresholding type: {sorh}")
    return pywt.waverec(coeffs, wav, mode="symmetric")[:len(x)]


def _modwt_filters(wname):
    """MODWT scaling and wavelet filters: MATLAB's reconstruction filters divided by sqrt(2)."""
    w = matlab_wavelet(wname)
    return np.asarray(w.rec_lo, dtype=float) / np.sqrt(2), np.asarray(w.rec_hi, dtype=float) / np.sqrt(2)


def _modwt_args(args, default_level):
    """Parse the optional (wname, level) arguments of modwt/imodwt (default sym4).

    Only periodic boundaries are supported; 'reflection' raises an error.
    """
    wname, level = "sym4", default_level
    for a in args:
        if isinstance(a, str):
            if a.lower() == "reflection":
                raise ValueError("Only periodic boundaries are supported")
            wname = a
        else:
            level = int(a)
    return wname, level


def modwt(x, *args):
    """MATLAB modwt(x[, wname][, level]) (Wavelet Toolbox; periodic boundary, default sym4).

    Maximal overlap (undecimated) DWT computed in the frequency domain, as MATLAB: at
    level j the filters are upsampled by 2**(j-1) (their DFT is sampled at 2**(j-1)*k),
    the wavelet coefficients are the inverse DFT of H_j times the current scaling
    spectrum, and the scaling spectrum is multiplied by G_j. The default level is
    floor(log2(N)). Returns the (level+1) x N matrix [W1; ...; WJ; VJ].

    References
    ----------
    D. B. Percival and A. T. Walden, Wavelet Methods for Time Series Analysis. Cambridge
    University Press, 2000.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    if n < 2:
        raise ValueError("Signal length must be at least 2")
    wname, J = _modwt_args(args, int(np.floor(np.log2(n))))
    if J <= 0 or J > int(np.floor(np.log2(n))):
        raise ValueError("Invalid MODWT level")
    lo, hi = _modwt_filters(wname)
    # Signals shorter than the filter are periodized (as MATLAB) and cropped back at the end.
    if n < len(lo):
        x = np.concatenate([x, np.tile(x, int(np.ceil(len(lo) - n)))])
    nrep = len(x)
    G, H = np.fft.fft(lo, nrep), np.fft.fft(hi, nrep)
    vhat = np.fft.fft(x)
    w = np.zeros((J + 1, nrep))
    k = np.arange(nrep)
    for j in range(1, J + 1):
        up = (2 ** (j - 1) * k) % nrep
        w[j - 1] = np.real(np.fft.ifft(H[up] * vhat))
        vhat = G[up] * vhat
    w[J] = np.real(np.fft.ifft(vhat))
    return w[:, :n]


def imodwt(w, *args):
    """MATLAB imodwt(w[, wname][, lev]) (Wavelet Toolbox; periodic boundary, default sym4).

    Inverse of modwt: starting from VJ, each level adds back its details through the
    conjugate (time-reversed) filters, down to level lev (default 0, the full
    reconstruction; lev > 0 returns the level-lev scaling coefficients V_lev).
    """
    w = np.asarray(w, dtype=float)
    J = w.shape[0] - 1
    n = w.shape[1]
    wname, lev = _modwt_args(args, 0)
    lo, hi = _modwt_filters(wname)
    if n < len(lo):
        w = np.hstack([w, np.tile(w, (1, int(np.ceil(len(lo) - n))))])
    nrep = w.shape[1]
    G, H = np.fft.fft(lo, nrep), np.fft.fft(hi, nrep)
    if lev + 1 > J:
        raise ValueError("Incorrect reconstruction level")
    k = np.arange(nrep)
    vin = w[J]
    for j in range(J, lev, -1):
        up = (2 ** (j - 1) * k) % nrep
        vin = np.real(np.fft.ifft(np.conj(G[up]) * np.fft.fft(vin) + np.conj(H[up]) * np.fft.fft(w[j - 1])))
    return vin[:n]


def conv2_same(A, B):
    """MATLAB conv2(A, B, 'same'): central part of the full 2-D convolution, the size of A.

    The crop starts at floor(size(B)/2), MATLAB's offset for even-sized kernels.
    """
    from scipy.signal import convolve2d

    A = np.atleast_2d(np.asarray(A, dtype=float))
    B = np.atleast_2d(np.asarray(B, dtype=float))
    full = convolve2d(A, B, mode="full")
    r0, c0 = B.shape[0] // 2, B.shape[1] // 2
    return full[r0:r0 + A.shape[0], c0:c0 + A.shape[1]]


def filter2(h, X):
    """MATLAB filter2(h, X) ('same' 2-D correlation with zero padding)."""
    return conv2_same(X, np.rot90(np.atleast_2d(h), 2))


def imgaussfilt(A, sigma):
    """MATLAB imgaussfilt(A, sigma) (Image Processing Toolbox): separable Gaussian
    kernel of size 2*ceil(2*sigma)+1, normalized to unit sum, 'replicate' padding."""
    A = np.atleast_2d(np.asarray(A, dtype=float))
    half = int(np.ceil(2 * sigma))
    t = np.arange(-half, half + 1)
    g = np.exp(-(t**2) / (2 * sigma**2))
    g = g / np.sum(g)
    P = np.pad(A, half, mode="edge")
    P = np.apply_along_axis(lambda v: np.convolve(v, g, mode="valid"), 0, P)
    return np.apply_along_axis(lambda v: np.convolve(v, g, mode="valid"), 1, P)


def sort_rank(x, mode="ascend"):
    """0-based permutation of MATLAB [~, rank] = sort(x, mode) (stable; NaNs last when
    ascending, first when descending)."""
    x = np.asarray(x, dtype=float).ravel()
    if mode == "ascend":
        return np.argsort(x, kind="stable")
    if mode == "descend":
        # Primary key: NaN first; secondary key: -x (stable, so ties keep index order).
        nan = np.isnan(x)
        return np.lexsort((np.where(nan, 0.0, -x), ~nan))
    raise ValueError("Undefined ranking mode. Please use 'ascend' or 'descend'.")


def _binpicker(xmin, xmax, nbins, raw_bin_width):
    """matlab.internal.math.binpicker for a given number of bins: MATLAB's histogram edges.

    The raw bin width is rounded to a "nice" value (a power of ten times an integer), the
    left edge is aligned to a multiple of that width, and (for nbins > 1) the width is then
    recomputed as the smallest multiple of a power of ten with which nbins bins cover
    [left, xmax]. For nearly constant data the outer edges are rounded outwards to
    half-integers around the value.
    """
    xscale = max(abs(xmin), abs(xmax))
    xrange = xmax - xmin
    raw_bin_width = max(raw_bin_width, np.spacing(xscale))
    if xrange > max(np.sqrt(np.finfo(float).eps) * xscale, np.finfo(float).tiny):
        pow10 = 10.0 ** np.floor(np.log10(raw_bin_width))
        bin_width = pow10 * np.floor(raw_bin_width / pow10)
        left = max(min(bin_width * np.floor(xmin / bin_width), xmin), -np.finfo(float).max)
        if nbins > 1:
            ll = (xmax - left) / nbins
            ul = (xmax - left) / (nbins - 1)
            p10 = 10.0 ** np.floor(np.log10(ul - ll))
            bin_width = p10 * np.ceil(ll / p10)
        right = min(max(left + nbins * bin_width, xmax), np.finfo(float).max)
    else:  # nearly constant data
        bin_range = max(1, np.ceil(nbins * np.spacing(xscale)))
        left = np.floor(2 * (xmin - bin_range / 4)) / 2
        right = np.ceil(2 * (xmax + bin_range / 4)) / 2
        bin_width = (right - left) / nbins
    if not np.isfinite(bin_width):
        return np.linspace(left, right, nbins + 1)
    return np.concatenate([[left], left + np.arange(1, nbins) * bin_width, [right]])


def histcounts(x, nbins):
    """MATLAB [n, edges] = histcounts(x, nbins) (finite data; last bin closed).

    Edges from MATLAB's binpicker; non-finite samples are ignored. Bins are [e_i, e_{i+1})
    except the last, which includes its right edge. Counts are returned as floats.
    """
    x = np.asarray(x, dtype=float).ravel()
    xf = x[np.isfinite(x)]
    nbins = int(nbins)
    xmin, xmax = float(np.min(xf)), float(np.max(xf))
    edges = _binpicker(xmin, xmax, nbins, (xmax - xmin) / nbins)
    k = np.searchsorted(edges, xf, side="right") - 1
    k[xf == edges[-1]] = nbins - 1
    k = k[(k >= 0) & (k < nbins)]
    return np.bincount(k, minlength=nbins).astype(float), edges


def conv_same(u, v):
    """MATLAB conv(u, v, 'same') for vectors (central part, MATLAB's offset for even length(v))."""
    u = np.asarray(u, dtype=float).ravel()
    v = np.asarray(v, dtype=float).ravel()
    start = len(v) // 2
    return np.convolve(u, v)[start:start + len(u)]


# Random numbers.
# MATLAB's default generator is MT19937: after rng(seed), rand and randi give the same
# stream as numpy.random.RandomState (MATLAB's seed 0 is MT19937's 5489). MATLAB's randn
# (ziggurat) has no NumPy equivalent, so randn only matches MATLAB statistically. The parity
# tests replay the values MATLAB drew (see replay_random).

class _RandomState:
    """Module-wide generator state: the MT19937 stream and, while replaying, the recorded MATLAB streams."""

    def __init__(self):
        self.rs = np.random.RandomState(5489)
        self.replay = None


_RANDOM = _RandomState()


def rng(seed):
    """MATLAB rng(seed) for the OSET random functions (ignored while replaying).

    The implementation of the public oset.generic.random.rng (whose help documents it): seed is a
    nonnegative integer below 2**32 or 'default' (= 0, MT19937 seeded with 5489, as MATLAB).
    """
    bad = ValueError(f"rng: the seed must be a nonnegative integer below 2**32 or 'default', not {seed!r}")
    if isinstance(seed, str):
        if seed != "default":
            raise bad
        seed = 0
    else:
        try:
            value = float(np.asarray(seed, dtype=float).item())
        except (TypeError, ValueError):
            raise bad from None
        if not (math.isfinite(value) and value == math.floor(value) and 0 <= value < 2.0 ** 32):
            raise bad
        seed = int(value)
    if _RANDOM.replay is None:
        _RANDOM.rs = np.random.RandomState(5489 if seed == 0 else seed)


def _draw(kind, shape, native):
    """Draw prod(shape) values of the given kind (rand/randn/randi), from the replayed MATLAB
    stream when one is active, otherwise from native(n); filled column-major as MATLAB."""
    n = int(np.prod(shape)) if shape else 1
    if _RANDOM.replay is not None:
        stream, pos = _RANDOM.replay[kind]
        if pos + n > len(stream):
            raise RuntimeError(f"replayed MATLAB {kind} stream exhausted")
        v = np.asarray(stream[pos:pos + n], dtype=float)
        _RANDOM.replay[kind] = (stream, pos + n)
    else:
        v = native(n)
    return float(v[0]) if not shape else v.reshape(shape, order="F")


def rand(*shape):
    """MATLAB rand: rand() is a scalar, rand(m, n) an m x n array (column-major stream)."""
    return _draw("rand", shape, _RANDOM.rs.random_sample)


def randn(*shape):
    """MATLAB-style randn (the stream itself matches MATLAB only when replayed)."""
    return _draw("randn", shape, _RANDOM.rs.standard_normal)


def randi(imax, *shape):
    """MATLAB randi(imax, ...) or randi([imin, imax], ...): integers (as floats).

    Drawn as imin - 1 + ceil(u*(imax - imin + 1)) from the uniform stream u.
    """
    lo, hi = (1, int(imax)) if np.isscalar(imax) or np.size(imax) == 1 else (int(imax[0]), int(imax[1]))
    return _draw("randi", shape, lambda n: lo - 1 + np.ceil(_RANDOM.rs.random_sample(n) * (hi - lo + 1)))


class replay_random:
    """Context manager replaying recorded MATLAB rand/randn/randi values, in draw order.

    Used by the parity tests: inside the block, rand/randn/randi return the values MATLAB
    drew (an error is raised if a stream runs out) and rng() is ignored. On exit, ``left``
    holds the number of unconsumed values per stream, so a test can check that Python drew
    exactly as many values as MATLAB.
    """

    def __init__(self, rand=None, randn=None, randi=None):
        self.streams = {k: (np.ravel(v) if v is not None else np.zeros(0), 0)
                        for k, v in (("rand", rand), ("randn", randn), ("randi", randi))}

    def __enter__(self):
        self.saved = _RANDOM.replay
        _RANDOM.replay = dict(self.streams)
        return self

    def unconsumed(self):
        """Number of values not yet drawn, per non-exhausted stream."""
        return {k: len(s) - p for k, (s, p) in _RANDOM.replay.items() if len(s) != p}

    def __exit__(self, *exc):
        self.left = self.unconsumed()
        _RANDOM.replay = self.saved
        return False


def linspace(d1, d2, n=100):
    """MATLAB linspace(d1, d2, n), including its exact symmetric construction when d1 == -d2."""
    n = int(np.floor(n))
    n1 = n - 1
    if n < 1:
        return np.zeros(0)
    if n == 1:
        return np.array([float(d2)])
    if d1 == -d2 and n > 2:
        y = np.arange(-n1, n1 + 1, 2) * (d2 / n1)
        y[0], y[-1] = d1, d2
        if n1 % 2 == 0:
            y[n1 // 2] = 0.0
        return y
    if d1 == d2:
        return np.full(n, float(d1))
    y = d1 + np.arange(n1 + 1) * (d2 - d1) / n1
    y[0], y[-1] = d1, d2
    return y


def findpeaks(y, *args, **kwargs):
    """MATLAB [pks, locs] = findpeaks(y, Name, Value) for finite data (0-based locs).

    Options (as MATLAB name/value pairs or keywords): MinPeakDistance (samples),
    MinPeakProminence, MinPeakHeight, Threshold.

    Same order of operations as MATLAB: local maxima (first sample of a plateau), height
    and threshold, prominence, then MinPeakDistance (larger peaks first, ties in index
    order), with locations sorted in ascending order. Peaks are strictly above
    MinPeakHeight, and Threshold is the minimum height above both neighbouring samples.
    """
    from scipy.signal import peak_prominences

    opts = {"MinPeakDistance": 0, "MinPeakProminence": 0, "MinPeakHeight": -np.inf, "Threshold": 0}
    opts.update(zip(args[::2], args[1::2]))
    opts.update(kwargs)
    MinPeakDistance, MinPeakProminence = opts["MinPeakDistance"], opts["MinPeakProminence"]
    MinPeakHeight, Threshold = opts["MinPeakHeight"], opts["Threshold"]
    y = np.asarray(y, dtype=float).ravel()
    if len(y) < 3:
        raise ValueError("findpeaks needs at least 3 samples")
    # Local maxima on the run-length compressed signal (one index per flat run), so that a
    # plateau peak is reported at its first sample. The NaN bookends exclude the end points.
    yt = np.r_[np.nan, y, np.nan]  # MATLAB findLocalMaxima: NaN bookends
    fin = ~np.isnan(yt)
    it = np.r_[0, 1 + np.flatnonzero((yt[:-1] != yt[1:]) & (fin[:-1] | fin[1:]))]
    with np.errstate(invalid="ignore"):
        sd = np.sign(np.diff(yt[it]))
        imax = 1 + np.flatnonzero(np.diff(sd) < 0)
    ipk = it[imax] - 1
    ipk = ipk[y[ipk] > MinPeakHeight]
    if Threshold > 0:
        base = np.maximum(y[np.maximum(ipk - 1, 0)], y[np.minimum(ipk + 1, len(y) - 1)])
        ipk = ipk[y[ipk] - base >= Threshold]
    if MinPeakProminence > 0 and ipk.size:
        ipk = ipk[peak_prominences(y, ipk)[0] >= MinPeakProminence]
    # MinPeakDistance: visit peaks from the highest down and suppress every other peak
    # within the distance of a peak that is still kept.
    if MinPeakDistance > 0 and ipk.size:
        order = np.argsort(-y[ipk], kind="stable")
        locs = ipk[order].astype(float)
        eps = np.finfo(float).eps
        delete = np.zeros(len(locs), dtype=bool)
        for i in range(len(locs)):
            if not delete[i]:
                delete |= (locs - (locs[i] - MinPeakDistance) > -eps) & (locs - (locs[i] + MinPeakDistance) < eps)
                delete[i] = False
        ipk = np.sort(ipk[order[~delete]])
    return y[ipk], ipk


def gausswin(L, alpha=2.5):
    """MATLAB gausswin(L, alpha) (Signal Processing Toolbox) as a 1-D array.

    w(n) = exp(-(1/2) (alpha n / (N/2))**2), n = -N/2 .. N/2, N = L - 1, so alpha is
    inversely proportional to the standard deviation (sigma = (L - 1)/(2 alpha)).
    """
    L = int(L)
    if L == 1:
        return np.ones(1)
    N = L - 1
    n = np.arange(N + 1) - N / 2
    return np.exp(-(1 / 2) * (alpha * n / (N / 2)) ** 2)


def movstd(x, k, *args):
    """MATLAB movstd(x, k[, dim][, 'omitnan']) with N-1 normalization and 'shrink' endpoints.

    Same window convention as movmean. A window with a single (non-NaN) sample gives 0,
    as MATLAB; with 'omitnan' a window of only NaNs gives NaN.
    """
    x = np.asarray(x, dtype=float)
    axis, omitnan = _parse_mov_args(x, args)
    kb, kf = _window_bounds(k)
    xm = np.moveaxis(x, axis, -1)
    out = np.zeros_like(xm)
    n = xm.shape[-1]
    for i in range(n):
        w = xm[..., max(i - kb, 0):min(i + kf, n - 1) + 1]
        if omitnan:
            cnt = np.sum(~np.isnan(w), axis=-1)
            with np.errstate(invalid="ignore", divide="ignore"):
                m = np.nansum(w, axis=-1) / cnt
                ss = np.nansum((w - m[..., None]) ** 2, axis=-1)
                v = np.where(cnt > 1, ss / np.maximum(cnt - 1, 1), np.where(cnt == 1, 0.0, np.nan))
        else:
            cnt = w.shape[-1]
            m = np.mean(w, axis=-1)
            v = np.sum((w - m[..., None]) ** 2, axis=-1) / (cnt - 1) if cnt > 1 else np.zeros(m.shape)
        out[..., i] = np.sqrt(v)
    return np.moveaxis(out, -1, axis)


def fillmissing(x, method):
    """MATLAB fillmissing(x, method) for a vector (NaN marks a missing sample).

    Methods: 'linear' (interpolation, and linear extrapolation from the two nearest known
    samples at each end), 'nearest' (ties go to the next sample), 'previous' and 'next'
    (leading or trailing gaps without a source stay NaN). The shape of x is kept; with no
    known sample, or a single one for 'linear', x is returned unchanged.
    """
    x = np.asarray(x, dtype=float)
    shape = x.shape
    v = x.ravel().copy()
    miss = np.isnan(v)
    known = np.flatnonzero(~miss)
    if not miss.any() or known.size == 0:
        return v.reshape(shape)
    idx = np.flatnonzero(miss)
    if method == "linear":
        # Interior gaps: np.interp; end gaps: extend the line through the two outermost known samples.
        if known.size == 1:
            return v.reshape(shape)
        v[idx] = np.interp(idx, known, v[known])
        lo, hi = idx[idx < known[0]], idx[idx > known[-1]]
        if lo.size:
            k0, k1 = known[0], known[1]
            v[lo] = v[k0] + (lo - k0) * (v[k1] - v[k0]) / (k1 - k0)
        if hi.size:
            k0, k1 = known[-2], known[-1]
            v[hi] = v[k1] + (hi - k1) * (v[k1] - v[k0]) / (k1 - k0)
    elif method == "nearest":
        pos = np.searchsorted(known, idx)
        left = known[np.clip(pos - 1, 0, known.size - 1)]
        right = known[np.clip(pos, 0, known.size - 1)]
        use_right = (right - idx) <= (idx - left)
        v[idx] = v[np.where(use_right, right, left)]
    elif method == "previous":
        pos = np.searchsorted(known, idx) - 1
        ok = pos >= 0
        v[idx[ok]] = v[known[pos[ok]]]
    elif method == "next":
        pos = np.searchsorted(known, idx)
        ok = pos < known.size
        v[idx[ok]] = v[known[pos[ok]]]
    else:
        raise ValueError(f"Unsupported fillmissing method {method}")
    return v.reshape(shape)


def pwelch(x, window, noverlap, nfft, fs=None, freq_range="onesided"):
    """MATLAB [pxx, f] = pwelch(x, window, noverlap, nfft, fs[, 'twosided']) for a real vector:
    PSD averaged over fix((N - noverlap) / (L - noverlap)) segments, a symmetric Hamming
    window for an integer window length, no detrending, and segments longer than nfft
    wrapped modulo nfft (MATLAB datawrap). window None (MATLAB []) is MATLAB's default Hamming
    window of fix(N / 4.5) samples (eight segments) and noverlap None half the window; fs None
    gives the PSD per rad/sample (frequencies in rad/sample).

    The one-sided spectrum doubles every bin except DC and, for even nfft, Nyquist.
    """
    from scipy.signal import windows

    x = np.asarray(x, dtype=float).ravel()
    if window is None:
        window = int(np.fix(len(x) / 4.5))
    w = windows.hamming(int(window), sym=True) if np.isscalar(window) else np.asarray(window, dtype=float).ravel()
    L, nfft = len(w), int(nfft)
    noverlap = int(np.fix(0.5 * L)) if noverlap is None else int(noverlap)
    # Average the periodograms of the k overlapping windowed segments.
    k = (len(x) - noverlap) // (L - noverlap)
    P = np.zeros(nfft)
    for i in range(k):
        seg = x[i * (L - noverlap):i * (L - noverlap) + L] * w
        if nfft < L:  # datawrap
            seg = np.pad(seg, (0, -L % nfft)).reshape(-1, nfft).sum(axis=0)
        P += np.abs(np.fft.fft(seg, nfft)) ** 2
    # Normalize by the number of segments and the window energy, per Hz (or per rad/sample).
    scale = 2 * np.pi if fs is None else fs
    P = P / k / (scale * (w @ w))
    if freq_range == "twosided":
        return P, np.arange(nfft) * scale / nfft
    fs = scale
    if nfft % 2:
        pxx = np.concatenate([P[:1], 2 * P[1:(nfft + 1) // 2]])
    else:
        pxx = np.concatenate([P[:1], 2 * P[1:nfft // 2], P[nfft // 2:nfft // 2 + 1]])
    return pxx, np.arange(len(pxx)) * fs / nfft


def _welch_segments(x, w, noverlap, nfft):
    """FFTs (nfft x k) of the windowed Welch segments of a real vector (MATLAB datawrap when
    nfft < len(w))."""
    L = len(w)
    k = (len(x) - noverlap) // (L - noverlap)
    if k < 1:
        raise ValueError("The length of the segments cannot be greater than the length of the input signal.")
    out = np.zeros((nfft, k), dtype=complex)
    for i in range(k):
        seg = x[i * (L - noverlap):i * (L - noverlap) + L] * w
        if nfft < L:
            seg = np.pad(seg, (0, -L % nfft)).reshape(-1, nfft).sum(axis=0)
        out[:, i] = np.fft.fft(seg, nfft)
    return out


def mscohere(x, y, window, noverlap, nfft, fs=None, freq_range="onesided"):
    """MATLAB mscohere(x, y, window, noverlap, nfft, fs[, 'twosided']) for real vectors: Welch
    estimate |Pxy|^2 / (Pxx * Pyy) with an integer window length (symmetric Hamming) or a
    window vector. Returns (Cxy, f); fs None gives f in rad/sample.

    The window and FFT normalizations cancel in the ratio, so only the segment sums
    are formed.
    """
    from scipy.signal import windows

    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    w = windows.hamming(int(window), sym=True) if np.isscalar(window) else np.asarray(window, dtype=float).ravel()
    nfft = int(nfft)
    X = _welch_segments(x, w, int(noverlap), nfft)
    Y = _welch_segments(y, w, int(noverlap), nfft)
    Pxx = np.sum(np.abs(X) ** 2, axis=1)
    Pyy = np.sum(np.abs(Y) ** 2, axis=1)
    Pxy = np.sum(np.conj(X) * Y, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        C = np.abs(Pxy) ** 2 / (Pxx * Pyy)
    scale = 2 * np.pi if fs is None else fs
    if freq_range == "twosided":
        return C, np.arange(nfft) * scale / nfft
    n = nfft // 2 + 1 if nfft % 2 == 0 else (nfft + 1) // 2
    return C[:n], np.arange(n) * scale / nfft


def spectrogram(x, window, noverlap, nfft, fs):
    """MATLAB [s, f, t] = spectrogram(x, window, noverlap, nfft, fs) for a real vector: one-sided
    short-time Fourier transform (no scaling), segment midpoints t in seconds.

    window is an integer length (symmetric Hamming) or a window vector; s has one column
    per segment and nfft//2 + 1 rows (f from 0 up to fs/2, reached for even nfft).
    """
    from scipy.signal import windows

    x = np.asarray(x, dtype=float).ravel()
    w = windows.hamming(int(window), sym=True) if np.isscalar(window) else np.asarray(window, dtype=float).ravel()
    L, nfft, noverlap = len(w), int(nfft), int(noverlap)
    S = _welch_segments(x, w, noverlap, nfft)
    n = nfft // 2 + 1 if nfft % 2 == 0 else (nfft + 1) // 2
    k = S.shape[1]
    t = (L / 2 + np.arange(k) * (L - noverlap)) / fs
    return S[:n], np.arange(n) * fs / nfft, t


def aryule(x, p):
    """MATLAB [a, e] = aryule(x, p) (Signal Processing Toolbox): AR(p) model by the Yule-Walker method.

    Uses the biased autocorrelation of x (no mean removal); a = [1, a_1, ..., a_p] are the
    coefficients of A(z) and e the variance of the driving white noise.

    The Toeplitz normal equations R phi = r are solved directly (equivalent to the
    Levinson-Durbin recursion used by MATLAB), and A(z) = 1 - sum phi_k z^-k.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    r = np.array([np.dot(x[:n - k], x[k:]) for k in range(p + 1)]) / n
    phi = scipy.linalg.solve_toeplitz(r[:p], r[1:p + 1])
    return np.concatenate([[1.0], -phi]), float(r[0] - phi @ r[1:p + 1])


def arburg(x, p):
    """MATLAB arburg(x, p) (Signal Processing Toolbox): AR coefficients by the Burg method.

    Returns (a, e, k): the coefficients [1, a_1, ..., a_p], the final prediction error variance
    and the reflection coefficients.

    At each order m the reflection coefficient minimizes the sum of the forward and
    backward prediction error powers, k_m = -2 <eb, ef> / (|ef|**2 + |eb|**2); the errors
    are then updated by the lattice recursion and the polynomial by the Levinson step
    a <- [a, 0] + k_m [0, flip(a)]. The error variance starts at the signal power and is
    scaled by (1 - k_m**2) at each order.

    References
    ----------
    J. P. Burg, "Maximum entropy spectral analysis," Proc. 37th Meeting of the Society of
    Exploration Geophysicists, Oklahoma City, 1967.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    ef = x.copy()
    eb = x.copy()
    a = np.array([1.0])
    E = float(x @ x) / n
    k = np.zeros(p)
    for m in range(p):
        efp = ef[1:]
        ebp = eb[:-1]
        k[m] = -2.0 * float(ebp @ efp) / (float(efp @ efp) + float(ebp @ ebp))
        ef = efp + k[m] * ebp
        eb = ebp + k[m] * efp
        a = np.concatenate([a, [0.0]]) + k[m] * np.concatenate([[0.0], a[::-1]])
        E = (1 - k[m] * k[m]) * E
    return a, E, k


def filtfilt_sos(sos, g, x):
    """MATLAB filtfilt(sos, g, x) for a vector x: each second-order section is applied forward and
    backward in turn (steady-state initial conditions, odd reflection of 3*order samples), and
    the gain g scales the first section numerator.

    The pad length is 3 times the total order of the cascade (trailing zero coefficients
    of each section not counted), as MATLAB.
    """
    sos = np.atleast_2d(np.asarray(sos, dtype=float)).copy()
    sos[0, :3] = sos[0, :3] * float(np.prod(np.ravel(g)))
    y = np.asarray(x, dtype=float).ravel()
    # Total order of the cascade, for the edge reflection length.
    order = 0
    for s in sos:
        nb = np.max(np.flatnonzero(s[:3])) if np.any(s[:3]) else 0
        na = np.max(np.flatnonzero(s[3:])) if np.any(s[3:]) else 0
        order += max(nb, na)
    nfact = max(1, 3 * order)
    for s in sos:
        b, a = s[:3] / s[3], s[3:] / s[3]
        y = _sig.filtfilt(b, a, y, padtype="odd", padlen=nfact)
    return y


def cplxpair(x, tol=None):
    """MATLAB cplxpair(): complex conjugate pairs adjacent (ordered by increasing real part, the
    negative imaginary part first), then the real values in increasing order.

    Values with |imag| <= tol*max(|x|, 1) are real (default tol = 100*eps). Each value with
    a negative imaginary part is paired with the closest conjugate; an unpaired value is an
    error.
    """
    x = np.asarray(x, dtype=complex).ravel()
    tol = 100 * np.finfo(float).eps if tol is None else tol
    scale = np.maximum(np.abs(x), 1.0)
    is_real = np.abs(x.imag) <= tol * scale
    reals = np.sort(x[is_real].real)
    cpx = x[~is_real]
    neg = cpx[cpx.imag < 0]
    pos = list(cpx[cpx.imag > 0])
    if len(neg) != len(pos):
        raise ValueError("Complex numbers can't be paired.")
    pairs = []
    for zn in neg[np.argsort(neg.real, kind="stable")]:
        j = int(np.argmin([abs(zp - np.conj(zn)) for zp in pos]))
        if abs(pos[j] - np.conj(zn)) > tol * 100 * max(abs(zn), 1.0):
            raise ValueError("Complex numbers can't be paired.")
        pairs += [zn, pos.pop(j)]
    return np.concatenate([np.array(pairs, dtype=complex), reals.astype(complex)])


def leja(x_in):
    """MATLAB leja(): Leja ordering of polynomial roots (numerically better conditioned poly).

    Greedy ordering: start with the root of largest modulus, then repeatedly take the root
    that maximizes its modulus times the product of its distances to the roots already
    chosen. Expanding the
    polynomial in this order limits the growth of rounding errors.

    References
    ----------
    F. Leja, "Sur certaines suites liees aux ensembles plans et leur application a la
    representation conforme," Annales Polonici Mathematici, vol. 4, pp. 8-13, 1957.
    """
    x = np.asarray(x_in, dtype=complex).ravel()
    n = len(x)
    if n < 2:
        return x.copy()
    # Row 0 holds |x|; row l+1 accumulates the distances to the l-th chosen root, and the
    # last row carries the roots themselves through the column swaps.
    a = np.tile(x, (n + 1, 1)).astype(complex)
    a[0, :] = np.abs(a[0, :])
    ind = int(np.argmax(a[0, :n].real))
    if ind != 0:
        a[:, [0, ind]] = a[:, [ind, 0]]
    x_out = np.zeros(n - 1, dtype=complex)
    x_out[0] = a[n - 1, 0]
    a[1, 1:n] = np.abs(a[1, 1:n] - x_out[0])
    for l in range(1, n - 1):
        ind = int(np.argmax(np.prod(a[:l + 1, l:n].real, axis=0))) + l
        if l != ind:
            a[:, [l, ind]] = a[:, [ind, l]]
        x_out[l] = a[n - 1, l]
        a[l + 1, l + 1:n] = np.abs(a[l + 1, l + 1:n] - x_out[l])
    return a[n, :]


def firminphase(b, *args):
    """MATLAB firminphase() (DSP System Toolbox): minimum-phase FIR spectral factor h of a
    symmetric, odd-length, nonnegative zero-phase FIR b (b = conv(h, fliplr(h)) up to a gain).

    firminphase(b), firminphase(b, nz) (nz: number of zeros on the unit circle, double ones
    counted twice) or firminphase(b, zangles, 'angles') (angles of the unit-circle zeros).
    Port of the MathWorks implementation (root finding, unit-circle zero selection, Leja
    ordering, gain correction).

    Method: the zeros of b come in reciprocal pairs (z, 1/z*), and those on the unit
    circle are double. h keeps the zeros inside the unit circle and one of each double
    unit-circle zero, so that h(z) h(1/z) is proportional to b(z); the gain is set so that
    the peak of |H|**2 equals the peak of |B|. Double zeros found by np.roots are split
    numerically; the zeros of b' (simple at those points) are used instead when they are
    the more accurate estimate.
    """
    b = np.asarray(b, dtype=float).ravel()
    _firminphase_check(b)
    r = np.roots(b)
    tol = 1e-15
    if len(args) == 2 and str(args[1]).lower() == "angles":
        ru, nsz = _firminphase_known_zeros(args[0], b, r, tol)
    elif len(args) == 1:
        nsz = args[0] / 2
        ru = _firminphase_unit_circle_zeros(b, r, tol, nsz)[0]
    else:
        ru, _, nsz = _firminphase_unit_circle_zeros(b, r, tol)
    ri = _firminphase_inside_zeros(r, nsz)
    rm = np.concatenate([np.asarray(ru, dtype=complex).ravel(), ri])
    h = np.real(np.poly(leja(rm))) if rm.size else np.array([1.0])
    desired = np.sqrt(np.max(np.abs(_sig.freqz(b, 1, worN=512)[1])))
    actual = np.max(np.abs(_sig.freqz(h, 1, worN=512)[1]))
    return h * (desired / actual)


def _firminphase_check(b):
    """Reject b unless its zero-phase response is nonnegative and b is symmetric of odd length."""
    w, H = _sig.freqz(b, 1, worN=512)
    zero_phase = np.real(H * np.exp(1j * w * (len(b) - 1) / 2))
    if np.min(zero_phase) < -1e-3:
        raise ValueError("The zero-phase response of the filter must be nonnegative.")
    if not np.allclose(b, b[::-1], rtol=0, atol=1e-12 * max(1.0, np.max(np.abs(b)))) or len(b) % 2 == 0:
        raise ValueError("The filter must be symmetric and of odd length.")


def _firminphase_unit_circle_zeros(b, r, tol, nsz=None):
    """Unit-circle zeros of b, one per double zero (MathWorks firminphase findunitcirclezeros).

    The tolerance on ||z| - 1| starts at tol and grows tenfold until the roots of b near the
    circle (counted twice) and those of b' (counted once) are consistent, or agree with the
    given number nsz. Returns (zeros, final tolerance, number of single zeros).
    """
    rd = np.roots(np.polyder(b))
    derivflag = False
    flag = True
    ru = np.zeros(0, dtype=complex)
    rdu = np.zeros(0, dtype=complex)
    given = nsz is not None
    while tol < 1e-3 and flag:
        ru = r[np.abs(np.abs(r) - 1) < tol]
        rdu = rd[np.abs(np.abs(rd) - 1) < tol]
        if given:
            if len(rdu) >= nsz:
                rdu = rdu[:int(nsz)]
                flag = False
                derivflag = True
            elif len(ru) % 2 == 0 and len(ru) / 2 == nsz:
                flag = False
            else:
                tol *= 10
        elif len(ru) % 2 == 0 and len(rdu) == len(ru) / 2 and len(ru) > 0:
            flag = False
            nsz = len(rdu)
            if np.max(np.abs(np.polyval(b, ru))) > np.max(np.abs(np.polyval(b, rdu))):
                derivflag = True
        else:
            tol *= 10
    if tol >= 1e-3 and not given:
        nsz = len(ru) / 2
    if len(ru):
        ru = rdu if derivflag else _firminphase_single_zeros(ru, nsz)
        if tol < 1e-3:
            ru = np.exp(1j * np.angle(ru))  # exactly on the unit circle
    else:
        nsz = 0
    return ru, tol, nsz


def _firminphase_known_zeros(zangles, b, r, tol):
    """Unit-circle zeros given by their angles (conjugate pairs for non-real angles); the
    numerically found zeros are used instead when they fit b better."""
    zangles = np.asarray(zangles, dtype=float).ravel()
    eps = np.finfo(float).eps
    k = np.sin(zangles) > eps
    ru = np.concatenate([np.cos(zangles[k]) + 1j * np.sin(zangles[k]),
                         np.cos(zangles[k]) - 1j * np.sin(zangles[k]),
                         np.cos(zangles[np.sin(zangles) <= eps]).astype(complex)])
    nsz = len(ru)
    ruc = _firminphase_unit_circle_zeros(b, r, tol, nsz)[0]
    if np.max(np.abs(np.polyval(b, ru))) > np.max(np.abs(np.polyval(b, ruc))):
        ru = ruc
    return ru, nsz


def _firminphase_single_zeros(ru, nsz):
    """One zero from each double unit-circle zero: sort the upper-half-plane roots by angle,
    keep the closer to the unit circle of each adjacent pair, and add the conjugates and the
    real zero (if any). The count must equal nsz."""
    if len(ru) == 0:
        return np.zeros(0, dtype=complex)
    upper = ru[np.imag(ru) >= 0]
    k = np.argsort(np.angle(upper), kind="stable")
    rutemp, rutemp2 = upper[k[0::2]], upper[k[1::2]]
    rureal = rutemp[-1:] if len(k) % 2 else np.zeros(0, dtype=complex)
    rus = np.array([rutemp[n] if abs(1 - abs(rutemp[n])) < abs(1 - abs(rutemp2[n])) else rutemp2[n]
                    for n in range(len(k) // 2)], dtype=complex)
    rusc = rus[np.imag(rus) != 0]
    rus = np.concatenate([rus, np.conj(rusc), rureal])
    if len(rus) != nsz:
        raise ValueError("The transition width is too large for the filter order "
                         "(MATLAB: dsp:firminphase:InvalidDimensions); reduce the filter order.")
    return rus


def _firminphase_inside_zeros(r, nsz):
    """The len(r)/2 - nsz roots of smallest modulus: the zeros strictly inside the unit circle."""
    k = np.argsort(np.abs(r), kind="stable")
    return r[k][:int(len(r) / 2 - nsz)]


def empty(v):
    """MATLAB isempty for optional arguments: None or a size-0 array ([] in MATLAB)."""
    return v is None or (not isinstance(v, str) and np.size(v) == 0)
