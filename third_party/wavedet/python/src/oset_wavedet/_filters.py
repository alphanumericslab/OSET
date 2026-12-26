"""
_filters - Quadratic-spline wavelet filter bank of wavedet (private): port of qspfilt5.m and wavt5.m, with
MATLAB's interp (Signal Processing Toolbox) ported so that the filters at 200, 360, 500 and 1000 Hz
are the same numbers as MATLAB's.

Method (Martinez et al. 2004, secs. II-A to II-C): the prototype wavelet is the derivative of a smoothing function (a
quadratic spline), so the WT at scale 2^k is proportional to the derivative of the ECG smoothed at that scale.
The transform is computed without decimation (algorithme a trous): scale k is the cascade of the lowpass H
upsampled by 1, 2, ..., 2^(k-2) and the highpass G upsampled by 2^(k-1), H = [1 3 3 1]/8 and G = 2[1 -1]. The
design rate is 250 Hz; qspfilt5.m adapts the filters to 200, 360, 500 and 1000 Hz by interpolation, and ecg-kit
stores designed cascades for other rates ('mat'). Each scale is an FIR filter, and the WT is the causal filter
output, so scale k is delayed by (len(q_k) - 1)/2 samples (compensated by the caller).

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

License:
    GPL-2.0 (the license of ecg-kit; full text in the LICENSE file of the oset-wavedet package,
    third_party/wavedet/LICENSE).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.signal import firls, lfilter

# The filters ported exactly from qspfilt5.m (sampling rates the original designs by interpolation).
QSPFILT5_RATES = (200, 250, 360, 500, 1000)
#: Hz: the sampling rate of the prototype filter bank (qspfilt5.m designs its filters at 250 Hz)
PROTOTYPE_FS_HZ = 250.0


def _interp(x, r, n, alpha=0.5):
    """MATLAB interp(x, r, n, alpha) for a column vector (toolbox/signal/signal/interp.m).

    Upsampling of x by the integer factor r: zeros inserted between the samples, then a symmetric FIR lowpass
    of 2*r*n + 1 taps designed by least squares (firls) with band edge alpha (fraction of the input Nyquist
    band). The ends are filtered with an odd-symmetric extension of x, as interp.m, so that the output has
    r*len(x) samples with no start-up transient. Returns the interpolated vector; ValueError if x is shorter
    than 2*n + 1 samples.
    """
    x = np.asarray(x, dtype=float).ravel()
    lx = x.size
    if 2 * n + 1 > lx:
        raise ValueError("interp: the signal is shorter than 2*n+1 samples")
    # designInterpFilt: gain r on the passband [0, alpha/(2r)] (in cycles per output sample); for alpha < 1, zero
    # gain on bands of width alpha/r around each image k/r, the gaps between them left free (don't-care bands).
    if alpha == 1:
        m = [r, r, 0, 0]
        f = [0, 1 / (2 * r), 1 / (2 * r), 0.5]
    else:
        nband = int(np.floor(0.5 * r))  # images k/r below the Nyquist frequency
        m = [r, r] + [0] * (2 * nband)
        a2r = alpha / 2 / r
        f = np.zeros(2 * nband + 2)
        f[1] = a2r
        k = 0
        for i in range(2, 2 * nband + 2, 2):
            k += 1
            f[i] = k / r - a2r
            f[i + 1] = k / r + a2r
        f[-1] = min(f[-1], 0.5)  # last band edge at most Nyquist
    # firls takes band edges in units of the Nyquist rate (MATLAB's convention), hence 2*f with fs=2.
    b = firls(2 * r * n + 1, 2 * np.asarray(f, dtype=float), np.asarray(m, dtype=float), fs=2)
    # Zero-stuffed input; the filter state is first loaded with the odd extension 2*x(1) - x(2n+1:-1:2) of the
    # start, then the output is shifted by the filter delay r*n.
    rl, rn = r * lx, r * n
    y = np.zeros(rl)
    y[::r] = x
    od = np.zeros(2 * rn)
    od[::r] = 2 * x[0] - x[2 * n:0:-1]
    _, zi = lfilter(b, 1, od, zi=np.zeros(b.size - 1))
    y, zf = lfilter(b, 1, y, zi=zi)
    y[: (lx - n) * r] = y[rn:rl].copy()
    # The last r*n output samples: the filter continued over the odd extension 2*x(end) - x(end-1:-1:end-2n).
    od = np.zeros(2 * rn)
    od[::r] = 2 * x[-1] - x[lx - 2: lx - 2 * n - 2 if lx - 2 * n - 2 >= 0 else None: -1]  # None: down to x[0]
    od, _ = lfilter(b, 1, od, zi=zf)
    y[rl - rn:] = od[:rn]
    return y


def _prototype_250():
    """q1..q5 at 250 Hz (qspfilt5.m:17-40): Q_k(w) = H(w)H(2w)...G(2^(k-1)w).

    The equivalent FIR filters of the a trous cascade for the scales 2^1..2^5 (Martinez et al. 2004, sec. II-A,
    eqs. (4) and (7)), with the trailing zeros removed. Returns a list of five 1-D arrays.
    """
    # Lowpass H and highpass G of the quadratic spline wavelet (qspfilt5.m taps).
    h = 0.125 * np.array([1.0, 3, 3, 1])
    g = 2 * np.array([1.0, -1])

    # Upsampling by m: m - 1 zeros after each tap (the "holes" of the a trous algorithm).
    def up(v, m):
        return np.kron(v, np.r_[1.0, np.zeros(m - 1)])

    q1 = g
    q2 = np.convolve(h, up(g, 2))
    # Scale k: H upsampled by 1, 2, ..., 2^(k-2), then G upsampled by 2^(k-1).
    q3 = np.convolve(np.convolve(h, up(h, 2)), up(g, 4))
    q4 = np.convolve(np.convolve(np.convolve(h, up(h, 2)), up(h, 4)), up(g, 8))
    q5 = np.convolve(np.convolve(np.convolve(np.convolve(h, up(h, 2)), up(h, 4)), up(h, 8)), up(g, 16))
    # The upsampled G ends in zeros; they are cut so that the length sets the delay (len - 1)/2.
    out = []
    for q in (q1, q2, q3, q4, q5):
        last = np.nonzero(q)[0].max()
        out.append(q[: last + 1].copy())
    return out


def _qspfilt5(fs):
    """qspfilt5.m: the filters for fs in QSPFILT5_RATES (exact port, including the 1-based slices).

    The 250 Hz filters interpolated to fs with MATLAB's interp: by 2 (500 Hz) or 4 (1000 Hz); by 4 and then
    every 5th tap (200 Hz = 250*4/5); by 6/5 twice (360 Hz = 250*(6/5)^2). The interpolation factors, filter
    orders, band edges, the 200 Hz scale-1 filter and the tap offsets of the decimations are those of qspfilt5.m.
    Returns a list of five 1-D arrays; ValueError for another fs.
    """
    q = _prototype_250()
    if fs == 250:
        return q

    # Each filter is padded with a zero at both ends before the interpolation (qspfilt5.m).
    def ip(v, r, n, a=0.5):
        return _interp(np.r_[0.0, v, 0.0], r, n, a)

    # Interpolation by 2 or 4; interp's half-length n per scale as qspfilt5.m.
    if fs in (500, 1000):
        r = 2 if fs == 500 else 4
        ns = (1, 3, 7, 7, 7)
        return [ip(v, r, n)[1:-r] for v, n in zip(q, ns)]          # q(2:end-r)
    # 200 Hz: interpolation by 4 (band edge 0.4), then every 5th tap; scale 1 is set directly in qspfilt5.m.
    if fs == 200:
        q2 = ip(q[1], 4, 3, 0.4)[1:-4][3::5]                        # q2(4:5:end)
        q3 = ip(q[2], 4, 7, 0.4)[1:-4][4::5]                        # q3(5:5:end)
        q4 = ip(q[3], 4, 7, 0.4)[1:-4][1::5]                        # q4(2:5:end)
        q5 = ip(q[4], 4, 7, 0.4)[1:-4][1::5]                        # q5(2:5:end)
        q1 = 1.1 * np.array([5 / 4, -5 / 4])  # scale-1 gain set by hand in qspfilt5.m:71 (1.1, unexplained there)
        return [q1, q2, q3, q4, q5]
    # 360 Hz: twice interpolation by 6 and decimation by 5 (250 * 6/5 * 6/5 = 360), with per-scale tap offsets.
    if fs == 360:
        ns = (1, 3, 7, 7, 7)
        q = [ip(v, 6, n)[1:-6] for v, n in zip(q, ns)]
        q = [v[s::5] for v, s in zip(q, (3, 0, 4, 2, 2))]           # (4|1|5|3|3):5:end
        q = [ip(v, 6, n)[1:-6] for v, n in zip(q, ns)]
        q = [v[s::5] for v, s in zip(q, (1, 4, 3, 3, 3))]           # (2|5|4|4|4):5:end
        return q
    raise ValueError(f"qspfilt5 has no filters for fs = {fs:g} Hz")


def _general(fs):
    """Filters for a sampling rate qspfilt5 does not cover and ecg-kit has no cached bank for.

    The original designs these online with qs_filter_design.m (an equiripple differentiator iterated with
    fdesign/firpm plus a least-squares compensator: DSP System Toolbox objects with no exact SciPy counterpart).
    Here the 250 Hz prototype impulse responses are band-limited (sinc) resampled to fs on a grid centered on
    their center of antisymmetry, which is what qspfilt5's interp does for 360/500/1000 Hz (correlation with
    those filters >= 0.9999 at scales 2-5 and 0.97 at scale 1). Below 250 Hz the sinc is narrowed to the new
    Nyquist band. The gain is irrelevant: every wavedet threshold is relative to the WT itself.
    """
    # beta < 1 narrows the interpolating sinc to the new Nyquist band when fs < 250 Hz (anti-aliasing).
    beta = min(1.0, fs / PROTOTYPE_FS_HZ)
    out = []
    for v in _prototype_250():
        # Center of antisymmetry of the prototype (in 250 Hz samples) and half-length of the new filter (fs samples).
        L = v.size
        c = (L - 1) / 2.0
        m = max(1, int(np.floor((L + 1) / 2.0 * fs / PROTOTYPE_FS_HZ)))  # at least 3 taps (a differentiator)
        # New taps at times t (in 250 Hz samples), symmetric about c; each the sinc interpolation of the prototype.
        t = c + np.arange(-m, m + 1) * PROTOTYPE_FS_HZ / fs
        h = (v[None, :] * beta * np.sinc(beta * (t[:, None] - np.arange(L)[None, :]))).sum(axis=1)
        out.append(h)
    return out


@lru_cache(maxsize=32)
def _filters_cached(fs, general):
    """The five filters at fs, memoised: qspfilt5 when fs is one of its rates (and general is False), else the
    general design. Returns a tuple of 1-D arrays (the caller copies them)."""
    # A rate counts as a qspfilt5 rate only when it is that integer to rounding error.
    fs_i = int(np.round(fs))
    if not general and abs(fs - fs_i) < 1e-9 and fs_i in QSPFILT5_RATES:
        return tuple(_qspfilt5(fs_i))
    return tuple(_general(fs))


def wavelet_filters(fs, general=False):
    """q1..q5 (list of 1-D arrays) of the quadratic-spline WT at fs: qspfilt5.m at its rates, else (or if
    general) the band-limited resampling of the 250 Hz bank."""
    return [v.copy() for v in _filters_cached(float(fs), bool(general))]


def wavt5(x, q):
    """wavt5.m: the five scales by causal FIR filtering (columns = scales 1..5).

    x: the signal; q: the five filters (wavelet_filters). Returns an array (len(x), 5); column k is delayed by
    (len(q[k]) - 1)/2 samples and its first len(q[k]) - 1 rows are the filter transient.
    """
    x = np.asarray(x, dtype=float).ravel()
    return np.column_stack([lfilter(qk, 1.0, x) for qk in q])


# ecg-kit's cached filter banks (wt_filters_5 scales_<fs> Hz.mat), used by wavedet_3D.m:994-1027.

QS_MAT_RATES = (100, 125, 128, 180, 250, 256, 257, 333, 360, 500, 1000)


@lru_cache(maxsize=1)
def _mat_table():
    """The cached ecg-kit banks, read once from _qs_filters_mat.json: {fs: [(numerator, grpdelay), ...]}."""
    import json
    from pathlib import Path
    with open(Path(__file__).with_name("_qs_filters_mat.json")) as fh:
        d = json.load(fh)
    return {int(k): [(np.asarray(e["b"], float).ravel(), np.atleast_1d(np.asarray(e["gd"], float)))
                     for e in v] for k, v in d.items()}


def qs_mat_filters(fs):
    """The five cascaded filters of 'wt_filters_5 scales_<fs> Hz.mat' as (numerator, grpdelay) pairs.

    fs is rounded to an integer Hz; KeyError for a rate not in QS_MAT_RATES. grpdelay holds the group delay
    (samples) of each stage of the cascade.
    """
    return _mat_table()[int(np.round(fs))]


def qs_wt(x, filters, fix_delay=False):
    """common/qs_wt.m: WT with the cached filter banks, delay-compensated, same length as x.

    qs_wt.m:104 drops 2*delay + cant_casc output samples: with two cascaded stages the total delay is `delay` but
    the cascade has 2*delay + 1 taps, so the WT comes out one sample EARLY (fix_delay, param fix_qs_wt_delay:
    drop 2*delay + 1 samples, so that row j is the WT centered at sample j).
    """
    x = np.asarray(x, dtype=float).ravel()
    n = x.size
    wt = np.zeros((n, len(filters)))
    for ii, (b, gd) in enumerate(filters):
        # Total delay of the cascade (rounded to a sample) and its number of stages.
        delay = int(np.floor(np.sum(gd) + 0.5))  # round half up (gd >= 0)
        ncasc = gd.size
        flen = 2 * delay + (1 if fix_delay else ncasc)
        # Causal output shifted back by the delay; the first and last `delay` rows are zero (no full window).
        aux = lfilter(b, 1.0, x)
        col = np.r_[np.zeros(delay), aux[flen - 1:], np.zeros(delay + 1)]
        wt[:, ii] = col[:n] if col.size >= n else np.r_[col, np.zeros(n - col.size)]
    return wt
