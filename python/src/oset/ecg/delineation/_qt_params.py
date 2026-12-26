"""
Shared implementation of qt_params_gaus_fit and qt_params_gaus_fit_cl (MATLAB:
matlab/tools/ecg/delineation/private/qt_params_gaus_fit_engine.m).

For every beat and channel, sums of Gaussian kernels are fitted (gaus_fit) to a segment of
interest before the R-peak (Q wave) and one after it (T wave); the wave boundaries are the
kernel center -/+ beta times the kernel width, and the QT interval is the T-wave offset minus
the Q-wave onset. The two public functions differ only in the corrected_levels flag (see
qt_params_engine).

MATLAB's lsqnonlin (trust-region-reflective) is replaced by scipy.optimize.least_squares
('trf') in gaus_fit: both converge to the same least-squares solution, within the solver
tolerances, on well-conditioned segments. Unbounded fits of segments that one kernel does not
describe (biphasic or flat waves, a Q segment that includes the R upstroke) are ill-posed and
can converge to different solutions in the two languages.

Revision History:
    2021: First release (MATLAB qtParamsGausFit and qtParamsGausFit_cl)
    2026: Python port, common engine of the two implementations
    2026 (v5.1.0): rpeaks_are_indexes, for the functions that detect the R-peaks themselves: a single detected
        R-peak is an R-peak (it was read as a heart rate and the detector was run again) and no detected R-peak
        gives empty outputs (it raised); the default bounds are computed only when p0 is given

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port

Reference:
    Fattahi, Davood, and Reza Sameni. "Cramer-Rao Lower Bounds of Model-Based
    Electrocardiogram Parameter Estimation." IEEE Transactions on Signal Processing 70
    (2022): 3181-3192.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling.gaus_fit import gaus_fit
from oset.ecg.peak_detection.peak_det_amp_threshold import peak_det_amp_threshold

PARAMETERS_DOC = """
    Parameters
    ----------
    ecg : array_like
        ECG, channels x samples (a vector is a single channel; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    rpeaks : array_like or float, optional
        R-peak sample indexes (0-based), or a binary vector of the record length with ones at
        the R-peaks, or a scalar: the average heart rate (Hz) of the internal R-peak detector
        (peak_det_amp_threshold on the channel average). Default: R-peaks detected with a heart
        rate of 70/60 Hz. A single value is always the heart rate: give a single R-peak as a binary
        vector.
    p0 : dict, optional
        Initial kernel parameters, with keys 'q' and 't' (Q and T segments). Each is a 3G x C
        array (G kernels, C channels; a single column or a vector is used for every channel)
        with columns [a1, b1, c1, a2, b2, c2, ...]: amplitudes (units of ecg), widths (s) and
        centers (s, relative to the R-peak). Default (None or missing key): one kernel per segment,
        initialized at the segment extremum with width 0.02 s (Q) or 0.05 s (T).
    soi : dict, optional
        Segments of interest (s, relative to the R-peak): 'q' = [q_start, q_end] and 't' =
        [t_start, t_end], or N x 2 arrays with one row per beat. NaN rows skip the beat.
        Default: q = [-0.05, -0.015], t = [0.1, 0.5].
    lb, ub : dict, optional
        Lower and upper bounds of the kernel parameters, same layout and units as p0. Default:
        amplitude unbounded, width >= 0.001 s, center inside the segments of interest. With
        the automatic initialization the default bounds are empty: the fits are unbounded.
    beta : float or dict, optional
        Wave boundary factor (wave onset/offset = kernel center -/+ beta * kernel width), a
        scalar or a dict with keys 'q' and 't'. Default: 3.
    pr_mu, pr_cov : dict, optional
        Bayesian (maximum a posteriori) fit: prior mean (keys 'q', 't'; 3G or 3G x C; units of
        p0) and prior covariance (keys 'q', 't'; 3G x 3G or 3G x 3G x C; squared units of p0) of
        the kernel parameters. Default:
        maximum likelihood (least-squares) fit.
    var_noise : float, optional
        Variance of the additive noise (Bayesian fit; (units of ecg)^2).

    Returns
    -------
    gauss_params : dict
        'q', 't': fitted kernel parameters (units of p0), 3G x N (x C with several channels); NaN for the
        beats whose segment falls outside the record.
    rpeaks : ndarray
        R-peak sample indexes (0-based).
    soi : dict
        Segments of interest, N x 2 arrays ('q', 't').
    wave_params : dict
        'q', 't': wave onsets (row 0) and offsets (row 1), s relative to the R-peak, 2 x N
        (x C).
    qt_int : ndarray
        QT interval (s), T-wave offset - Q-wave onset: N (N x C with several channels).

    Notes
    -----
    The MATLAB version also accepts the lsqnonlin options (a structure) as its last input.

    Unbounded automatic fits (kept as in the original):
    with the automatic initialization (p0 None) and no lb, ub, the fits are unbounded. Give p0
    (the default bounds then apply: width >= 0.001 s, centers inside the segments of interest)
    or lb and ub to bound them. Consequences:
    - Negative widths: the model depends on a width b only through b^2, so a fitted width can be
      negative; the onset and offset of that wave (c -/+ beta*b) are then swapped (Q onset = c -
      beta*b, T offset = c + beta*b) and the QT is shortened. About one beat-lead in three is
      affected (32.6% of the QTDB fits; 33.5% of LUDB: 29.3% of the Q and 5.7% of the T
      kernels), and nothing flags them. Taking |b| afterward was measured to make the QT worse
      (LUDB QT error 53.8 -> 60.2 ms, bias +38 -> +51 ms), so the sign is left as fitted.
    - The QTs are not range-checked: they can be negative or longer than 0.7 s (Python, maximum
      likelihood: 479 negative and 720 over 0.7 s of 6230 QTDB QTs; 1831 and 2019 of 19069 on
      LUDB). Callers should screen them; only qt_estimator_sum_of_gaussians does (shortest_qt,
      widest_qt).
    - Bounds do not make the fits better on real data: with the bounds above, the median signed
      QT error grows from +19.6 to +31.4 ms on QTDB and from +38.0 to +54.5 ms on LUDB, and the
      median absolute error on the same LUDB beats from 52.9 to 60.3 ms (Python, maximum
      likelihood, QTs outside 0.2-0.6 s excluded).
    - MATLAB (lsqnonlin) and Python (scipy.optimize.least_squares) can converge to different
      solutions of an unbounded fit (about 40% of the QTs within 0.5 ms of each other, against
      about 50% with the bounds).
"""


def _per_beat(v, nb):
    """A segment given as a vector is repeated for every beat (nb x 2)."""
    v = np.asarray(v, dtype=float)
    return np.ones((nb, 1)) * v.ravel()[None, :] if v.ndim == 1 or 1 in v.shape else v


def _columns(v):
    """None for an empty parameter, else a 2-D array (one column per channel)."""
    if v is None or np.size(v) == 0:
        return None
    v = np.asarray(v, dtype=float)
    return v.reshape(-1, 1) if v.ndim == 1 or v.shape[0] == 1 else v  # MATLAB: a row is one column


def _column(m, j):
    """Column j of a per-channel parameter matrix; a single column is shared by all channels."""
    return None if m is None else m[:, min(j, m.shape[1] - 1)]


def _default_bound(p0, amplitude, width, center):
    """Bounds of the kernels of p0 (rows amplitude, width, center, repeated per kernel).

    None (unbounded) under the automatic initialization, as the empty MATLAB bounds.
    """
    if p0 is None:
        return None
    b = np.zeros(p0.shape)
    b[0::3], b[1::3], b[2::3] = amplitude, width, center
    return b


def _limit(idx, n):
    """MATLAB limit_indexes: from the first index > 0 to the last index <= n (1-based)."""
    first, last = np.flatnonzero(idx > 0), np.flatnonzero(idx <= n)
    if len(first) == 0 or len(last) == 0:
        return idx[:0]
    return idx[first[0]:last[-1] + 1]


def _struct(d):
    """A dict of per-wave values; None or an empty array (MATLAB []) is an empty dict."""
    return d if isinstance(d, dict) else {}


def _mean(v):
    """Mean of v; NaN for an empty window (MATLAB mean([]))."""
    return np.mean(v) if len(v) else np.nan


def qt_params_engine(corrected_levels, ecg, fs, rpeaks=None, p0=None, soi=None, lb=None, ub=None,
                     beta=None, pr_mu=None, pr_cov=None, var_noise=None, rpeaks_are_indexes=False):
    """Gaussian fits of the Q and T segments of every beat (see qt_params_gaus_fit_cl).

    corrected_levels is True for qt_params_gaus_fit_cl: the isoelectric level (mean of the
    40 ms before the Q segment) is subtracted from the Q segment and the ST level (mean of
    40-100 ms after the R-peak) from the T segment before fitting, the Q-wave initial point
    is searched within the record, and both wave boundaries use the first kernel. False is
    qt_params_gaus_fit: raw segments, wave offsets from the last kernel. The other inputs and
    the outputs are those of the public functions; internal indexes are 1-based (as in
    MATLAB) and converted to 0-based on return.

    rpeaks_are_indexes (default False): True when the caller detected the R-peaks itself, so that rpeaks holds
    R-peak indexes (or a binary vector) whatever its size: one value is one R-peak, not a heart rate, and an empty
    set is a record without beats (empty outputs; the detector is not run again).
    """
    # One row per channel; a vector (any orientation) is a single channel
    x = np.asarray(ecg, dtype=float)
    x = x.reshape(1, -1) if x.ndim == 1 or 1 in x.shape else x
    num_ch, n = x.shape

    # R-peaks (1-based sample numbers, as in MATLAB)
    hr = 70 / 60
    r = None
    if rpeaks_are_indexes:  # the caller's own detection: indexes whatever their number (none: no beat)
        r = np.zeros(0, dtype=int) if rpeaks is None else np.asarray(rpeaks).ravel()
        r = np.flatnonzero(r) + 1 if len(r) == n else r.astype(int) + 1
    elif rpeaks is not None and np.size(rpeaks) == 1:  # MATLAB isscalar: the heart rate (Hz)
        hr = float(np.ravel(rpeaks)[0])
    elif rpeaks is not None and np.size(rpeaks) > 0:
        r = np.asarray(rpeaks).ravel()
        r = np.flatnonzero(r) + 1 if len(r) == n else r.astype(int) + 1
    if r is None:
        r = peak_det_amp_threshold(np.mean(x, axis=0), hr / fs, 0.6, 2, "MEDIAN")[1] + 1
    nb = len(r)

    # Initial values: None means automatic initialization from the segment extremum
    p0 = _struct(p0)
    p0 = {k: _columns(p0.get(k)) for k in ("q", "t")}
    # Segments of interest (s, relative to the R-peak), one row per beat
    soi = dict(_struct(soi))
    soi.setdefault("q", None)
    soi.setdefault("t", None)
    defaults = {"q": [-0.05, -0.015], "t": [0.1, 0.5]}
    soi = {k: _per_beat(defaults[k] if soi[k] is None or np.size(soi[k]) == 0 else soi[k], nb)
           for k in ("q", "t")}
    # Bounds: width >= 1 ms and the kernel centers inside the segments of all beats
    # (computed only when p0 is given: the automatic initialization is unbounded, and a record without beats has
    # no segment to take the centers from)
    lb, ub = _struct(lb), _struct(ub)
    lb = {k: _columns(lb.get(k)) if _columns(lb.get(k)) is not None
          else None if p0[k] is None or nb == 0
          else _default_bound(p0[k], -np.inf, 0.001, np.nanmin(soi[k][:, 0])) for k in ("q", "t")}
    ub = {k: _columns(ub.get(k)) if _columns(ub.get(k)) is not None
          else None if p0[k] is None or nb == 0
          else _default_bound(p0[k], np.inf, np.inf, np.nanmax(soi[k][:, 1])) for k in ("q", "t")}
    # Wave boundary factor (scalar or per wave; default 3 kernel widths)
    if not isinstance(beta, dict):
        beta = {"q": beta, "t": beta}
    beta = {k: 3.0 if beta.get(k) is None or np.size(beta.get(k)) == 0 else float(beta[k]) for k in ("q", "t")}
    # A prior mean selects the Bayesian (MAP) fit
    bayesian = pr_mu is not None
    if bayesian:
        pr_mu = {k: _columns(pr_mu[k]) for k in ("q", "t")}
        pr_cov = {k: np.asarray(pr_cov[k], dtype=float) for k in ("q", "t")}

    def fit(k, seg, p0_, wave, j):
        """gaus_fit of one segment with the bounds (and prior) of channel j."""
        args = [k, seg, p0_, _column(lb[wave], j), _column(ub[wave], j)]
        if bayesian:
            c = pr_cov[wave]
            args += [_column(pr_mu[wave], j), c if c.ndim == 2 else c[:, :, min(j, c.shape[2] - 1)], var_noise]
        return gaus_fit(*args)

    # Fit beat by beat and channel by channel; beats whose segment leaves the record stay NaN
    rows = {w: 3 if p0[w] is None else p0[w].shape[0] for w in ("q", "t")}
    params = {w: np.full((rows[w], nb, num_ch), np.nan) for w in ("q", "t")}
    for i in range(nb):
        ri = r[i]
        q_on, q_off = np.floor(soi["q"][i, 0] * fs), np.ceil(soi["q"][i, 1] * fs)
        t_on, t_off = np.floor(soi["t"][i, 0] * fs), np.ceil(soi["t"][i, 1] * fs)
        # Q segment (must start inside the record)
        if ri + q_on >= 1:
            k = np.arange(int(q_on), int(q_off) + 1)
            for j in range(num_ch):
                xj = x[j]
                if p0["q"] is None:  # one kernel at the segment minimum, width 20 ms
                    w = xj[(_limit(ri + k, n) if corrected_levels else ri + k) - 1]
                    qpi = int(np.argmin(w)) + 1
                    p0q = [w[qpi - 1], 0.02, soi["q"][i, 0] + qpi / fs]
                else:
                    p0q = _column(p0["q"], j)
                level = 0.0
                if corrected_levels:  # isoelectric level before the Q segment
                    level = _mean(xj[_limit(ri + np.arange(int(q_on) - int(np.floor(0.04 * fs)), int(q_on) + 1), n) - 1])
                params["q"][:, i, j] = fit(k / fs, xj[ri + k - 1] - level, p0q, "q", j)
        # T segment (must end inside the record)
        if ri + t_off <= n:
            k = np.arange(int(t_on), int(t_off) + 1)
            for j in range(num_ch):
                xj = x[j]
                if p0["t"] is None:  # one kernel at the dominant extremum (upright or inverted T), width 50 ms
                    w = xj[ri + k - 1]
                    tpi = int(np.argmax(w) if abs(np.max(w)) > abs(np.min(w)) else np.argmin(w)) + 1
                    p0t = [w[tpi - 1], 0.05, soi["t"][i, 0] + tpi / fs]
                else:
                    p0t = _column(p0["t"], j)
                level = 0.0
                if corrected_levels:  # ST level
                    level = np.mean(xj[ri + np.arange(int(np.floor(0.04 * fs)), int(np.floor(0.1 * fs)) + 1) - 1])
                params["t"][:, i, j] = fit(k / fs, xj[ri + k - 1] - level, p0t, "t", j)

    # Wave boundaries: kernel center -/+ beta * kernel width (rows: amplitude, width, center per kernel)
    lq = 2 if corrected_levels else rows["q"] - 1
    lt = 2 if corrected_levels else rows["t"] - 1
    q, t = params["q"], params["t"]
    q_onset = q[2] - beta["q"] * q[1]
    t_offset = t[lt] + beta["t"] * t[lt - 1]
    wave = {"q": np.stack([q_onset, q[lq] + beta["q"] * q[lq - 1]]),
            "t": np.stack([t[2] - beta["t"] * t[1], t_offset])}
    qt = t_offset - q_onset
    # A single channel drops the channel axis
    if num_ch == 1:
        params = {w: v[:, :, 0] for w, v in params.items()}
        wave = {w: v[:, :, 0] for w, v in wave.items()}
        qt = qt[:, 0]
    return params, r - 1, soi, wave, qt
