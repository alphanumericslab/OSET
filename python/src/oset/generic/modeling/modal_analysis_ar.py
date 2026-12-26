"""
modal_analysis_ar - Damped oscillatory modes of a signal, from autoregressive models in a
sliding window.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np

from oset._compat import arburg, rand


def _fit(seg, p, method):
    """AR coefficients a of seg[k] = sum_i a[i] seg[k-1-i] + e[k], and the residual standard deviation."""
    # Linear prediction from the p previous samples
    lagged = np.column_stack([seg[p - 1 - i:seg.size - 1 - i] for i in range(p)])
    target = seg[p:]
    if method == "ls":
        a = np.linalg.pinv(lagged) @ target
    else:
        a = -np.ravel(arburg(seg, p)[0])[1:]
    e = target - lagged @ a
    return a, np.sqrt(np.sum(e ** 2) / max(target.size - p, 1))


def _analyze(sig, fs, order, wlen, step, method):
    """Modes of every window of sig (see modal_analysis_ar)."""
    last = np.arange(wlen + order - 1, sig.size, step)
    out = {k: np.full((order, last.size), np.nan) for k in ("freq", "tau", "damping", "amp", "share")}
    out["poles"] = np.full((order, last.size), np.nan, dtype=complex)
    out["last"] = last
    for w, k in enumerate(last):
        seg = sig[k - wlen - order + 1:k + 1]
        if np.ptp(seg) == 0:
            continue  # constant window: no dynamics

        # Poles of the AR model: roots of z^p - a_1 z^(p-1) - ... - a_p
        a, sigma = _fit(seg, order, method)
        pol = np.roots(np.concatenate([[1.0], -a])).astype(complex)  # complex: log of a negative real pole
        if pol.size != order or np.any(pol == 0) or not np.all(np.isfinite(pol)):
            continue  # a zero coefficient a_p lowers the order: no p modes
        pol = pol[np.argsort(np.angle(pol), kind="stable")]
        diff = pol[:, None] - pol[None, :] + np.eye(order)  # 1 on the diagonal: the product skips j = i
        with np.errstate(divide="ignore", invalid="ignore"):
            # Partial fractions of 1/A(z): amplitude of each mode in the impulse response
            residue = pol ** (order - 1) / np.prod(diff, axis=1)

            # Continuous-time poles s = fs log(z): decay rate and angular frequency
            r = np.abs(pol)
            s = np.log(pol) * fs
            pair = np.abs(pol.imag) > 1e-8 * max(1.0, r.max())  # complex pole, above the round-off of the roots
            rep = ~pair | (pol.imag > 0)  # one row per physical mode
            amp = np.abs(residue) * sigma * np.where(pair, 2.0, 1.0)

            # Sum over n of amp^2 r^(2n), halved for a sinusoid (mean of cos^2)
            power = np.where(pair, 0.5, 1.0) * amp ** 2 / (1 - r ** 2)
            values = {
                "freq": np.abs(s.imag) / (2 * np.pi),  # Hz
                "tau": -1 / (fs * np.log(r)),  # s
                "damping": -s.real / np.abs(s),
                "amp": amp,
            }
        use = rep & (r < 1) & np.isfinite(power)  # a growing mode has no power or decay time
        out["poles"][:, w] = pol
        for key, v in values.items():
            out[key][use, w] = v[use]

        # Share of each mode in the total modal power
        if np.any(use):
            out["share"][use, w] = power[use] / power[use].sum()
    share = np.where(np.isfinite(out["share"]), out["share"], 0.0)
    valid = share.sum(axis=0) > 0
    out["dominance"] = np.where(valid, share.max(axis=0), np.nan)

    # Inverse participation ratio: 1 for a single mode, p for equal shares
    with np.errstate(divide="ignore"):
        out["n_effective"] = np.where(valid, 1 / np.sum(share ** 2, axis=0), np.nan)
    out["dominant_freq"] = np.where(valid, out["freq"][share.argmax(axis=0), np.arange(last.size)], np.nan)
    return out


def modal_analysis_ar(x, fs, order=7, wlen=60, step=1, method="burg", n_surrogates=0, surrogate_percentile=99.0):
    """Damped oscillatory modes of a signal, from autoregressive (AR) models in a sliding window.

    An AR model of order p,

        x[k] = a_1 x[k-1] + ... + a_p x[k-p] + e[k],

    is fitted in every window, and its transfer function 1/A(z) is expanded in partial
    fractions. Each pair of complex conjugate poles r exp(+-1j a) is a damped sinusoid of
    frequency a fs / (2 pi) Hz and each real pole is an exponential decay; both decay with the
    time constant -1 / (fs log(r)) s. The power of a mode is that of its part of the impulse
    response, driven by the residual e. The shares of the modes in the total modal power show
    whether one oscillation dominates the signal, for example the respiratory (about 0.25 Hz)
    or the Mayer (about 0.1 Hz) waves of a heart rate series. An AR fit gives p poles for any
    input, noise included, so the dominance should be compared with that of surrogates: copies
    of the signal with randomly permuted samples, which keep its amplitude distribution and
    have no dynamics (white-noise null hypothesis).

    Parameters
    ----------
    x : array_like
        Signal: a vector in any orientation and any units, zero-mean (or detrended), without
        NaN.
    fs : float
        Sampling frequency (Hz). For a beat-indexed series (e.g. RR intervals), the mean number
        of beats per second, which gives approximate frequencies in Hz, or 1 for frequencies in
        cycles per beat.
    order : int, optional
        AR order p (>= 1). Default 7. The poles of a white noise are spread about fs / order
        apart in frequency.
    wlen : int, optional
        Number of predicted samples per window (samples): the window holds wlen + order
        samples. Default 60; at least 5 times the order is recommended.
    step : int, optional
        Shift between consecutive windows (samples), >= 1. Default 1.
    method : {'burg', 'ls'}, optional
        AR estimator: 'burg' (default; Burg's method, whose poles are always inside the unit
        circle) or 'ls' (least squares of the forward prediction error).
    n_surrogates : int, optional
        Number of surrogates. Default 0: none.
    surrogate_percentile : float, optional
        Percentile (0 to 100) of the dominance of the surrogate windows returned as
        'dominance_threshold'. Default 99.

    Returns
    -------
    modes : dict
        Arrays of shape (order, windows), with one row per pole (the poles of each window are
        sorted by increasing angle) and NaN except in the row of one pole per decaying mode
        (the pole of positive angle of a conjugate pair, or the real pole):

        - 'freq': damped frequency (Hz); 0 for a positive real pole, fs/2 for a negative one.
        - 'tau': decay time constant (s).
        - 'damping': damping ratio (unitless, 0 to 1).
        - 'amp': amplitude of the mode in the impulse response, times the residual standard
          deviation (units of x).
        - 'share': fraction of the total modal power (unitless; the shares of a window sum to
          1).

        'poles': all the poles (complex, order x windows; NaN where no model was fitted: a
        constant window, or a model of lower order). Per window (1-D arrays): 'dominance' (the
        largest share), 'n_effective' (effective number of modes, 1 / sum(share^2): 1 for a
        single mode, the number of modes for equal shares), 'dominant_freq' (frequency of the
        mode of largest share, Hz) and 'last' (index of the last sample of the window,
        0-based). 'dominance_threshold': the surrogate_percentile-th percentile of the
        dominance of the surrogates (float, linear interpolation between the order statistics, as
        numpy.percentile; NaN without surrogates).

    Raises
    ------
    ValueError
        For an unknown method, an order, wlen, step or n_surrogates that is not an integer in
        its range, or a signal shorter than one window (wlen + order samples).

    Notes
    -----
    The estimate describes the middle of its window: subtract (wlen + order - 1) / 2 samples
    from 'last' for a time axis without delay.

    The power shares neglect the cross terms between the modes, and are not reliable for
    nearly equal poles (the partial fractions assume distinct poles). Modes on or outside the
    unit circle (possible with method='ls') have no power: their rows stay NaN.

    The surrogates are drawn with the OSET generator (the permutation that sorts
    oset._compat.rand draws): set oset.generic.random.rng beforehand for a reproducible
    threshold. The MATLAB modal_analysis_ar gives the same results (a struct with the same
    fields, 1-based 'last'), and the same threshold after the same rng seed.

    References
    ----------
    S. L. Marple, Digital Spectral Analysis with Applications. Englewood Cliffs, NJ:
    Prentice-Hall, 1987 (AR models, Burg's method, poles and damped sinusoids).

    J. Theiler, S. Eubank, A. Longtin, B. Galdrikian, and J. D. Farmer, "Testing for
    nonlinearity in time series: the method of surrogate data," Physica D, vol. 58,
    no. 1-4, pp. 77-94, 1992, doi:10.1016/0167-2789(92)90102-S.

    Examples
    --------
    A noise-driven resonance at 0.25 Hz, sampled at 4 Hz:

    >>> import numpy as np
    >>> from scipy.signal import lfilter
    >>> e = np.random.default_rng(5).standard_normal(3000)
    >>> x = lfilter([1], [1, -2 * 0.97 * np.cos(2 * np.pi * 0.25 / 4), 0.97 ** 2], e)
    >>> modes = modal_analysis_ar(x, 4.0, order=4, wlen=200, step=20)
    >>> bool(abs(np.nanmedian(modes['dominant_freq']) - 0.25) < 0.02)
    True
    """
    x = np.asarray(x, dtype=float).ravel()

    def is_integer(v, lowest):
        return isinstance(v, (numbers.Integral, numbers.Real)) and not isinstance(v, bool) \
            and v == np.round(v) and v >= lowest

    if method not in ("burg", "ls"):
        raise ValueError("method must be 'burg' or 'ls'.")
    if not is_integer(order, 1) or not is_integer(wlen, 1) or not is_integer(step, 1) \
            or not is_integer(n_surrogates, 0):
        raise ValueError("order, wlen and step must be positive integers, and n_surrogates a nonnegative integer.")
    order, wlen, step, n_surrogates = int(order), int(wlen), int(step), int(n_surrogates)
    if x.size < wlen + order:
        raise ValueError(f"The signal ({x.size} samples) is shorter than one window (wlen + order = "
                         f"{wlen + order} samples).")

    modes = _analyze(x, fs, order, wlen, step, method)

    # Shuffling keeps the amplitude distribution and destroys the dynamics
    null = []
    for _ in range(n_surrogates):
        shuffled = x[np.argsort(rand(1, x.size).ravel(), kind="stable")]
        null.append(_analyze(shuffled, fs, order, wlen, step, method)["dominance"])
    modes["dominance_threshold"] = np.nan
    if null:
        null = np.concatenate(null)
        null = null[np.isfinite(null)]
        if null.size:
            modes["dominance_threshold"] = float(np.percentile(null, surrogate_percentile))
    return modes
