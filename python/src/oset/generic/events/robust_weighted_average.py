"""
robust_weighted_average - Robust weighted averaging of the ensembles of an event-related signal.

Revision History:
    2008: First release (MATLAB RWAverage)
    2019: Return the average beat variance
    2021: Return the median beat and its variance
    2023: Renamed from the deprecated RWAverage
    2026: Best beat outputs added; residual variances floored at eps times the mean power
        of x (zero residual variance gave NaN weights)
    2026: Python port (0-based best beat index; 1-D outputs, also for a single ensemble)
    2026: No ensemble (N = 0) returns empty outputs (0 x T estimates and variances, empty
        best_beat_index); MATLAB returned best_beat_index = 1 and Python raised IndexError
    2026: nan_flag input: 'omitnan' ignores NaN samples (from Sajjad Karimi's 2024-2025
        version of the staging branch, in which an all-NaN ensemble made every weight NaN and
        the averages zero; such an ensemble is now excluded)

Authors:
    Reza Sameni, 2008-2026
    Sajjad Karimi, 2024-2025: NaN-tolerant weighting (omitnan)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import var


def _weighted(x, init, vr_floor):
    """Inverse-variance weighted average of the rows of x.

    The noise variance of each ensemble (row) is estimated as the variance over time of its
    residual around the initial estimate ``init``, floored at ``vr_floor``; the weights are
    the normalised inverse variances (they sum to one).
    """
    vr = var(x - init, axis=1)
    vr = np.where(vr < vr_floor, vr_floor, vr)  # NaN variances are left as they are
    weight = 1 / (vr * np.sum(1 / vr))
    return weight @ x


def _nanvar(r, axis):
    """MATLAB var(r, [], axis, 'omitnan'): N-1 normalisation over the non-NaN samples.

    One available sample gives 0, none gives NaN.
    """
    avail = ~np.isnan(r)
    n = avail.sum(axis=axis)
    r0 = np.where(avail, r, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = r0.sum(axis=axis) / n
        dev = np.where(avail, r - np.expand_dims(mu, axis), 0.0)
        v = (dev**2).sum(axis=axis) / np.maximum(n - 1, 1)
    return np.where(n == 0, np.nan, v)


def _residual_variance_omitnan(x, init):
    """Variance over time of the residual of each ensemble around init, over the samples
    where both are available; NaN when fewer than two such samples (undefined)."""
    r = x - init
    vr = _nanvar(r, axis=1)
    return np.where((~np.isnan(r)).sum(axis=1) < 2, np.nan, vr)


def _weighted_omitnan(x, init, vr_floor):
    """Inverse-variance weighted average of the rows of x ignoring NaN samples.

    At each time sample the weights of the ensembles available there are renormalised to
    sum to one; ensembles whose residual variance is undefined get no weight, and a time
    sample with no weighted ensemble is NaN.
    """
    vr = _residual_variance_omitnan(x, init)
    vr = np.where(vr < vr_floor, vr_floor, vr)
    with np.errstate(invalid="ignore", divide="ignore"):
        w = 1 / (vr * np.nansum(1 / vr))  # normalised first, so the sum cannot overflow
    w = np.where(np.isnan(w), 0.0, w)
    available = ~np.isnan(x)
    w_mat = w[:, None] * available
    w_sum = w_mat.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        est = (w_mat * np.where(available, x, 0.0)).sum(axis=0) / w_sum
    return np.where(w_sum == 0, np.nan, est)


def _robust_weighted_average_omitnan(x, vr_floor):
    """All outputs of robust_weighted_average with NaN samples treated as missing data."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns: NaN, as in MATLAB
        mn0 = np.nanmean(x, axis=0)
        md0 = np.nanmedian(x, axis=0)
    mn = _weighted_omitnan(x, mn0, vr_floor)
    md = _weighted_omitnan(x, md0, vr_floor)
    # Ensemble with the smallest residual variance around the median (first one when no
    # residual variance is defined, as MATLAB's min)
    vr = _residual_variance_omitnan(x, md0)
    best = int(np.nanargmin(vr)) if np.any(~np.isnan(vr)) else 0
    best_beat = x[best]
    return (mn, _nanvar(x - mn, axis=0), md, _nanvar(x - md, axis=0), best_beat,
            _nanvar(x - best_beat, axis=0), best)


def robust_weighted_average(x, nan_flag="includenan"):
    """Robust weighted mean and median of N time-aligned ensembles.

    Estimates the common waveform of N noisy, time-aligned ensembles of an event-related
    signal (heartbeats stacked by ``event_stacker``, trials of an evoked potential) when the
    noise power varies from one ensemble to another. The model is
    x_k(t) = s(t) + v_k(t), with v_k zero-mean noise of ensemble-dependent variance
    s_k^2. Weighting each ensemble by the inverse of its noise variance::

        s_hat(t) = sum_k w_k x_k(t),   w_k = (1/s_k^2) / sum_j (1/s_j^2)

    gives, for known variances, the minimum-variance linear unbiased estimate of s (the
    maximum likelihood estimate for white Gaussian noise): noisy or artefacted ensembles
    are down-weighted instead of degrading the average. The noise variances are estimated
    in one pass, as the residual variance over time of each ensemble around an initial
    estimate of s:

    - ``mn`` uses the plain mean of the ensembles as initial estimate;
    - ``md`` uses the plain median of the ensembles, which is less affected by outlying
      ensembles, so the residual variances (and the weights) are more robust. ``md`` is a
      weighted average, not a median; the name refers to its initialisation.

    The best beat is the single ensemble with the smallest residual variance around the
    plain median: an actual ensemble, free of the smoothing introduced by averaging.

    Parameters
    ----------
    x : array_like
        N x T matrix of N time-aligned ensembles (rows) of length T; a 1-D input is one
        ensemble. Any amplitude unit.
    nan_flag : {'includenan', 'omitnan'}, optional
        Treatment of NaN samples in x. ``'includenan'`` (default): a NaN propagates (see
        Notes). ``'omitnan'``: NaN samples are missing data (e.g. beats stacked near the
        record edges or across gaps); see Notes. None takes the default.

    Returns
    -------
    mn : ndarray
        Weighted average with mean initialisation (length T). Units of x.
    vr_mn : ndarray
        Variance across the N ensembles of the residuals x - mn at each time sample (the
        dispersion of the ensembles around mn, not the variance of the estimate mn itself).
        Units of x^2.
    md : ndarray
        Weighted average with median initialisation (length T). Units of x.
    vr_md : ndarray
        Variance across the ensembles of x - md (length T). Units of x^2.
    best_beat : ndarray
        Ensemble closest to the plain median (length T). Units of x.
    vr_best_beat : ndarray
        Variance across the ensembles of x - best_beat (length T). Units of x^2.
    best_beat_index : int or ndarray
        Row index of ``best_beat`` in x (0-based); an empty integer array when N = 0.

    Notes
    -----
    - All outputs are always computed (the MATLAB version computes only the requested ones).
    - With a single ensemble (N = 1), every estimate is that ensemble, the variances are
      zero and ``best_beat_index`` is 0.
    - With no ensemble (N = 0, a 0 x T x, e.g. ``event_stacker`` with no events), the
      estimates and variances are empty 0 x T arrays (x itself) and ``best_beat_index`` is an
      empty integer array, as in MATLAB.
    - The residual variances are floored at eps times the mean power of x (a numerical
      guard; the smallest normal float for an all-zero x): ensembles identical to the
      initial estimate (zero residual variance) then share the weight equally instead of
      giving 0*Inf = NaN weights. The floor leaves any other residual variance unchanged.
    - With ``nan_flag='includenan'``, a NaN sample in x makes the initial estimate NaN at
      that time sample, hence all residual variances NaN: ``mn``, ``md`` and their
      variances are then NaN, and ``best_beat`` falls back to the first ensemble.
    - With ``nan_flag='omitnan'``, the initial estimates are the mean and median of the
      available samples, and each residual variance is taken over the time samples where
      the ensemble and the initial estimate are both available (undefined, and the
      ensemble excluded, with fewer than two such samples, e.g. an all-NaN ensemble). At
      each time sample the inverse-variance weights of the ensembles available there are
      renormalised to sum to one; a time sample with no available ensemble gives NaN. The
      output variances are taken over the available samples, and the best beat is the
      ensemble with the smallest defined residual variance. Without NaN in x, both settings
      give the same results (to round-off).
    - Variances use the unbiased normalisation (N - 1 across the ensembles, T - 1 over
      time).

    References
    ----------
    J. M. Leski, "Robust weighted averaging," IEEE Transactions on Biomedical Engineering,
    vol. 49, no. 8, pp. 796-804, 2002. doi:10.1109/TBME.2002.800757
    (signal averaging as criterion minimisation and weighted averaging with variable noise
    power; this function implements a single pass of inverse-variance weighting with mean
    or median initialisation.)

    Examples
    --------
    Average ECG beat, robust to noisy beats:

    >>> stacked_beats, _ = event_stacker(ecg, r_peaks, 2 * round(0.3 * fs) + 1)
    >>> ecg_template = robust_weighted_average(stacked_beats)[2]
    """
    if nan_flag is None:
        nan_flag = "includenan"
    if nan_flag not in ("includenan", "omitnan"):
        raise ValueError("nan_flag must be 'includenan' or 'omitnan'.")
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # No ensemble: empty outputs (0 x T), as in MATLAB
    if x.shape[0] == 0:
        return x, x.copy(), x.copy(), x.copy(), x.copy(), x.copy(), np.zeros(0, dtype=int)
    # A single ensemble is its own estimate, with zero dispersion
    if x.shape[0] <= 1:
        x0 = x[0]
        z = np.zeros_like(x0)
        return x0, z, x0.copy(), z.copy(), x0.copy(), z.copy(), 0
    # Numerical guard: floor of the residual variances (avoids 1/0 for ensembles equal to the
    # initial estimate), relative to the power of x so that it is scale invariant; the smallest
    # normal float keeps the floor positive for an all-zero (or all-NaN) x
    finite = ~np.isnan(x)
    vr_floor = np.finfo(float).eps * np.mean(x[finite] ** 2) if finite.any() else np.nan
    if not vr_floor >= np.finfo(float).tiny:
        vr_floor = np.finfo(float).tiny
    if nan_flag == "omitnan":
        # NaN samples are missing data: the initial estimates, residual variances and
        # per-sample weights use the available samples only
        return _robust_weighted_average_omitnan(x, vr_floor)
    # Weighted averages initialised by the mean and by the median (robust to outlying
    # ensembles); the variances are the dispersion of the ensembles around each estimate
    mn = _weighted(x, np.mean(x, axis=0), vr_floor)
    vr_mn = var(x - mn, axis=0)
    md0 = np.median(x, axis=0)
    md = _weighted(x, md0, vr_floor)
    vr_md = var(x - md, axis=0)
    # Single ensemble with the smallest residual variance around the median
    best = int(np.argmin(var(x - md0, axis=1)))
    best_beat = x[best]
    vr_best = var(x - best_beat, axis=0)
    return mn, vr_mn, md, vr_md, best_beat, vr_best, best
