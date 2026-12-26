"""
avg_beat_calculator_phase_domain - Mean, median and standard deviation of the ECG
beats in the cardiac phase domain.

Revision History:
    2008: First release
    2021: Median beat calculation and SamplesPerBin added
    2023: Renamed from deprecated version MeanECGExtraction
    2026: Python port
    2026: Empty phase bins filled by circular linear interpolation over the non-empty bins, with a
        warning; runs of adjacent empty bins used to take the placeholders of their empty
        neighbors (mean 0, SD -1) and empty first or last bins were copied from one neighbor.
        Unchanged when no bin is empty.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np


def _std(v):
    """Sample standard deviation (n - 1 normalisation); 0 for a single sample, as MATLAB std."""
    return 0.0 if len(v) == 1 else float(np.std(v, ddof=1))


def avg_beat_calculator_phase_domain(x, phase, bins, flag):
    """Mean, median and standard deviation of the ECG beats in the cardiac phase domain.

    Each sample of ``x`` is assigned to one of ``bins`` phase bins of equal width
    ``2*pi/bins`` according to its cardiac phase (a sawtooth in [-pi, pi) that is
    zero at the R-peaks, e.g. from ``phase_calculator``). Bin k (0-based) is
    centered on ``2*pi*k/bins - pi``; bin 0 is centered on -pi and wraps around
    +-pi. The mean, median and standard deviation of the samples of each bin give
    the average beat, the median beat and the beat-to-beat variability as
    functions of phase. Since every beat spans the same phase interval, beats of
    different lengths (heart rate variability) are averaged without time warping;
    this phase-domain average beat is the template used by the model-based ECG
    filters of the toolbox (Sameni et al., 2007). With ``flag = 1``, the mean and
    median beats are shifted so that their first 10% (phases from -pi, i.e.
    mid-way between R-peaks, normally on the isoelectric T-P segment) is at zero.

    Parameters
    ----------
    x : array_like
        Single-channel ECG signal (vector, any orientation; any amplitude unit).
    phase : array_like
        Cardiac phase of ``x`` in [-pi, pi) (same length as ``x``), e.g. from
        ``phase_calculator``.
    bins : int
        Number of phase bins, e.g. 250.
    flag : int
        1 aligns the baseline of the mean beat (and of the median beat) on zero,
        using the mean (median) of its first ``ceil(bins/10)`` bins; 0 no
        baseline alignment.

    Returns
    -------
    ECGmean : ndarray
        Mean ECG beat, shape ``(bins,)``, in the units of ``x``.
    ECGsd : ndarray
        Standard deviation of the samples in each bin (units of ``x``), normalized by n - 1 (0
        for a bin with a single sample).
    meanPhase : ndarray
        Phase of each bin (rad): the mean phase of its samples; -pi for bin 0.
    ECGmedian : ndarray
        Median ECG beat, in the units of ``x``.
    SamplesPerBin : ndarray
        Number of samples averaged in each phase bin; for an empty bin, that of
        the two bins it is interpolated from (see Notes).

    Notes
    -----
    Empty bins: a bin that receives no sample (few beats, many bins, or a short
    record) is filled by linear interpolation over the non-empty bins, circular in
    phase (the phase wraps at +-pi): between the nearest non-empty bins before and
    after it, weighted by the bin distances. The mean, median and SD are
    interpolated alike; meanPhase is interpolated and wrapped to [-pi, pi) (-pi
    for bin 0, as for a non-empty bin 0). A ``UserWarning`` (MATLAB identifier
    ``avg_beat_calculator_phase_domain:emptyBins``) gives the number of empty
    bins. With no samples at all, ECGmean, ECGmedian and ECGsd are NaN and
    meanPhase holds the bin centers.

    References
    ----------
    Sameni, R., Shamsollahi, M. B., Jutten, C., & Clifford, G. D. (2007). A
    nonlinear Bayesian filtering framework for ECG denoising. IEEE Transactions
    on Biomedical Engineering, 54(12), 2172-2185, doi:10.1109/TBME.2007.897817.

    Examples
    --------
    Phase-domain average beat of an ECG lead (baseline removed, sampled at
    ``fs``), on 250 phase bins:

    >>> peaks, _ = peak_det_local_search(ecg, 1.2 / fs)  # doctest: +SKIP
    >>> phase, _ = phase_calculator(peaks)  # doctest: +SKIP
    >>> mn, sd, ph, md, n = avg_beat_calculator_phase_domain(ecg, phase, 250, 1)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()
    phase = np.asarray(phase, dtype=float).ravel()
    mean_ph, mn, md, sd, spb = (np.zeros(bins) for _ in range(5))
    for b in range(bins):
        # Bin 0 is centered on -pi and wraps around +-pi; its phase is set to -pi (the mean of its
        # wrapped phases would fall near 0). Bins 1 ... bins - 1: [2*pi*(b - 0.5)/bins - pi,
        # 2*pi*(b + 0.5)/bins - pi). An empty bin gets placeholders here and is filled below.
        if b == 0:
            sel = (phase >= np.pi - np.pi / bins) | (phase < -np.pi + np.pi / bins)
        else:
            sel = (phase >= 2 * np.pi * (b - 0.5) / bins - np.pi) & \
                  (phase < 2 * np.pi * (b + 0.5) / bins - np.pi)
        I = np.flatnonzero(sel)
        spb[b] = len(I)
        if len(I):
            mean_ph[b] = -np.pi if b == 0 else np.mean(phase[I])
            mn[b], md[b], sd[b] = np.mean(x[I]), np.median(x[I]), _std(x[I])
        else:
            mean_ph[b], mn[b], md[b], sd[b] = 0.0, 0.0, 0.0, -1.0
    # Empty bins: filled by circular linear interpolation over the non-empty bins
    empty = np.flatnonzero(spb == 0)
    if len(empty):
        warnings.warn(f"avg_beat_calculator_phase_domain: {len(empty)} of the {bins} phase bins have no "
                      "samples; filled by circular linear interpolation over the non-empty bins (fewer "
                      "bins or more beats avoid it)", UserWarning, stacklevel=2)
        _fill_empty_bins(mn, sd, mean_ph, md, spb, empty)
    # Optional baseline alignment on the first 10% of the beat (from phase -pi: mid RR interval,
    # normally on the isoelectric T-P segment)
    if flag == 1:
        n10 = int(np.ceil(bins / 10))
        mn = mn - np.mean(mn[:n10])
        md = md - np.median(md[:n10])
    return mn, sd, mean_ph, md, spb


def _fill_empty_bins(mn, sd, mean_ph, md, spb, empty):
    """Fill the empty phase bins in place by circular linear interpolation.

    Empty bin k: linear interpolation between the nearest non-empty bins p (before) and n (after),
    taken circularly (indexes shifted by -+bins when they wrap around, their phases by -+2*pi),
    with the weights of the bin distances d1 = k - p and d2 = n - k:
    v = (d2*v[p] + d1*v[n])/(d1 + d2). The mean, median and SD are interpolated alike; the phase
    of an empty bin 0 is -pi (as for a non-empty bin 0), that of the other empty bins is
    interpolated and wrapped to [-pi, pi). The number of samples of an empty bin is that of the
    bins it is interpolated from, spb[p] + spb[n] (counted once when p and n are the same bin).
    """
    bins = len(spb)
    full = np.flatnonzero(spb > 0)
    if len(full) == 0:  # no samples at all: nothing to interpolate from
        mn[:], md[:], sd[:] = np.nan, np.nan, np.nan
        mean_ph[:] = 2 * np.pi * np.arange(bins) / bins - np.pi  # bin centers
        return
    counts = spb.copy()  # counts of the non-empty bins (spb is overwritten in the loop)
    for k in empty:
        # Nearest non-empty bins before and after k, wrapping around by one period when missing
        before, after = full[full < k], full[full > k]
        p, shift_p, ph_p = (before[-1], 0, 0.0) if len(before) else (full[-1], -bins, -2 * np.pi)
        n, shift_n, ph_n = (after[0], 0, 0.0) if len(after) else (full[0], bins, 2 * np.pi)
        # Distance-weighted interpolation; the phase is unwrapped across +-pi, then wrapped back
        d1 = float(k - (p + shift_p))
        d2 = float((n + shift_n) - k)
        mn[k] = (d2 * mn[p] + d1 * mn[n]) / (d1 + d2)
        md[k] = (d2 * md[p] + d1 * md[n]) / (d1 + d2)
        sd[k] = (d2 * sd[p] + d1 * sd[n]) / (d1 + d2)
        if k == 0:
            mean_ph[k] = -np.pi
        else:
            ph = (d2 * (mean_ph[p] + ph_p) + d1 * (mean_ph[n] + ph_n)) / (d1 + d2)
            mean_ph[k] = ph - 2 * np.pi * np.floor((ph + np.pi) / (2 * np.pi))
        spb[k] = counts[p] if p == n else counts[p] + counts[n]
