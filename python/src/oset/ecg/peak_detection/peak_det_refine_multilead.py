"""
peak_det_refine_multilead - Moves R-peak candidates to the main peak of the QRS
complex, one global fiducial per beat for all leads.

Revision History:
    2026: First release (ecg-diagnosis project)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def peak_det_refine_multilead(x, fs, peaks, search_ms=100.0, refractory_ms=200.0):
    """Moves R-peak candidates to the main peak of the QRS complex, one global fiducial per beat for all leads.

    Envelope-based detectors (e.g. ``peak_det_likelihood``) return the maximum
    of a power envelope, which can lie tens of milliseconds from the QRS peak.
    Each candidate is moved to the maximum, within +/- ``search_ms``, of the
    multilead instantaneous energy ``sum_l x_l(n)^2`` of the baseline-free
    signals: the sample where the heart vector is largest, i.e. the main QRS
    peak of all leads at once. The same fiducial in every beat is what the RR
    intervals and the coherent alignment of the beats for averaging need.
    Refined peaks closer than ``refractory_ms`` (scanned in time order) are
    merged, the one with the larger energy being kept, since two candidates of
    the same beat usually converge to nearby samples.

    Parameters
    ----------
    x : array_like
        Baseline-free ECG, channels x samples (a 1-D vector is one channel),
        any unit.
    fs : float
        Sampling frequency in Hz.
    peaks : array_like of int
        0-based candidate R-peak indexes (non-integer values are truncated);
        candidates whose search window lies wholly outside the record are
        dropped.
    search_ms : float, optional
        Half width of the search window around each candidate, in ms.
        Default 100.
    refractory_ms : float, optional
        Refined peaks closer than this are merged, in ms. Default 200 (a
        300 bpm upper bound on the heart rate).

    Returns
    -------
    r_peaks : ndarray of int
        0-based refined R-peak indexes, strictly increasing.
    energy : ndarray
        The multilead energy ``sum_l x_l^2``, one value per sample (squared
        unit of ``x``).

    Notes
    -----
    The baseline must be removed first; otherwise the energy maximum follows
    the baseline offset rather than the QRS. In a single lead the energy is
    ``x**2``, so the refined peak is the sample of largest absolute amplitude
    (the R or the S wave, whichever is larger).

    References
    ----------
    Kligfield P, et al. Recommendations for the standardization and
    interpretation of the electrocardiogram: part I: the electrocardiogram
    and its technology. Circulation 2007;115(10):1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 (the
    representative complex requires coherent alignment of the sequential
    complexes)

    Examples
    --------
    Refine the R-peaks of a 12-lead ECG (12 x N, 500 Hz) found by
    ``peak_det_likelihood``:

    >>> _, _, cand, _ = peak_det_likelihood(ecg12, 500)  # doctest: +SKIP
    >>> r_peaks, _ = peak_det_refine_multilead(ecg12, 500, cand, search_ms=80)  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # Instantaneous multilead energy: the squared length of the heart vector at every sample.
    e = np.sum(x * x, axis=0)
    n = e.size
    h = int(np.round(search_ms * fs / 1000.0))  # half window in samples
    # Each candidate moves to the energy maximum within +/- search_ms (clipped at the record's ends).
    out = []
    for p in np.asarray(peaks, dtype=int).ravel():
        lo, hi = max(0, p - h), min(n, p + h + 1)
        if hi <= lo:  # a candidate wholly outside the record
            continue
        out.append(lo + int(np.argmax(e[lo:hi])))
    out = np.unique(np.asarray(out, dtype=int))
    # Merge refined peaks closer than refractory_ms (scanned in time order): the one with the larger energy stays.
    ref = refractory_ms * fs / 1000.0
    kept = []
    for p in out:
        if kept and p - kept[-1] < ref:
            if e[p] > e[kept[-1]]:
                kept[-1] = p
            continue
        kept.append(int(p))
    return np.asarray(kept, dtype=int), e
