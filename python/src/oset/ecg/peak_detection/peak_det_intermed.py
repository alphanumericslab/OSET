"""
peak_det_intermed - Intermediate peak detection between landmark peaks (e.g. T-
or P-waves between R-peaks).

Revision History:
    2021: First release
    2023: Renamed from deprecated version IntermediatePeakDetection
    2026: Python port (0-based indexes); renamed from intermediate_peak_det
        (purpose-based names; the MATLAB name intermediate_peak_det remains as a
        deprecated wrapper). Intervals (method 0) or windows (method 2) with fewer
        than n_peaks local peaks report the peaks they have (they raised
        IndexError, as in MATLAB)
    2026 (v5.1.0): The half window of the local peak search is floor(wlen/2) for every wlen, as
        documented (it was one sample short for about 3 % of the lengths, e.g. 186; see
        peak_det_simple).

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search


def _order(amps, flag):
    """Ranking of peak amplitudes, most dominant first.

    Descending for positive peaks, ascending for negative ones; the stable
    sort keeps equal amplitudes in time order, as MATLAB's sort does.
    """
    return np.argsort(-amps if flag else amps, kind="stable")


def peak_det_intermed(x, peaks, wlen, n_peaks, flag=None, method=None):
    """Intermediate peak detection between landmark peaks (e.g. T- or P-waves between R-peaks).

    Given landmark peaks found beforehand (e.g. ECG R-peaks), searches ``x``
    for the dominant local peaks that lie between or after them. Useful for
    locating T- and P-wave peaks from the R-peaks, or the PCG S1 and S2 sounds
    from the ECG R-peaks. The first and last samples of ``x`` are added as
    landmarks when they are not already, so the whole record is covered.
    Local peaks are found with :func:`peak_det_local_search` at the normalized
    rate ``1/wlen``, i.e. as samples that are the extremum of ``x`` within a
    window of about ``wlen`` samples (half window ``floor(wlen/2)``). They are
    then ranked by amplitude (descending for positive peaks, ascending for
    negative ones) and the ``n_peaks`` dominant ones are kept, in one of three
    ways:

    - ``method = 0``: each interval between successive landmarks is searched
      on its own (the window edges are those of the segment) and its
      ``n_peaks`` dominant local peaks are marked.
    - ``method = 1`` (default): the local peaks are searched once over the
      whole record; in each interval all but the ``n_peaks`` dominant ones
      are removed.
    - ``method = 2``: the local peaks are searched once over the whole record;
      in the ``wlen`` samples starting at each landmark the ``n_peaks``
      dominant ones are marked, and the lag of the most dominant one from the
      landmark is returned.

    Parameters
    ----------
    x : array_like
        Signal, 1-D of length N (e.g. ECG or PCG), baseline wander removed (any amplitude unit).
    peaks : array_like
        Landmark impulse train, 1-D of length N (e.g. ECG R-peaks), nonzero at
        the landmarks.
    wlen : int
        Search window length in samples; it sets the minimum distance between
        local peaks (methods 0, 1) and the search span after each landmark
        (method 2).
    n_peaks : int
        Number of intermediate peaks to report per interval or window (fewer
        when the interval or window has fewer local peaks).
    flag : int, optional
        1 to detect positive peaks, 0 for negative peaks. Default (None):
        positive if ``abs(max(x)) > abs(min(x))``, negative otherwise.
    method : {0, 1, 2}, optional
        As described above. Default (None): 1.

    Returns
    -------
    interpeaks : ndarray
        Binary impulse train of the intermediate peaks, length N.
    ref_to_out_lag : ndarray
        Method 2: lag in samples from each landmark (including the added
        first/last samples) to its most dominant peak, 0 when the window has
        no local peak; method 1: zeros; method 0: empty.

    Notes
    -----
    The landmark sample belongs to its own interval (methods 0, 1) or window
    (method 2). If ``x`` still contains the landmark waves (e.g. the QRS
    complexes of an ECG), they are usually the dominant local peaks and are
    returned; pass a signal in which they are suppressed, or of a different
    modality, so that the intermediate waves dominate. In methods 0 and 1 the
    intervals are ``I[j] : I[j+1] - 1``, so the last sample of the record is
    not in any interval: method 0 never marks it, method 1 keeps it whenever
    it is a local peak. Remove the baseline wander before detection.

    Examples
    --------
    T-wave peaks of an ECG sampled at 1 kHz from its R-peaks: one positive
    peak per RR interval, local peaks at least ~300 ms apart
    (``ecg_qrs_removed`` is the ECG with its QRS complexes suppressed):

    >>> t_peaks, _ = peak_det_intermed(ecg_qrs_removed, rpeaks, 300, 1, 1, 1)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()
    if flag is None:
        flag = int(abs(np.max(x)) > abs(np.min(x)))
    method = 1 if method is None else method
    # Landmarks, completed with the first and last samples so that the
    # intervals cover the record
    N = len(x)
    ref = list(np.flatnonzero(np.asarray(peaks).ravel()))
    if ref[0] > 0:
        ref = [0] + ref
    if ref[-1] < N - 1:
        ref = ref + [N - 1]
    ref = np.array(ref)

    def take(idx):
        return idx[:n_peaks]  # all of them if there are fewer than n_peaks

    # Method 0: local peaks of each interval searched on its own; its n_peaks
    # dominant ones are marked
    if method == 0:
        lag = np.zeros(0)
        out = np.zeros(N)
        for j in range(len(ref) - 1):
            rng = np.arange(ref[j], ref[j + 1])
            seg = x[rng]
            JJ = np.flatnonzero(peak_det_local_search(seg, 1 / wlen, flag)[0])
            out[rng[JJ[take(_order(seg[JJ], flag))]]] = 1
        return out, lag
    # Methods 1 and 2: local peaks searched once over the whole record
    all_peaks = peak_det_local_search(x, 1 / wlen, flag)[0]
    lag = np.zeros(len(ref))
    # Method 1: in each interval all but the n_peaks dominant local peaks are removed
    if method == 1:
        out = all_peaks.copy()
        for j in range(len(ref) - 1):
            rng = np.arange(ref[j], ref[j + 1])
            Iseg = np.flatnonzero(all_peaks[rng])
            pos = rng[Iseg[_order(x[rng][Iseg], flag)]]  # record indexes, most dominant first
            if len(pos) > n_peaks:
                out[pos[n_peaks:]] = 0
        return out, lag
    # Method 2: the n_peaks dominant local peaks in the wlen samples starting at
    # each landmark; the lag is that of the most dominant one
    if method == 2:
        out = np.zeros(N)
        for j in range(len(ref)):
            rng = np.arange(ref[j], min(ref[j] + wlen - 1, N - 1) + 1)
            Iseg = np.flatnonzero(all_peaks[rng])
            pos = rng[Iseg[_order(x[rng][Iseg], flag)]]
            if len(pos):
                out[take(pos)] = 1
                lag[j] = pos[0] - ref[j]
        return out, lag
    raise ValueError("Unknown method")
