"""
peak_det_likelihood_long_recs - Block-wise probabilistic R-peak detection for
long ECG records.

Revision History:
    2023: First release
    2026: Python port (0-based indexes)
    2026 (v5.1.0): A segment that is constant on every channel (e.g. all zeros) gives no peak
        (it stopped the whole run with "Expected input signal to be finite."; see
        peak_det_likelihood).

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood


def peak_det_likelihood_long_recs(data, fs, seg_len_time=None, pad_len_time=None,
                                  peak_detector_params=None):
    """Block-wise probabilistic R-peak detection for long ECG records.

    Runs :func:`peak_det_likelihood` on consecutive non-overlapping segments
    of ``seg_len_time`` seconds and concatenates the results.
    ``peak_det_likelihood`` sets its detection thresholds once per call, from
    percentiles of the power envelope; processing a long record in segments
    lets the thresholds follow slow changes of the ECG amplitude and noise
    level, and bounds the memory and run time per call. Each segment is
    padded on both sides with ``pad_len_time`` seconds of the neighboring
    samples of the record (passed as ``left_pad`` and ``right_pad``), so that
    the filters and envelopes of ``peak_det_likelihood`` see a continuous
    signal across the segment boundaries rather than edge transients. At the
    record ends, where no neighboring samples exist, ``peak_det_likelihood``
    uses its default zero padding. The peak indexes of each segment are
    shifted by the segment start, so all outputs refer to the whole record.

    Parameters
    ----------
    data : array_like
        Single or multichannel ECG, channels x samples (a 1-D vector is one
        channel; any amplitude unit).
    fs : float
        Sampling frequency in Hz.
    seg_len_time : float, optional
        Segment length in seconds. Default (None): 10 s (the default is
        printed). Records shorter than one segment are processed in a single
        segment.
    pad_len_time : float, optional
        Length of the neighboring-signal padding on each side of a segment,
        in seconds. Default (None): 1 s (the default is printed).
    peak_detector_params : dict, optional
        Parameters passed to ``peak_det_likelihood`` (see its docstring); its
        ``left_pad`` and ``right_pad`` entries are set here for each segment
        (on a copy). Default: None (all defaults).

    Returns
    -------
    peaks : ndarray
        Impulse train of length N with ones at ``peak_indexes``.
    peak_indexes : ndarray of int
        0-based R-peak sample indexes before the vote of
        ``peak_det_likelihood``.
    peak_indexes_consensus : ndarray of int
        0-based R-peak sample indexes kept by the weighted vote of
        ``peak_det_likelihood``; these are the recommended R-peaks.
    qrs_likelihood : ndarray
        R-peak likelihood of length N (unitless, 0 to 1).

    Notes
    -----
    The segments do not overlap and each reports only the peaks inside it;
    the padding only provides the filters and envelopes with context. The
    segment and padding lengths are rounded to whole samples (MATLAB
    rounding, halves away from zero).

    Examples
    --------
    R-peaks of a 24-hour single-lead Holter ECG sampled at 250 Hz, in 10-s
    segments with 1-s padding:

    >>> _, _, r_peaks, lik = peak_det_likelihood_long_recs(ecg, 250, 10, 1)  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    if seg_len_time is None:
        seg_len_time = 10.0
        print(f"Default seg_len_time = {seg_len_time:g}")
    if pad_len_time is None:
        pad_len_time = 1.0
        print(f"Default pad_len_time = {pad_len_time:g}")
    params = dict(peak_detector_params or {})
    N = data.shape[1]
    seg = mround(seg_len_time * fs)
    pad = mround(pad_len_time * fs)
    if seg > N:  # a record shorter than one segment is processed in one piece
        seg = N
        print(f"Short signal; seg_len_samples truncated to signal length = {seg}")
    idx, cons, lik, peaks = [], [], [], []
    done = 0
    for s in range(int(np.ceil(N / seg))):
        first, last = s * seg, min(N, (s + 1) * seg)
        # Neighboring samples of the record as padding, clipped at the record
        # ends (an empty padding makes peak_det_likelihood pad with zeros)
        params["left_pad"] = data[:, max(0, first - pad):first]
        params["right_pad"] = data[:, last:min(last + pad, N)] if last < N else np.zeros((0, 0))
        p, i, c, q = peak_det_likelihood(data[:, first:last], fs, params)
        # Indexes shifted by the number of samples already processed
        idx.append(i + done)
        cons.append(c + done)
        lik.append(q)
        peaks.append(p)
        done += len(p)
    return (np.concatenate(peaks), np.concatenate(idx).astype(int),
            np.concatenate(cons).astype(int), np.concatenate(lik))
