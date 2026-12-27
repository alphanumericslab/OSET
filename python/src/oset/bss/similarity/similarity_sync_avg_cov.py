"""
similarity_sync_avg_cov - Similarity of the channels of two signals, from the covariances of
their stacked events.

Revision History:
    2026 (v5.1.0): First version.
    2026 (v5.1.1): A zero median distance gives 1 for the pairs at zero distance and 0 for the
        others (all were 1); identical events are an error. Help: the covariance describes the
        deviations from the average event.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import eigh

from oset._compat import std
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.generic.events.event_stacker import event_stacker


def similarity_sync_avg_cov(x1, x2, fs, event_width, peak_indexes1=None, peak_indexes2=None, f0=None,
                            num_rounds=3, kappa=1.0, reg=1e-3):
    """Similarity of the channels of two signals, from the covariances of their stacked events.

    The events (e.g. the heart beats) of each channel are stacked in windows of event_width
    samples, and the covariance matrix of the window samples over the events is estimated: it
    describes the deviations of the events from their average (the beat-to-beat variations and
    the noise), whatever the sign of the channel. The average event itself is subtracted: its
    shape is not compared. Two channels, with covariances C_i and C_j, are compared by the
    squared affine-invariant (Riemannian) distance of the covariances, per window sample,

        delta(i, j) = mean(log(lambda_k)^2),

    with lambda_k the generalized eigenvalues of the pair (C_i, C_j); it is zero for equal
    covariances and is mapped to the similarity exp(-delta / epsilon), with
    epsilon = kappa median(delta) over all the channel pairs. The function is used to match
    the components of two source separation runs (e.g. the fetal ECG components extracted
    from two segments, or by two algorithms), whose order, sign and scale are arbitrary.

    Parameters
    ----------
    x1, x2 : array_like
        Multichannel signals (N1 x samples and N2 x samples; any units, each channel is
        standardized). A vector (1-D, row or column) is one channel. The two signals may have
        different lengths.
    fs : float
        Sampling frequency (Hz); used only with f0, for the peak detection.
    event_width : int
        Event window (samples; an even value is increased by one).
    peak_indexes1, peak_indexes2 : array_like of int, optional
        Event indexes of x1 and of x2 (0-based), the same for all the channels of a signal.
        Default (None, or empty): the peaks of each channel are detected by
        peak_det_local_search, which needs f0.
    f0 : float, optional
        Approximate event rate (Hz; e.g. the heart rate in Hz), required when one of the event
        lists is not given.
    num_rounds : int, optional
        Number of rounds of the peak detection (peak_det_local_search). Default 3.
    kappa : float, optional
        Scale of the distance-to-similarity map, in medians of the distances (unitless, > 0):
        a pair at the median distance has the similarity exp(-1 / kappa). Default 1.
    reg : float, optional
        Diagonal loading of the covariances, relative to their mean eigenvalue (unitless,
        > 0). With fewer events than window samples the covariances are singular and their
        generalized eigenvalues do not exist without it. Default 1e-3.

    Returns
    -------
    similarity : ndarray
        Similarities (N1 x N2; unitless, in [0, 1]); 1 for equal covariances.

    Raises
    ------
    ValueError
        If f0 is missing while an event list is not given, a channel is constant, a channel
        has fewer than two events, the events of a channel are identical (their covariance is
        zero, up to the rounding of the samples, and has no distance to another one), or kappa
        or reg is not positive.

    Notes
    -----
    The similarity is relative to the median distance of the compared set, so that its values
    are not comparable between two calls with different channels; a single pair of different
    channels always gives exp(-1 / kappa). When the median distance is zero up to round-off (at
    least half of the pairs have equal covariances), the similarities are the limit of the map
    for a scale of zero: 1 for the pairs at zero distance and 0 for the others.

    Two components are matched by the way their events vary from beat to beat (for example the
    amplitude of a waveform that changes with the respiration), and two different waveforms with
    similar deviations are not told apart. Channels without repeating events (noise-like
    components), or with only a few events, are matched less reliably than by
    similarity_autocorr_spectral.

    The MATLAB similarity_sync_avg_cov gives the same results (with 1-based event indexes).

    References
    ----------
    X. Pennec, P. Fillard, and N. Ayache, "A Riemannian framework for tensor computing,"
    International Journal of Computer Vision, vol. 66, no. 1, pp. 41-66, 2006,
    doi:10.1007/s11263-005-3222-z (affine-invariant distance of covariance matrices).

    Examples
    --------
    >>> sim = similarity_sync_avg_cov(y1, y2, fs, 71, peaks, peaks)  # doctest: +SKIP
    """
    # An empty list of events is no list
    peak_indexes1 = None if peak_indexes1 is None or np.size(peak_indexes1) == 0 else peak_indexes1
    peak_indexes2 = None if peak_indexes2 is None or np.size(peak_indexes2) == 0 else peak_indexes2
    f0 = None if f0 is None or np.size(f0) == 0 else f0
    if f0 is None and (peak_indexes1 is None or peak_indexes2 is None):
        raise ValueError("f0 is required when the event indexes of a signal are not given.")
    if not kappa > 0 or not reg > 0:
        raise ValueError("kappa and reg must be positive.")
    event_width = int(event_width) | 1  # odd, as event_stacker requires

    def covariances(x, peaks):
        x = np.atleast_2d(np.asarray(x, dtype=float))
        if x.shape[1] == 1 and x.shape[0] > 1:
            x = x.T  # a column vector is one channel
        sd = np.atleast_1d(std(x, 1))
        if np.any(sd == 0):
            raise ValueError("A channel is constant: it has no events to compare.")

        # Source components have an arbitrary scale: unit variance. rounding is that of the samples, in this scale
        rounding = np.finfo(float).eps * np.max(np.abs(x), axis=1) / sd
        x = (x - x.mean(axis=1, keepdims=True)) / sd[:, None]
        out = []
        for ch, eps_ch in zip(x, rounding):
            if peaks is None:
                indexes = np.asarray(peak_det_local_search(ch, f0 / fs, None, num_rounds)[1], dtype=int).ravel()
            else:
                indexes = np.asarray(peaks, dtype=int).ravel()
            if indexes.size < 2:
                raise ValueError("A channel has fewer than two events: no covariance can be estimated.")

            # Covariance between the samples of the event window, over the events
            events = event_stacker(ch, indexes, event_width)[0]
            c = np.cov(events, rowvar=False)
            power = np.trace(c) / event_width  # mean variance over the events
            if power <= (indexes.size * eps_ch) ** 2:  # rounding of a sum over the events
                raise ValueError("The events of a channel are identical: their covariance is zero and cannot be "
                                 "compared.")

            # Diagonal loading, for the generalized eigenvalues to exist
            out.append(c + reg * power * np.eye(event_width))
        return out

    c1 = covariances(x1, peak_indexes1)
    c2 = covariances(x2, peak_indexes2)

    # Zero for equal covariances, and invariant to a common linear transform of the window samples
    delta = np.zeros((len(c1), len(c2)))
    for i, a in enumerate(c1):
        for j, b in enumerate(c2):
            lam = eigh(a, b, eigvals_only=True)
            delta[i, j] = np.mean(np.log(lam) ** 2)

    # The median distance is the scale of the exponential map, so that the map adapts to the data. The rounding of
    # delta is the square of that of the eigenvalues: eps times the size and the condition number of the loaded
    # covariances (at most event_width / reg + 1)
    scale = np.median(delta)
    zero = (event_width * np.finfo(float).eps * (event_width / reg + 1)) ** 2
    if scale <= zero:
        return (delta <= zero).astype(float)  # limit of the map for a scale of zero
    return np.exp(-delta / (kappa * scale))
