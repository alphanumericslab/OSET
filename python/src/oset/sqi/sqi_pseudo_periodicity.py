"""
sqi_pseudo_periodicity - Signal quality index based on pseudo-periodicity measures.

The ECG is pseudo-periodic: its beats repeat with a slowly varying period (the RR interval).
For each channel i, the R-peaks are detected on that channel (peak_det_local_search at the
rough heart rate ff) and the quality of the repetition at that rhythm is measured, either on
the beats of channel i alone or, as in periodic component analysis (PiCA, Sameni et al.
2008), on the beat-to-beat covariance of all channels. The channel means are removed first.
Since |w'C01w| <= (w'C00w + w'C11w)/2 for every w (Cauchy-Schwarz and AM-GM), the methods
normalized by the averaged power Bavg = (C00 + C11)/2 are in [-1, 1]; see the `method`
parameter.

Revision History:
    2019: First release
    2023: Added other modes and renamed from deprecated version ChannelIndex13
    2026: Python implementation (0-based ranks)
    2026: 'GEVD' and 'TRACE' normalized by the averaged power Bavg = (C00 + C11)/2, bounded to [-1, 1]
        ('GEVD' was unbounded on channels without ECG); new method 'AUTOCORR'; the earlier methods kept
        as 'GEVD-LEGACY' and 'TRACE-LEGACY'. R-peaks detected with omit_close_peaks on for all but the
        -LEGACY methods.
    2026: 'GEVD' computed with gevd_spd (regularized Bavg): defined and in [-1, 1] for linearly
        dependent channels (12-lead ECG).
    2026 (v5.1.0): A flat channel (e.g. all zeros), a channel with a NaN sample or with fewer than
        two detected R-peaks gets a NaN index and is ranked last in either ranking mode (it was
        ranked first in 'descend' mode, and the default 'STACKED_BEATS' method raised an error).

Authors:
    Reza Sameni, 2019-2023

References:
    R. Sameni, C. Jutten, M. B. Shamsollahi, Multichannel electrocardiogram decomposition
    using periodic component analysis, IEEE Transactions on Biomedical Engineering
    2008;55(8):1935-1940, doi:10.1109/TBME.2008.919714.
    R. Sameni, C. Jutten, M. B. Shamsollahi, A deflation procedure for subspace decomposition,
    IEEE Transactions on Signal Processing 2010;58(4):2363-2374, doi:10.1109/TSP.2009.2037353.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.ecg.phase.synchronous_phase_samples import synchronous_phase_samples
from oset.generic.events.event_stacker import event_stacker
from oset.generic.linear_algebra._gevd import gevd_spd
from oset.sqi._common import as_matrix, check_ranking_mode, rank_nan_last


def _leading_share(eigs):
    """Share of the largest eigenvalue in the sum of the eigenvalues."""
    eigs = np.sort(eigs)[::-1]
    return eigs[0] / np.sum(eigs)


def sqi_pseudo_periodicity(x, ff, fs, method=None, num_peak_det_itr=None, ranking_mode=None,
                           plot_results=None):
    """Pseudo-periodicity SQI per channel.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    ff : float
        Rough estimate of the heart rate (Hz), e.g. 72/60 = 1.2 for 72 bpm.
    fs : float
        Sampling frequency (Hz).
    method : {'STACKED_BEATS', 'EVD', 'GEVD', 'TRACE', 'AUTOCORR', 'GEVD-LEGACY', 'TRACE-LEGACY'}, optional
        Default 'STACKED_BEATS'. With the R-peaks detected on channel i, x0 = x[:, tt0] and
        x1 = x[:, tt1] are the samples of all channels at the same phase of consecutive beats
        (synchronous_phase_samples), C01 = x0 @ x1.T / n, C00 = x0 @ x0.T / n, C11 = x1 @ x1.T / n
        (symmetrized) and Bavg = (C00 + C11) / 2:

        - 'STACKED_BEATS': the beats of channel i (windows of one mean RR interval, made odd,
          around its R-peaks; event_stacker) are stacked, and the index is the share of the
          leading eigenvalue of their Gram matrix: how well one beat shape explains all beats.
        - 'AUTOCORR': C01[i, i] / Bavg[i, i], the beat-to-beat correlation of channel i itself,
          in [-1, 1] (1: perfectly repeating beats). The only per-channel method: it does not
          depend on the other channels.
        - 'GEVD': largest generalized eigenvalue of (C01, Bavg), the best beat-to-beat correlation
          reached by any combination of channels at the rhythm detected on channel i, in [-1, 1].
          Computed with gevd_spd (default relative floor sqrt(eps)): with linearly dependent
          channels (e.g. the limb leads of a 12-lead ECG) Bavg is singular and its eigenvalues
          below the floor are raised to it, which keeps the result in [-1, 1].
        - 'TRACE': trace(C01) / trace(Bavg), the beat-to-beat correlation of the total power of all
          channels at that rhythm, in [-1, 1].
        - 'EVD': share of the leading eigenvalue of C00 (power of the strongest spatial direction).
          C01 is not used, so it does not measure periodicity, and it is nearly the same for every
          channel.

        - 'GEVD-LEGACY', 'TRACE-LEGACY': 'GEVD' and 'TRACE' as defined before 2026, normalized
          by C00 alone, for reproducing earlier results: lambda_max/sum(lambda) of the
          generalized eigenvalues of (C01, C00), which is unbounded on channels without ECG
          (e.g. 684.6 and -10.8), and trace(C01)/trace(C00).

        'GEVD' and 'TRACE' use all channels: they score the rhythm detected on channel i, not the
        cleanliness of channel i (a noise channel whose detected peaks fall near the true RR
        interval still scores high). Use 'AUTOCORR' or 'STACKED_BEATS' to rank the channels
        themselves.

        The R-peaks are detected with omit_close_peaks on, which removes one-sample double
        detections; the -LEGACY methods detect them as before 2026 (omit_close_peaks off).
    num_peak_det_itr : int, optional
        Number of iterations of the peak detector. Default 1.
    ranking_mode : {'ascend', 'descend'}, optional
        Sorting order of the ranking. Default 'descend'.
    plot_results : bool, optional
        Plot each channel with its detected R-peaks. Default False.

    Returns
    -------
    index : ndarray
        Signal quality index of each channel (dimensionless: a share in [0, 1] or a correlation in
        [-1, 1], see method). NaN for a channel on which the index is undefined: a flat channel
        (zero energy after mean removal, e.g. all zeros), a channel with a NaN sample, or one on
        which fewer than two R-peaks are found.
    rank : ndarray of int
        0-based channel indexes sorted by index in ranking_mode order; the channels with a NaN
        index are last in either order.
    """
    method = method or "STACKED_BEATS"
    if method not in ("STACKED_BEATS", "EVD", "GEVD", "TRACE", "AUTOCORR", "GEVD-LEGACY", "TRACE-LEGACY"):
        raise ValueError("undefined method")
    num_peak_det_itr = 1 if num_peak_det_itr is None else num_peak_det_itr
    ranking_mode = check_ranking_mode(ranking_mode, "descend")
    x = as_matrix(x)
    # Zero-mean channels, so that the products below are covariances
    x = x - np.mean(x, axis=1, keepdims=True)
    index = np.zeros(x.shape[0])
    # Omit one-sample double detections; the -LEGACY methods keep the earlier detection
    # (omit_close_peaks off)
    omit_close_peaks = method not in ("GEVD-LEGACY", "TRACE-LEGACY")
    for i in range(x.shape[0]):
        # A flat channel (no energy about its mean) or a NaN sample: no rhythm to measure
        if not np.sum(x[i] ** 2) > 0:
            index[i] = np.nan
            continue
        # R-peaks detected on channel i set the rhythm at which all methods measure the repetition
        peaks, peak_indexes = peak_det_local_search(x[i], ff / fs, None, num_peak_det_itr, None,
                                                    omit_close_peaks)
        # Fewer than two R-peaks: no pair of consecutive beats, the index is undefined
        if len(peak_indexes) < 2:
            index[i] = np.nan
            continue
        if plot_results:
            tt = np.arange(x.shape[1]) / fs
            plt.figure()
            plt.plot(tt, x[i])
            plt.plot(tt[peak_indexes], x[i, peak_indexes], "ro", markersize=14)
            plt.grid(True)
            plt.xlabel("time(s)")
            plt.ylabel("Amplitude")
            plt.title(f"channel #{i + 1}")
        # Sample pairs of equal cardiac phase in consecutive beats (periodic component analysis)
        tt0, tt1 = synchronous_phase_samples(peaks)
        A = x[:, tt0] @ x[:, tt1].T / len(tt0)  # beat-to-beat (lag one beat) covariance
        B = x[:, tt0] @ x[:, tt0].T / len(tt0)  # zero-lag covariance (EVD)
        C11 = x[:, tt1] @ x[:, tt1].T / len(tt0)  # zero-lag covariance of the later beats
        A = (A + A.T) / 2
        B = (B + B.T) / 2
        # Averaged power: |w'Aw| <= (w'Bw + w'C11w)/2 (Cauchy-Schwarz and AM-GM), so the
        # generalized eigenvalues of (A, Bavg) are in [-1, 1]
        Bavg = (B + (C11 + C11.T) / 2) / 2
        if method == "EVD":
            index[i] = _leading_share(np.linalg.eigvalsh(B))
        elif method == "GEVD":
            # Shared GEVD step (gevd_spd, default relative floor): Bavg is singular for linearly
            # dependent channels (e.g. the limb leads of a 12-lead ECG)
            index[i] = gevd_spd(A, Bavg)[1][0]
        elif method == "TRACE":
            index[i] = np.trace(A) / np.trace(Bavg)
        elif method == "AUTOCORR":
            index[i] = A[i, i] / Bavg[i, i]
        elif method == "GEVD-LEGACY":  # pre-2026 'GEVD' (unbounded)
            index[i] = _leading_share(eigh(A, B, eigvals_only=True))
        elif method == "TRACE-LEGACY":  # pre-2026 'TRACE'
            index[i] = np.trace(A) / np.trace(B)
        elif method == "STACKED_BEATS":
            # Beats of one mean RR interval (made odd for a centered window); leading eigenvalue
            # share of their Gram matrix
            width = int(mround(np.mean(np.diff(peak_indexes))))
            if width % 2 == 0:
                width += 1
            stacked, _ = event_stacker(x[i], peak_indexes, width)
            index[i] = _leading_share(np.linalg.eigvalsh(stacked @ stacked.T))
        else:
            raise ValueError("undefined method")
    # Rank the channels; an undefined (NaN) index is ranked last in either order
    return index, rank_nan_last(index, ranking_mode)
