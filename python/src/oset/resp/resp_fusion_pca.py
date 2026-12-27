"""
resp_fusion_pca - Fusion of the respiration estimates of several channels by their first principal component.

Revision History:
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the channel with the largest
        loading sets the sign when no reference channel is given or the reference is rejected.
    2026 (v5.1.1): The common samples are those of the channels used only; the gaps of a
        rejected channel no longer give NaN.

Authors:
    Masoud Nateghi, 2026
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def resp_fusion_pca(resp, reference=None, min_valid=0.8):
    """Fusion of the respiration estimates of several channels by their first principal component.

    Respiration is common to the channels (for example the estimates of ``resp_est_ecg`` on
    several ECG leads), while the estimation errors are mostly specific to each channel. The
    channels are standardized (zero mean, unit variance), so that the electrode gains do not set
    the weights, and their first principal component, the linear combination of largest
    variance, is returned as the common respiration.

    Parameters
    ----------
    resp : array_like, shape (channels, samples)
        Respiration estimates of the channels on a common time base (any unit, which may differ
        between the channels); NaN where missing.
    reference : int, optional
        Channel (0-based) that sets the sign of the output, which the principal component
        analysis leaves arbitrary: the output correlates positively with it. Default (None), or
        when this channel is rejected: the channel with the largest absolute loading.
    min_valid : float, optional
        Minimum fraction of valid (not NaN) samples for a channel to be used, 0 to 1. Default
        0.8. A channel without any valid sample is never used.

    Returns
    -------
    pc1 : ndarray, shape (samples,)
        Fused respiration (no unit; unit variance; NaN at the samples where one of the channels
        used is missing).
    explained : float
        Fraction of the variance of the standardized channels explained by the component (0 to
        1): near 1/channels when the channels have nothing in common.
    channels : ndarray of int
        Channels used (0-based): those with enough valid samples and a nonzero variance, also
        over the samples at which all the channels used are valid.

    Raises
    ------
    ValueError
        When fewer than two channels can be used, or fewer than three samples are valid in all
        of them.

    References
    ----------
    Jolliffe IT. Principal Component Analysis (2nd ed.). New York, NY: Springer, 2002,
    doi:10.1007/b98835.

    Examples
    --------
    >>> import numpy as np
    >>> t = np.arange(600) / 10
    >>> r = np.sin(2 * np.pi * 0.25 * t)
    >>> pc1, explained, channels = resp_fusion_pca(np.vstack([r, -2 * r, 0.5 * r]), reference=0)
    >>> bool(np.allclose(pc1, r / r.std(ddof=1))), round(explained, 6), channels.tolist()
    (True, 1.0, [0, 1, 2])
    """
    resp = np.asarray(resp, dtype=float)
    if resp.ndim != 2:
        raise ValueError("resp must be a matrix (channels x samples)")
    if not 0 <= min_valid <= 1:
        raise ValueError("min_valid must be between 0 and 1")
    ok = np.isfinite(resp)

    # Reject the channels that are mostly missing or constant
    channels = np.array([c for c in range(resp.shape[0])
                         if ok[c].any() and ok[c].mean() >= min_valid and np.ptp(resp[c, ok[c]]) > 0], dtype=int)
    if channels.size < 2:
        raise ValueError("at least two valid channels are required")

    # PCA needs complete samples: keep the times at which all these channels are valid. A channel
    # that is constant over them is rejected, and its gaps no longer count for the others
    while True:
        cols = ok[channels].all(axis=0)
        x = resp[np.ix_(channels, cols)]
        keep = np.ptp(x, axis=1) > 0 if x.shape[1] else np.zeros(channels.size, dtype=bool)
        if keep.all():
            break
        channels = channels[keep]
    if channels.size < 2 or x.shape[1] < 3:
        raise ValueError("not enough jointly valid samples or channels")

    # Unit variance per channel, so that the electrode gains do not set the weights
    z = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, ddof=1, keepdims=True)

    # First right singular vector: the time course common to the channels
    u, s, vt = np.linalg.svd(z, full_matrices=False)
    pc = vt[0]
    load = u[:, 0]

    # Fix the arbitrary sign of the component with the reference channel
    k = np.flatnonzero(channels == reference) if reference is not None else np.array([], dtype=int)
    ref = k[0] if k.size else np.argmax(np.abs(load))
    if pc @ z[ref] < 0:
        pc = -pc
    pc1 = np.full(resp.shape[1], np.nan)
    pc1[cols] = pc / pc.std(ddof=1)
    return pc1, float(s[0] ** 2 / np.sum(s ** 2)), channels
