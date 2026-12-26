"""
ecg_wave_components_nsca - One component per ECG wave (P, QRS, T) by nonstationary component analysis.

A first delineation gives, on the beat axis, the window of each wave (onset to end, in samples from the R peak).
For each wave, the samples of that window in every given beat are the active epochs theta of the wave, and NSCA
(Sameni, Jutten and Shamsollahi 2010, eq. 10, p. 3) finds the linear combination of the leads w that maximizes
E_theta{y^2} / E_t{y^2}: the generalized eigenvector of the pair (covariance over theta, covariance over the whole
record) of the largest eigenvalue. Its component y = w^T x is the projection of the leads in which the wave carries
the largest share of the energy, against the rest of the signal (the other waves, the baseline and the noise). The
leads given should be linearly independent (e.g. I, II, V1-V6 of a 12-lead ECG: the other four limb leads are
combinations of I and II and make the covariance singular). Typical use: a second delineation pass on the component
of each wave, where a low-amplitude wave (often the P wave) stands out more clearly than in any single lead. All
sample indices are 0-based.

Revision History:
    2026: First release (ecg-diagnosis project), with `keep`, the subspace (back-projected) form
    2026: Every window name is a key of the result (None for a wave not computed); a `keep` that is not finite
        raises ValueError
    2026: Calls nsca (renamed from nonstationary_component_analysis; its shared GEVD regularizes a rank-deficient
        covariance; results unchanged otherwise)
    2026 (v5.1.0): a `keep` that is not an integer from 0 to the number of leads raises ValueError (a larger one
        was clipped silently and a negative one dropped components from the end)

Authors:
    Reza Sameni, 2026

References:
    Sameni R, Jutten C, Shamsollahi MB. A deflation procedure for subspace decomposition. IEEE Transactions on Signal
    Processing 2010;58(4):2363-2374. doi:10.1109/TSP.2009.2037353 (eq. 10, p. 3: the NSCA objective
    E_theta{y^2} / E_t{y^2}; pages cited as "p. N" are PDF page indices).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.bss.nonstationary.nsca import nsca


def ecg_wave_components_nsca(x, r_peaks, windows, min_samples=None, keep=None):
    """The first NSCA component of each wave of the ECG.

    For each wave, the active epochs are the samples of its window around every R peak (inside the record); NSCA
    against the whole record gives the projection of the leads with the largest share of the wave's energy (see the
    module docstring for the method).

    Parameters
    ----------
    x : array_like, shape (leads, samples)
        Linearly independent leads (baseline removed), any unit.
    r_peaks : array_like of int
        The beats' alignment samples (R peaks), 0-based, vector.
    windows : dict
        wave name -> (start, end): the wave's window in samples relative to the R peak (inclusive); None skips it.
    min_samples : int, optional
        Fewest active samples for a wave (count). Default (None): 2 x the number of leads, so that the epoch
        covariance has full rank.
    keep : int, optional
        Also return "x", the leads back-projected from the first `keep` components alone (the others set to zero):
        x_w = A[:, :keep] y[:keep], a subspace filter of the leads for the wave (as in PCA denoising, here with the
        wave's NSCA components). Default None (none; 0 is also none). A `keep` that is not finite (NaN, inf), not
        an integer, negative or larger than the number of leads raises ValueError.

    Returns
    -------
    dict
        wave name -> dict with keys
        "y": the component in the units of x, shape (samples,);
        "w": the row of W, shape (leads,);
        "a": its column of the mixing matrix A, shape (leads,);
        "eig": the generalized eigenvalues, descending, shape (leads,); eig[0] is the ratio maximized;
        "x": (with `keep`) leads x samples.
        Every name of `windows` is a key: a wave skipped (window None or empty) or without enough active samples maps
        to None (the key set is fixed). The component is scaled by max|a|: it is the back-projection of the
        component in the lead where its mixing weight is largest in magnitude (up to the sign of that weight), in the
        units of x, so that amplitude thresholds on the largest lead keep their meaning.

    References
    ----------
    Sameni R, Jutten C, Shamsollahi MB. A deflation procedure for subspace decomposition. IEEE Transactions on Signal
    Processing 2010;58(4):2363-2374. doi:10.1109/TSP.2009.2037353
    """
    # A NaN or inf keep has no meaning as a number of components.
    if keep is not None and not np.isfinite(keep):
        raise ValueError(f"ecg_wave_components_nsca: keep must be a finite count, got {keep}")
    x = np.asarray(x, dtype=float)
    if x.ndim != 2:
        raise ValueError("x must be leads x samples")
    nl, n = x.shape
    # The number of components kept is a count from 0 to the number of leads.
    if keep is not None and (keep != int(keep) or not 0 <= keep <= nl):
        raise ValueError(f"ecg_wave_components_nsca: keep must be an integer from 0 to the number of leads ({nl}), "
                         f"got {keep}")
    r = np.asarray(r_peaks, dtype=int).ravel()
    # Fewest active samples (count): twice the number of leads, so that the epoch covariance has full rank.
    need = 2 * nl if min_samples is None else int(min_samples)
    out = {}
    # The reference covariance is over the whole record.
    every = np.arange(n)
    for name, win in windows.items():
        # Every name is a key; None until the wave is computed.
        out[name] = None
        if win is None:
            continue
        a, b = int(win[0]), int(win[1])
        if b < a:  # an empty window skips the wave
            continue
        # Active epochs theta: the window around every R peak, clipped to the record; overlapping windows count once.
        idx = (r[:, None] + np.arange(a, b + 1)[None, :]).ravel()
        idx = np.unique(idx[(idx >= 0) & (idx < n)])
        if idx.size < need:
            continue
        # Generalized eigendecomposition (epoch covariance against the record's); components in descending order.
        y, W, A, _, _, lam = nsca(x, idx, every)
        # First component, scaled by the largest magnitude of its mixing weights (max|a|): its back-projection, up to
        # sign, in the lead where that weight is largest (the units of x).
        col = A[:, 0]
        out[name] = {"y": y[0] * np.max(np.abs(col)), "w": W[0], "a": col, "eig": lam}
        # Subspace filter: the leads rebuilt from the first `keep` components only.
        if keep:
            k = int(keep)
            out[name]["x"] = A[:, :k] @ y[:k]
    return out
