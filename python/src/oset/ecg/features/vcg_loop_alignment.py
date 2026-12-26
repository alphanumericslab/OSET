"""
vcg_loop_alignment - Beat-to-beat VCG loop alignment by time shift, rotation and scaling (Sornmo 1998).

    aligned, tau, alpha, Q, residual, theta, euler = vcg_loop_alignment(vcg, centers, seg_len, max_shift)

Each observed loop segment Y (L leads x N samples, N = seg_len) is modeled as Y = alpha Q Y_R J_tau + W
(Sornmo 1998, eqs. 1-2): Y_R is a reference loop of N + 2 Delta samples (Delta = max_shift), J_tau selects N of
its samples shifted by tau = -Delta, ..., Delta samples, Q is an L x L orthonormal matrix, alpha a scale and W
noise. For each tau of the grid, Q = U V^T, with U S V^T the SVD of Y (Y_R J_tau)^T (the orthogonal Procrustes
solution, eqs. 12-15), alpha = tr((Y_R J_tau)^T Q^T Y) / tr((Y_R J_tau)^T Y_R J_tau) (eq. 16), and the residual
||Y - alpha Q Y_R J_tau||_F is computed; the tau with the smallest residual is kept (eq. 17), the first one on a
tie. The aligned loop is the observed window mapped onto the reference with the inverse transformation,
(1 / alpha) Q^T Y~ J_(-tau), Y~ being the observed window of N + 2 Delta samples (the dual form, eqs. 18 and 22).

As in Sornmo (1998), Q is by default only constrained to be orthonormal (Q^T Q = I), so it may include a
reflection (det Q = -1); Sornmo (Sec. V) notes that this may give erroneous 180-degree rotations in serial
analysis. With proper_rotation=True, Q is constrained to a rotation (det Q = +1) by the Kabsch correction: the
sign of the last singular vector is flipped when det(U V^T) = -1, Q = U diag(1, ..., 1, det(U V^T)) V^T, the
least-squares rotation (Kabsch 1976). The rotation angles theta and euler are only defined for a rotation of
three leads (det Q = +1, L = 3); they are NaN otherwise.

The per-beat parameters (tau, alpha, the rotation angles and the residual) describe the beat-to-beat variation
of the loop: respiration rotates and scales the loop (Sornmo 1998), and the series of rotation angles is used to
estimate the respiratory frequency (Bailon et al. 2006).

Revision History:
    2005: First release (legacy example testVCGLoopAlignment, Reza Sameni)
    2026: Toolbox function (MATLAB and Python), from the example code; proper-rotation option and rotation angles
    2026: A window with a non-finite sample gives NaN outputs and stays out of the default reference (the SVD
        failed on it, and a single NaN sample stopped the whole record)
    2026 (v5.1.0): A shift whose residual is not finite (the reference columns it selects are all zero) is
        skipped, as in MATLAB (the first shift was kept, so one such shift gave NaN for every beat); a segment
        with no usable shift has NaN in every output (MATLAB stopped with an undefined variable)

Authors:
    Reza Sameni, 2005-2026

References:
    L. Sornmo, Vectorcardiographic loop alignment and morphologic beat-to-beat variability, IEEE Trans Biomed Eng
    1998;45(12):1401-1413, doi:10.1109/10.730434.
    M. Astrom, E. Carro Santos, L. Sornmo, P. Laguna, B. Wohlfart, Vectorcardiographic loop alignment and the
    measurement of morphologic beat-to-beat variability in noisy signals, IEEE Trans Biomed Eng
    2000;47(4):497-506, doi:10.1109/10.828149.
    R. Bailon, L. Sornmo, P. Laguna, A robust method for ECG-based estimation of the respiratory frequency during
    stress testing, IEEE Trans Biomed Eng 2006;53(7):1273-1285, doi:10.1109/TBME.2006.871888.
    W. Kabsch, A solution for the best rotation to relate two sets of vectors, Acta Crystallogr A
    1976;32(5):922-923, doi:10.1107/S0567739476001873.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def vcg_loop_alignment(vcg, centers, seg_len, max_shift, reference=None, proper_rotation=False):
    """Align the loop segments of a VCG to a reference loop by time shift, rotation and scaling (Sornmo 1998).

    Parameters
    ----------
    vcg : array_like
        VCG, L leads x T samples (L >= 2; e.g. the Frank leads X, Y, Z; any amplitude unit, e.g. mV).
    centers : array_like
        Segment centers (e.g. the R-peaks), 0-based sample indexes, K values (any orientation). The window of
        segment k spans the samples centers[k] - seg_len // 2 - max_shift to centers[k] - seg_len // 2 +
        seg_len + max_shift - 1; its central seg_len samples are the segment.
    seg_len : int
        Segment length N (samples), e.g. the QRS duration times fs.
    max_shift : int
        Largest time shift Delta (samples, >= 0); the shifts tau = -max_shift, ..., max_shift are searched.
    reference : array_like, optional
        Reference loop, L x (seg_len + 2 max_shift) (units of vcg). Default None (or empty): the mean of the
        windows of all the segments that lie inside the record.
    proper_rotation : bool, optional
        True constrains Q to a rotation (det Q = +1, Kabsch correction). Default False: orthonormal Q, as in
        Sornmo (1998).

    Returns
    -------
    aligned : ndarray
        Aligned segments, L x N x K (units of vcg): each window mapped onto the reference,
        (1 / alpha) Q^T window J_(-tau).
    tau : ndarray
        Time shifts (samples), K values; divide by fs for seconds.
    alpha : ndarray
        Scales (unitless), K values.
    Q : ndarray
        Orthonormal (or rotation) matrices, L x L x K (unitless).
    residual : ndarray
        Fit residuals ||Y - alpha Q Y_R J_tau||_F, K values (units of vcg).
    theta : ndarray
        Rotation angles (rad, 0 to pi), arccos((tr Q - 1) / 2), K values; NaN unless det Q = +1 and L = 3.
    euler : ndarray
        Angles (rad) about the X, Y and Z axes, 3 x K, with Q = R_x(phi_x) R_y(phi_y) R_z(phi_z) (R_a: the
        right-handed rotation about axis a; phi_y in [-pi/2, pi/2]); NaN unless det Q = +1 and L = 3.
        A segment whose window leaves the record or contains a non-finite sample (NaN, Inf) has NaN in every
        output (and is not averaged into the default reference). A shift at which the reference samples are
        all zero has no scale (0/0) and is skipped; a segment for which no shift gives a finite residual (e.g.
        an all-zero reference) has NaN in every output.

    Raises
    ------
    ValueError
        vcg is not a matrix of at least two leads, seg_len or max_shift is not a valid sample count, a center is
        not an integer, the reference has the wrong size, or no window lies inside the record (default
        reference).

    Examples
    --------
    Align the QRS loops (100 ms, shifts up to 10 ms) of a Frank-lead VCG at 1 kHz around its R-peaks:

    >>> aligned, tau, alpha, Q, res, theta, euler = vcg_loop_alignment(vcg, rpeaks, 100, 10)  # doctest: +SKIP
    """
    x = np.asarray(vcg, dtype=float)
    if x.ndim != 2 or x.shape[0] < 2:
        raise ValueError("vcg must be a matrix of L >= 2 leads x T samples")
    num_leads, num_samples = x.shape
    c = np.asarray(centers, dtype=float).ravel()
    if np.any(c != np.round(c)):
        raise ValueError("centers must be integer sample indexes")
    c = c.astype(int)
    if int(seg_len) != seg_len or seg_len < 1:
        raise ValueError("seg_len must be a positive integer (samples)")
    if int(max_shift) != max_shift or max_shift < 0:
        raise ValueError("max_shift must be a non-negative integer (samples)")
    n, d = int(seg_len), int(max_shift)
    w = n + 2 * d  # window length (samples)
    starts = c - n // 2 - d
    valid = (starts >= 0) & (starts + w <= num_samples)
    # A window with a missing (non-finite) sample is not aligned (NaN outputs), and not averaged into the reference
    valid = np.array([bool(v and np.all(np.isfinite(x[:, s:s + w]))) for s, v in zip(starts, valid)], dtype=bool)
    windows = [x[:, s:s + w] if v else None for s, v in zip(starts, valid)]
    if reference is None or np.size(reference) == 0:
        if not np.any(valid):
            raise ValueError("no window lies inside the record")
        ref = np.mean([win for win in windows if win is not None], axis=0)
    else:
        ref = np.asarray(reference, dtype=float)
        if ref.shape != (num_leads, w):
            raise ValueError(f"reference must be {num_leads} x {w} (leads x seg_len + 2 max_shift)")

    k_seg = len(c)
    aligned = np.full((num_leads, n, k_seg), np.nan)
    tau = np.full(k_seg, np.nan)
    alpha = np.full(k_seg, np.nan)
    Q = np.full((num_leads, num_leads, k_seg), np.nan)
    residual = np.full(k_seg, np.nan)
    theta = np.full(k_seg, np.nan)
    euler = np.full((3, k_seg), np.nan)
    for k, win in enumerate(windows):
        if win is None:
            continue
        y = win[:, d:d + n]  # the segment
        best = None
        for t in range(-d, d + 1):
            r = ref[:, d + t:d + t + n]  # Y_R J_tau
            q = _procrustes(y @ r.T, proper_rotation)
            with np.errstate(divide="ignore", invalid="ignore"):
                a = np.sum((q @ r) * y) / np.sum(r * r)
            e = np.sqrt(np.sum((y - a * q @ r) ** 2))
            # a shift without a finite residual (all-zero reference samples: a = 0/0) is not a candidate
            if np.isfinite(e) and (best is None or e < best[0]):
                best = (e, t, q, a)
        if best is None:
            continue  # no usable shift: every output of this segment stays NaN
        residual[k], t, q, a = best
        tau[k], Q[:, :, k], alpha[k] = t, q, a
        # Dual form: the window mapped onto the reference, (1 / alpha) Q^T Y~ J_(-tau)
        aligned[:, :, k] = (q.T @ win[:, d - t:d - t + n]) / a
        if num_leads == 3 and np.linalg.det(q) > 0:
            theta[k] = np.arccos(np.clip((np.trace(q) - 1) / 2, -1.0, 1.0))
            euler[:, k] = [np.arctan2(-q[1, 2], q[2, 2]), np.arcsin(np.clip(q[0, 2], -1.0, 1.0)),
                           np.arctan2(-q[0, 1], q[0, 0])]
    return aligned, tau, alpha, Q, residual, theta, euler


def _procrustes(m, proper_rotation):
    """Orthonormal (or rotation) Q maximizing tr(Q^T m): U V^T of the SVD of m, Kabsch-corrected if asked."""
    u, _, vt = np.linalg.svd(m)
    if proper_rotation and np.linalg.det(u @ vt) < 0:
        u = u.copy()
        u[:, -1] = -u[:, -1]  # flip the last singular vector: Q = U diag(1, ..., 1, -1) V^T
    return u @ vt
