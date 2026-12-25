"""
ecg_beat_fitter_gmm_auto_segments - Automatic fit of Gaussian kernels to an ECG beat, with initial
kernels placed by six rules on the segments between zero crossings.

Revision History:
    2010: First release (MATLAB file ECGBeatFitterAuto0.m).
    2026: Renamed from ECGBeatFitterAuto0; fitted by ecg_beat_fitter_gmm; Python port. Segment
        energy threshold as an input (min_segment_energy), default 0.002 of the beat energy
        instead of 0.0002. Rules whose fit is singular are skipped (rank_tol). The deprecated
        MATLAB ECGBeatFitterAuto0 keeps the legacy threshold and selection.
    2026: Rule 6 places two kernels (quarter and half points) on an off-center segment, as in the
        original; an earlier 2026 revision had added the three-quarter point, which made rule 6
        identical to rule 5 there.

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import mround
from oset.ecg.modeling.ecg_beat_fitter_gmm import ecg_beat_fitter_gmm
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window


def ecg_beat_fitter_gmm_auto_segments(ecg_mean, phase, min_segment_energy=0.002, rank_tol=None):
    """Automatic fit of Gaussian kernels to an ECG beat, with six kernel placement rules.

    The beat is smoothed (moving average over 5 samples) and divided at its zero crossings
    (sign changes of the smoothed beat; the first and last samples are segment ends too). Each
    segment between consecutive zero crossings is a monophasic wave or part of one. In every
    segment holding at least min_segment_energy of the beat energy, six rules place initial
    kernels. A segment is "off-center" when the sample of its largest absolute value is farther
    than floor(w/10) samples from its middle (w: segment length), i.e. the wave is skewed:

    1. the middle of the segment;
    2. the peak (largest absolute value) of the segment;
    3. off-center: two kernels, one third of the segment from each end; otherwise the peak;
    4. off-center: the peak and the middle; otherwise the peak;
    5. off-center: the quarter, half and three-quarter points of the segment; otherwise the
       peak;
    6. off-center: the quarter and half points of the segment (two kernels); otherwise two
       kernels a quarter segment before and after the peak (clipped to the segment).

    Each rule is fitted by ecg_beat_fitter_gmm (unbounded Levenberg-Marquardt fit; initial
    amplitude = smoothed beat at the kernel center, width 0.01 rad), and the rule with the
    smallest model error among the non-singular fits is kept.

    The energy threshold keeps the kernels on the waves. Below about 0.002 of the beat energy, the
    segments between the zero crossings of the noise also receive kernels (tens of them on a noisy
    beat); the fit is then over-parameterised and ill-posed (singular Levenberg-Marquardt system),
    and its parameters depend on the linear-algebra library (MATLAB and NumPy differ).

    A fit is singular when the Jacobian of the model at the fitted parameters has a smallest over
    largest singular value below rank_tol: its parameters are then not unique (e.g. two kernels
    merged, or a kernel so wide that it is a constant), and they depend on the linear-algebra
    library. The rule with the most kernels usually has the smallest error and is often singular;
    such rules are skipped. When every rule is singular, the smallest error is kept and a
    RuntimeWarning is issued.

    Parameters
    ----------
    ecg_mean : array_like
        ECG beat (vector, any orientation; any amplitude unit, e.g. mV), e.g. from
        avg_beat_calculator_phase_domain; the baseline is assumed removed (zero crossings delimit
        the waves).
    phase : array_like
        Cardiac phase (rad) of each sample of the beat (same length).
    min_segment_energy : float, optional
        Smallest energy of a segment between zero crossings, as a fraction of the beat energy,
        for the segment to receive kernels. Default 0.002 (the legacy ECGBeatFitterAuto0 used
        0.0002).
    rank_tol : float, optional
        Smallest singular value ratio of the Jacobian (see ecg_beat_fitter_gmm, info
        'jacobian_sv_ratio') for a fit to be kept. Default (None): sqrt(eps), about 1.5e-8.
        0 keeps every fit (the legacy selection of ECGBeatFitterAuto0).

    Returns
    -------
    params : ndarray
        Fitted parameters [alpha_1..L, b_1..L, theta_1..L]: amplitudes (unit of ecg_mean),
        widths (rad) and centers (rad).
    model : ndarray
        Fitted model of the smoothed beat (unit of ecg_mean).
    error_pct : float
        Model error percentage with respect to the smoothed beat.
    approach : int
        Kernel placement rule kept (1 to 6).

    References
    ----------
    P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
    generating synthetic electrocardiogram signals," IEEE Transactions on Biomedical
    Engineering, vol. 50, no. 3, pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.

    R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
    framework for ECG denoising," IEEE Transactions on Biomedical Engineering, vol. 54, no. 12,
    pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.
    """
    if min_segment_energy is None:
        min_segment_energy = 0.002
    if rank_tol is None:
        rank_tol = np.sqrt(np.finfo(float).eps)  # numerical rank: singular values below sqrt(eps) are lost in rounding
    # Smoothed beat; segments are delimited by its sign changes
    x = np.asarray(ecg_mean, dtype=float).ravel()
    phase = np.asarray(phase, dtype=float).ravel()
    bins = len(x)
    sm = np.ravel(baseline_sliding_window(x, 5, "mn"))
    # lp[r, n] = 1 when rule r + 1 places a kernel at 1-based sample n
    lp = np.zeros((6, bins + 1))  # 1-based columns
    prd = np.concatenate([[1.0], sm[:-1] * sm[1:]])
    prd[0] = -1  # the beat ends are segment ends
    prd[-1] = -1
    II = np.flatnonzero(prd <= 0) + 1
    S = np.sum(sm ** 2)
    for j in range(len(II) - 1):
        indj = np.arange(II[j], II[j + 1] + 1)
        seg = sm[indj - 1]
        # Low-energy segments (noise between zero crossings) get no kernels.
        if np.sum(seg ** 2) < min_segment_energy * S:
            continue
        w = len(indj)
        maxj = int(np.argmax(np.abs(seg))) + 1
        # Skewed wave: its peak is farther than a tenth of the segment from the middle
        off = abs(maxj - w / 2) > np.floor(w / 10)
        mid = int(mround((indj[0] + indj[-1]) / 2))
        s0 = indj[0] - 1
        lp[0, mid] = 1  # rule 1: middle of the segment
        lp[1, maxj + s0] = 1  # rule 2: peak of the segment
        # Rules 3 to 6 for a skewed wave: thirds; peak and middle; quarter, half and three-quarter
        # points (rule 5); quarter and half points (rule 6: the original's three-quarter line wrote
        # to the row of rule 5, which already had it)
        if off:
            lp[2, s0 + int(np.ceil(w / 3))] = 1
            lp[2, indj[-1] - int(np.ceil(w / 3))] = 1
            lp[3, s0 + maxj] = 1
            lp[3, mid] = 1
            for c in (int(np.ceil(w / 4)), int(np.ceil(w / 2)), int(np.ceil(3 * w / 4))):
                lp[4, s0 + c] = 1
            for c in (int(np.ceil(w / 4)), int(np.ceil(w / 2))):
                lp[5, s0 + c] = 1
        # Symmetric wave: the peak (rules 3 to 5), a quarter segment either side of it (rule 6)
        else:
            lp[2, s0 + maxj] = 1
            lp[3, s0 + maxj] = 1
            lp[4, s0 + maxj] = 1
            lp[5, max(s0 + maxj - int(np.ceil(w / 4)), indj[0])] = 1
            lp[5, min(s0 + maxj + int(np.ceil(w / 4)), indj[-1])] = 1
    # Fit each rule from its kernels (amplitude = smoothed beat, width 0.01 rad) and record
    # whether the fit is singular
    models = np.zeros((6, bins))
    er = np.full(6, np.inf)
    singular = np.zeros(6, dtype=bool)
    prm = [None] * 6
    for i in range(6):
        I = np.flatnonzero(lp[i, 1:])
        if len(I) == 0:
            continue
        p0 = np.concatenate([sm[I], 0.01 * np.ones(len(I)), phase[I]])
        prm[i], models[i], er[i], info = ecg_beat_fitter_gmm(sm, phase, p0)
        singular[i] = info["jacobian_sv_ratio"] < rank_tol
    # Smallest error among the non-singular fits; all singular: smallest error, with a warning.
    er_kept = np.where(singular, np.inf, er)
    if np.all(np.isinf(er_kept)) and np.any(np.isfinite(er)):
        warnings.warn("ecg_beat_fitter_gmm_auto_segments: every kernel placement rule gives a singular fit; "
                      "the smallest error is kept and its parameters are not unique", RuntimeWarning, stacklevel=2)
        er_kept = er
    best = int(np.argmin(er_kept))
    return prm[best], models[best], er[best], best + 1
