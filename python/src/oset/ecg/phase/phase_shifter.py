"""
phase_shifter - Shifts an ECG phase signal (positive shifts are phase leads).

Revision History:
    2006: First release
    2023: Renamed from deprecated version PhaseShifting
    2026: Python port

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mmod


def phase_shifter(phasein, teta):
    """Phase shifter; used for shifting the ECG phase signal.

    Adds a constant phase shift teta to an ECG phase signal and wraps the result back to
    [-pi, pi): ``phase = mod(phasein + teta + pi, 2*pi) - pi``. Since the ECG phase (from
    ``phase_calculator``) is 0 at the R-peaks, a shifted phase moves the phase origin to
    another point of the cardiac cycle; e.g. a shift of -pi/2 moves it about a quarter of a
    beat later, together with the phase wrap (+/-pi). Typical uses are aligning the phase
    bins of phase-domain beat averaging (e.g. the half-bin shift pi/bins in
    ``ecg_den_phase_domain_gp``) and choosing where the phase origin and wrap fall within
    the beat in phase-domain processing, such as mean beat extraction and the extended
    Kalman filter of the ECG dynamical model.

    Parameters
    ----------
    phasein : array_like
        ECG phase in radians (any shape), e.g. from ``phase_calculator``.
    teta : float
        Desired phase shift in radians. teta > 0 and teta < 0 correspond to phase leads and
        phase lags, respectively.

    Returns
    -------
    phase : ndarray
        The shifted phase in [-pi, pi), same shape as phasein. A phase of exactly +pi is
        mapped to -pi, even for teta = 0.

    References
    ----------
    Sameni, R., Jutten, C., & Shamsollahi, M. B. (2008). Multichannel electrocardiogram
    decomposition using periodic component analysis. IEEE Transactions on Biomedical
    Engineering, 55(8), 1935-1940, doi:10.1109/TBME.2008.919714.

    Sameni, R., Shamsollahi, M. B., Jutten, C., & Clifford, G. D. (2007). A nonlinear
    Bayesian filtering framework for ECG denoising. IEEE Transactions on Biomedical
    Engineering, 54(12), 2172-2185, doi:10.1109/TBME.2007.897817.

    Examples
    --------
    ECG phase with its origin moved a quarter of a beat (pi/2) earlier:

    >>> phase, _ = phase_calculator(peaks)                     # doctest: +SKIP
    >>> pphase = phase_shifter(phase, np.pi / 2)               # doctest: +SKIP
    """
    # Shift and wrap back to [-pi, pi)
    return mmod(np.asarray(phasein, dtype=float) + teta + np.pi, 2 * np.pi) - np.pi
