"""
phase_calculator - ECG phase from a set of R-peaks (linear phase between beats;
R-peaks at phase 0).

Revision History:
    2006: First release
    2023: Renamed from deprecated version PhaseCalculation
    2026: Python port

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import colon, mmod


def phase_calculator(peaks):
    """ECG phase calculation from a given set of R-peaks.

    Assigns to every sample a cardiac phase that grows linearly in time from 0 at one R-peak
    to 2*pi at the next, so that each beat, whatever its RR interval, spans one full phase
    cycle. In an RR interval of m samples the phase step is 2*pi/m per sample. Before the
    first and after the last R-peak, the phase is extrapolated with the step of the first
    and the last RR interval, respectively. The result is wrapped to (-pi, pi], placing the
    R-peaks at phase 0 and the beat boundary (the midpoint of each RR interval) at +/-pi.

    The phase acts as a time-warping of the beats: samples of equal phase in different beats
    are taken as the same point of the cardiac cycle (a linear model of the beat-to-beat
    change in the RR interval). It is the phase used by the ECG dynamical model and the
    extended Kalman filter (Sameni et al., 2007), by periodic component analysis (Sameni et
    al., 2008) and by the OSET phase-domain beat averaging, denoising and modelling
    functions.

    Parameters
    ----------
    peaks : array_like
        R-peak impulse train (vector of length N, any orientation; nonzero at the R-peaks,
        at least two R-peaks).

    Returns
    -------
    phase : ndarray
        Phase in radians (length N), in (-pi, pi]. The R-peaks are located at phase = 0.
    phasepos : ndarray
        The same phase in [0, 2*pi) (length N). The R-peaks are again located at
        phasepos = 0.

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
    Cardiac phase of an ECG sampled at fs = 500 Hz, R-peaks from a peak detector (one
    -pi..pi cycle per beat, 0 at the R-peaks):

    >>> peaks, _ = peak_det_simple(ecg, 1.2 / 500, 1)          # doctest: +SKIP
    >>> phase, _ = phase_calculator(peaks)                     # doctest: +SKIP
    """
    peaks = np.asarray(peaks).ravel()
    N = len(peaks)
    pp = np.zeros(N)
    # Linear phase from 2*pi/m just after each R-peak to 2*pi at the next one (m: RR interval in samples)
    I = np.flatnonzero(peaks)
    for i in range(len(I) - 1):
        m = I[i + 1] - I[i]
        pp[I[i] + 1:I[i + 1] + 1] = colon(2 * np.pi / m, 2 * np.pi / m, 2 * np.pi)
    # Before the first R-peak: extrapolated backwards with the step of the first RR interval
    m = I[1] - I[0]
    L = I[0] + 1
    pp[:I[0] + 1] = colon(2 * np.pi - (L - 1) * 2 * np.pi / m, 2 * np.pi / m, 2 * np.pi)
    # After the last R-peak: extrapolated forwards with the step of the last RR interval
    m = I[-1] - I[-2]
    L = N - I[-1] - 1
    pp[I[-1] + 1:] = colon(2 * np.pi / m, 2 * np.pi / m, L * 2 * np.pi / m)
    # 2*pi at the R-peaks becomes 0; the extrapolated parts are wrapped into [0, 2*pi)
    pp = mmod(pp, 2 * np.pi)
    # Shift (pi, 2*pi) down by 2*pi to get the phase in (-pi, pi]
    phase = np.where(pp > np.pi, pp - 2 * np.pi, pp)
    return phase, pp
