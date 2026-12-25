"""
ecg_hjorth_features - Hjorth parameters (activity, mobility, complexity) of a single-lead ECG.

Revision History:
    2026: First release
    2026: Mobility reported in Hz (divided by 2*pi; it was the RMS angular frequency in rad/s
        labelled 'Hz'; former values are 2*pi times the new ones); activity unit label 'uV^2'

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi, Reza Sameni, 2026
    Reza Sameni, 2026: Python port

Reference:
    B. Hjorth, "EEG analysis based on time domain properties," Electroencephalography and Clinical
    Neurophysiology, vol. 29, no. 3, pp. 306-310, 1970, doi:10.1016/0013-4694(70)90143-4.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import round_digits, var


def ecg_hjorth_features(data, fs):
    """Hjorth parameters (activity, mobility, complexity) of a single-lead ECG.

    Hjorth's time-domain descriptors of a signal x(t), computed from the variances of the signal and
    of its first and second derivatives (finite differences scaled by fs, i.e. per second)::

        activity   = var(x)                              (signal power)
        mobility   = sqrt(var(x') / var(x)) / (2*pi)     (RMS frequency, Hz)
        complexity = sqrt(var(x'') / var(x')) / sqrt(var(x') / var(x))

    By Parseval's theorem, var(x') = integral of (2 pi f)^2 S(f) df for the power spectrum S(f), so
    sqrt(var(x')/var(x)) is the RMS angular frequency (rad/s) of the signal, 2 pi times its RMS
    frequency sqrt(integral f^2 S(f) df / integral S(f) df) in Hz. Mobility is reported in Hz
    (Hjorth's mobility divided by 2 pi). Complexity, a ratio of two such frequencies, does not
    depend on this choice; it measures how much the spectrum spreads around the RMS frequency (1 for
    a pure sinusoid, larger for broadband or irregular signals). On
    an ECG, a regular rhythm with a stable beat morphology gives a stable mobility and complexity,
    while noise and morphology changes raise the complexity.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, microvolts).
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    feature_vec : ndarray
        [activity, mobility, complexity], rounded to 3 decimals (activity in uV^2; mobility, the RMS
        frequency, in Hz; complexity dimensionless). Mobility and complexity are NaN when the signal or its first
        derivative has zero variance (a constant signal or a linear ramp); infinite values are set to NaN.
    feature_info : dict
        'names', 'units' and 'description' lists of 3 strings.

    Notes
    -----
    The derivatives are scaled by fs, as in Hjorth's definition, so the mobility is independent of
    the sampling rate (implementations without fs give it per sample, i.e. fs times smaller). For a
    sinusoid of frequency f (Hz) the mobility equals f, up to the finite-difference error
    (2 fs sin(pi f / fs) / (2 pi) instead of f, e.g. 4.9992 for 5 Hz at fs = 500 Hz). Hjorth's
    original mobility (rad/s) is 2 pi times the value returned here.

    Variances are unbiased (N - 1), as MATLAB ``var``.

    References
    ----------
    B. Hjorth, "EEG analysis based on time domain properties," Electroencephalography and Clinical
    Neurophysiology, vol. 29, no. 3, pp. 306-310, 1970.

    Examples
    --------
    Hjorth parameters of lead II of an ECG sampled at 500 Hz (microvolts):

    >>> feature_vec, feature_info = ecg_hjorth_features(ecg_uv[1], 500.0)  # doctest: +SKIP
    """
    x = np.asarray(data, dtype=float).ravel()
    # First and second derivatives by finite differences, in units per second
    dx = fs * np.diff(x)
    ddx = fs * np.diff(dx)
    # Variances of the signal (activity) and of its derivatives
    xv, dv, ddv = var(x), var(dx), var(ddx)
    # Mobility and complexity; undefined (NaN) for a constant signal or derivative
    if xv == 0 or dv == 0:
        mob = com = np.nan
    else:
        omega = np.sqrt(dv / xv)  # RMS angular frequency (rad/s)
        com = np.sqrt(ddv / dv) / omega  # complexity
        mob = omega / (2 * np.pi)  # mobility: RMS frequency (Hz)
    vec = round_digits([xv, mob, com], 3)
    vec[np.isinf(vec)] = np.nan
    info = {"names": ["Activity", "Mobility", "Complexity"],
            "units": ["uV^2", "Hz", "scalar"],
            "description": ["Hjorth parameters: Activity",
                            "Hjorth parameters: Mobility (RMS frequency)",
                            "Hjorth parameters: Complexity"]}
    return vec, info
