"""
ecg_beat_fitter_gmm_optimize - Fit Gaussian kernels in the phase domain to an ECG beat, starting from
kernels centered at given samples.

Revision History:
    2010: First release (MATLAB ECGOptimizeModel).
    2026: Renamed from ECGOptimizeModel; fitted by ecg_beat_fitter_gmm; Python port (0-based
        indexes).

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling.ecg_beat_fitter_gmm import ecg_beat_fitter_gmm


def ecg_beat_fitter_gmm_optimize(x, indexes, phase):
    """Fit Gaussian kernels in the phase domain to an ECG beat, starting from given samples.

    Turns a set of candidate samples (e.g. wave peaks or zero crossings of the beat) into an
    initial phase-domain Gaussian mixture model and fits it. One kernel is initialized at each
    sample index: amplitude x[i], width 0.01 rad (a narrow kernel that the fit widens as
    needed) and center phase[i]. The kernels are fitted by ecg_beat_fitter_gmm
    (Levenberg-Marquardt), with every parameter bounded within +/-2 of its initial value
    (amplitude units for alpha, rad for b and theta), which keeps each kernel near the wave it
    was placed on. This is the inner fit of ecg_beat_fitter_gmm_auto.

    Parameters
    ----------
    x : array_like
        ECG beat (vector; any amplitude unit).
    indexes : array_like of int
        0-based sample indexes of the initial kernel centers.
    phase : array_like
        Cardiac phase (rad) of each sample of x (same length).

    Returns
    -------
    params : ndarray
        Fitted parameters [alpha_1..L, b_1..L, theta_1..L] (L = len(indexes)): amplitudes (units of
        x), widths (rad) and centers (rad).
    model : ndarray
        The fitted model (1-D; units of x).
    error_pct : float
        Model error percentage (%), 100*mean((x - model)**2)/mean(x**2).

    Notes
    -----
    - The bounds allow negative widths; only b**2 enters the model.
    - Repeated indexes give identical kernels, whose parameters are then not unique.

    References
    ----------
    P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
    generating synthetic electrocardiogram signals," IEEE Transactions on Biomedical
    Engineering, vol. 50, no. 3, pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.

    Examples
    --------
    Kernels started at the P, R and T peaks of a synthetic beat:

    >>> import numpy as np
    >>> from oset.ecg.modeling.ecg_gen_from_phase import ecg_gen_from_phase
    >>> phase = np.linspace(-np.pi, np.pi, 500)
    >>> x = ecg_gen_from_phase([0.1, 1, 0.3, 0.2, 0.1, 0.4, -1.2, 0, 1.6], phase)
    >>> idx = [np.argmax(phase >= -1.2), np.argmax(phase >= 0), np.argmax(phase >= 1.6)]
    >>> params, model, error_pct = ecg_beat_fitter_gmm_optimize(x, idx, phase)
    """
    x = np.asarray(x, dtype=float).ravel()
    phase = np.asarray(phase, dtype=float).ravel()
    idx = np.asarray(indexes, dtype=int).ravel()
    # One narrow kernel per index, at the beat amplitude and phase of that sample
    p0 = np.concatenate([x[idx], 0.01 * np.ones(len(idx)), phase[idx]])
    # Box of +/-2 around the initial values keeps each kernel near its wave
    params, model, error_pct, _ = ecg_beat_fitter_gmm(x, phase, p0, {"lb": p0 - 2, "ub": p0 + 2})
    return params, model, error_pct
