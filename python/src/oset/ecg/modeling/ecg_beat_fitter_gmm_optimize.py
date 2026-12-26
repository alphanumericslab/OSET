"""
ecg_beat_fitter_gmm_optimize - Fit Gaussian kernels in the phase domain to an ECG beat, starting from
kernels centered at given samples.

Revision History:
    2010: First release (MATLAB ECGOptimizeModel).
    2026: Renamed from ECGOptimizeModel; fitted by ecg_beat_fitter_gmm; Python port (0-based
        indexes).
    2026 (v5.1.0): The amplitude bounds scale with the beat, +/-amp_bound*max(abs(x)) (they were
        +/-2 in the unit of x, so the same beat fitted differently in mV and in uV: its amplitudes
        stopped at the bound in uV). The bound half-widths and the initial width are optional
        inputs (amp_bound, width_bound, center_bound, init_width; they were fixed at 2, 2, 2 and
        0.01). Unchanged for a beat of unit peak amplitude.

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty
from oset.ecg.modeling.ecg_beat_fitter_gmm import ecg_beat_fitter_gmm


def ecg_beat_fitter_gmm_optimize(x, indexes, phase, amp_bound=None, width_bound=None, center_bound=None,
                                 init_width=None):
    """Fit Gaussian kernels in the phase domain to an ECG beat, starting from given samples.

    Turns a set of candidate samples (e.g. wave peaks or zero crossings of the beat) into an
    initial phase-domain Gaussian mixture model and fits it. One kernel is initialized at each
    sample index: amplitude x[i], width init_width (a narrow kernel that the fit widens as
    needed) and center phase[i]. The kernels are fitted by ecg_beat_fitter_gmm
    (Levenberg-Marquardt), with every parameter bounded around its initial value, which keeps
    each kernel near the wave it was placed on: the amplitudes within
    +/-amp_bound*max(abs(x)) (the bound follows the amplitude of the beat, so the fit does not
    depend on the amplitude unit), the widths within +/-width_bound and the centers within
    +/-center_bound (rad). This is the inner fit of ecg_beat_fitter_gmm_auto.

    Parameters
    ----------
    x : array_like
        ECG beat (vector; any amplitude unit).
    indexes : array_like of int
        0-based sample indexes of the initial kernel centers.
    phase : array_like
        Cardiac phase (rad) of each sample of x (same length).
    amp_bound : float, optional
        Half-width of the amplitude bounds, as a multiple of the peak absolute amplitude of the
        beat, max(abs(x)) (dimensionless). Default 2.
    width_bound : float, optional
        Half-width of the kernel width bounds (rad). Default 2.
    center_bound : float, optional
        Half-width of the kernel center bounds (rad). Default 2.
    init_width : float, optional
        Initial kernel width (rad). Default 0.01.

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
    amp_bound = 2.0 if empty(amp_bound) else float(amp_bound)
    width_bound = 2.0 if empty(width_bound) else float(width_bound)
    center_bound = 2.0 if empty(center_bound) else float(center_bound)
    init_width = 0.01 if empty(init_width) else float(init_width)
    L = len(idx)
    # One narrow kernel per index, at the beat amplitude and phase of that sample
    p0 = np.concatenate([x[idx], init_width * np.ones(L), phase[idx]])
    # Box around the initial values keeps each kernel near its wave; the amplitude bounds follow
    # the beat amplitude (unit-independent fit)
    hw = np.concatenate([amp_bound * np.max(np.abs(x)) * np.ones(L), width_bound * np.ones(L),
                         center_bound * np.ones(L)])
    params, model, error_pct, _ = ecg_beat_fitter_gmm(x, phase, p0, {"lb": p0 - hw, "ub": p0 + hw})
    return params, model, error_pct
