"""
gaussian_mixture_model - Sum of Gaussian kernels evaluated on a time or phase axis.

Revision History:
    2019: First release
    2023: Renamed from the deprecated version ECGModelTimeBased
    2026: Python port

Authors:
    Reza Sameni, 2019-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import gmm_params


def gaussian_mixture_model(params, t):
    """Sum of Gaussian kernels evaluated on a time or phase axis.

    Evaluates the Gaussian mixture

        x(t) = sum_k alpha_k exp(-(t - theta_k)^2 / (2 b_k^2))

    with amplitudes alpha_k, widths (STD) b_k and centres theta_k. Unlike
    ecg_gen_from_phase and ecg_gen_gmm, the distance t - theta_k is not
    wrapped, so t may be a time axis as well as a phase axis. In OSET it
    builds the template beats of the beat-by-beat ECG generators
    (ecg_gen_warping, ecg_gen_inv_t_wave, ecg_gen_twa), where each ECG wave is
    one kernel on a phase grid over [-pi, pi]; it can also model multimodal
    probability densities (with alpha_k = w_k / (sqrt(2 pi) b_k)).

    Parameters
    ----------
    params : dict or array_like
        Kernel parameters: a dict with keys 'alpha' (amplitudes, any unit), 'b' (widths,
        STD, units of t) and 'theta' (centres, units of t), each of length L,
        or the flat vector [alpha, b, theta] of length 3L.
    t : array_like
        Time or phase samples at which the mixture is evaluated (any shape).

    Returns
    -------
    x : ndarray
        Mixture evaluated at t, the same shape as t (units of alpha).

    References
    ----------
    - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A. (2003).
      A dynamical model for generating synthetic electrocardiogram signals.
      IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
      https://doi.org/10.1109/TBME.2003.808805
    - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
      Multichannel ECG and noise modeling: application to maternal and
      fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
      2007, 043407. https://doi.org/10.1155/2007/43407
    """
    alpha, b, theta = gmm_params(params)
    t = np.asarray(t, dtype=float)
    # Sum of the kernels, with the plain (unwrapped) distance to each centre
    x = np.zeros_like(t)
    for a, bj, th in zip(alpha, b, theta):
        x = x + a * np.exp(-(t - th) ** 2 / (2 * bj ** 2))
    return x
