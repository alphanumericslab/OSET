"""
ecg_gen_gmm - Synthetic ECG from a phase signal using a Gaussian mixture model.

Revision History:
    2007: First release
    2023: Renamed from the deprecated version SingleChannelECGGenerator
    2026: Python port

Authors:
    Reza Sameni, 2007-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import wrap


def ecg_gen_gmm(phi, theta0, alpha, b, theta):
    """Synthetic ECG from a phase signal using a Gaussian mixture model.

    Generates a single-channel synthetic ECG by evaluating a sum of Gaussian
    kernels on a cardiac phase signal, the morphology part of the dynamical
    ECG model of McSharry et al. (2003):

        phi(n) <- mod(phi(n) + theta0 + pi, 2 pi) - pi
        ecg(n) = sum_k alpha_k exp(-d_k(n)^2 / (2 b_k^2)),
        d_k(n) = mod(phi(n) - theta_k + pi, 2 pi) - pi.

    Both the shifted phase and the phase distances are wrapped to [-pi, pi),
    so kernels placed near +-pi continue smoothly into the next beat. Driving
    the model with the phase of a real ECG (e.g. from phase_calculator) gives
    a synthetic ECG with the same beat timing; the shift theta0 moves the
    synthetic beats relative to that ECG.

    Parameters
    ----------
    phi : array_like
        Cardiac phase in radians, in [-pi, pi], e.g. calculated from a real
        ECG (vector of length N, any orientation).
    theta0 : float
        Phase shift of the synthetic ECG in radians.
    alpha : array_like
        Amplitudes of the L Gaussian kernels (signal units).
    b : array_like
        Widths of the kernels (length L, STD in radians).
    theta : array_like
        Centres of the kernels (length L, radians).

    Returns
    -------
    ecg : ndarray
        Synthetic ECG (1-D, length N; units of alpha).
    phi : ndarray
        Shifted phase wrapped to [-pi, pi) (1-D, length N).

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
    phi = wrap(np.asarray(phi, dtype=float).ravel() + theta0)
    alpha = np.asarray(alpha, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    # N x L matrix of wrapped phase distances between every sample and every kernel centre
    dtheta = wrap(phi[:, None] - np.asarray(theta, dtype=float).ravel()[None, :])
    # Sum of the L kernels at each sample
    ecg = np.sum(alpha * np.exp(-dtheta ** 2 / (2 * b ** 2)), axis=1)
    return ecg, phi
