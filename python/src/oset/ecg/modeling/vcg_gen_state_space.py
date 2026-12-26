"""
vcg_gen_state_space - Synthetic cardiac dipole/VCG from the state-space form of the sum of Gaussian model.

Revision History:
    2006: First release
    2023: Renamed from the deprecated version DipoleGenerator
    2026: Python port
    2026 (v5.1.0): The first sample is the Gaussian sum at the initial phase also for N = 1 (it was
        assigned inside the integration loop, which does not run for N = 1, and was returned as 0)

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import kernel_derivative_sum, kernel_sum, wrap, xyz


def vcg_gen_state_space(N, fs, f, alpha, b, theta, theta0):
    """Synthetic cardiac dipole/VCG from the state-space form of the sum of Gaussian model.

    The cardiac dipole (the vectorcardiogram, VCG) is modeled as in
    Sameni et al. (2007), the three-dimensional extension of the dynamical
    ECG model of McSharry et al. (2003): each coordinate c = x, y, z is a
    sum of Gaussian kernels in the cardiac phase,

        c(n) = sum_k alpha_k^c exp(-d_k^c(n)^2 / (2 (b_k^c)^2)),
        d_k^c(n) = mod(phi(n) - theta_k^c + pi, 2 pi) - pi,

    and the phase rotates at the constant angular frequency w = 2 pi f.

    This function integrates the state-space (differential) form of the model
    with the forward Euler method, dt = 1/fs:

        phi(n+1) = mod(phi(n) + w dt + pi, 2 pi) - pi,
        c(n+1) = c(n) - dt sum_k w alpha_k^c / (b_k^c)^2 d_k^c(n)
                        exp(-d_k^c(n)^2 / (2 (b_k^c)^2)),

    starting from the Gaussian sum at theta0. It is the form used in
    model-based filtering of the ECG (e.g. Kalman filtering with the
    dynamical model) and gives the same dipole as the closed form of
    vcg_gen_direct_sum up to the Euler integration error, which decreases with
    dt.

    Parameters
    ----------
    N : int
        Number of samples.
    fs : float
        Sampling frequency in Hz.
    f : float
        Heart rate in Hz (BPM/60), constant.
    alpha : dict
        Keys 'x', 'y', 'z': amplitudes of the Gaussian kernels of each
        dipole/VCG coordinate (signal units).
    b : dict
        Keys 'x', 'y', 'z': widths of the kernels (same lengths as alpha, STD
        in radians).
    theta : dict
        Keys 'x', 'y', 'z': centers of the kernels (same lengths as alpha,
        radians).
    theta0 : float
        Initial phase in radians.

    Returns
    -------
    vcg : dict
        Keys 'x', 'y', 'z': the dipole/VCG coordinates (1-D, length N; units of alpha).
    phi : ndarray
        Cardiac phase in radians, wrapped to [-pi, pi) after the first sample
        (length N).

    Notes
    -----
    The integration has no baseline restoring term, so the Euler error is not
    pulled back and can accumulate slowly over beats. The first sample is the
    Gaussian sum at theta0 (also for N = 1).

    References
    ----------
    - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
      Multichannel ECG and noise modeling: application to maternal and
      fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
      2007, 043407. https://doi.org/10.1155/2007/43407
    - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
      (2003). A dynamical model for generating synthetic electrocardiogram
      signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
      https://doi.org/10.1109/TBME.2003.808805
    """
    N = int(N)
    alpha, b, theta = xyz(alpha), xyz(b), xyz(theta)
    w = 2 * np.pi * f
    dt = 1 / fs
    phi = np.zeros(N)
    out = {k: np.zeros(N) for k in "xyz"}
    phi[0] = theta0
    # Initial values: the Gaussian sums at the initial phase
    for k in "xyz":
        out[k][0] = kernel_sum(alpha[k], b[k], wrap(theta0 - theta[k]))
    # Forward-Euler integration of the phase and of the derivatives of the Gaussian sums
    for i in range(N - 1):
        # Constant-rate phase, wrapped to [-pi, pi)
        phi[i + 1] = wrap(phi[i] + w * dt)
        for k in "xyz":
            # Wrapped phase distances to the kernel centers of this coordinate
            d = wrap(phi[i] - theta[k])
            # dc/dt = -sum_k w alpha_k / b_k^2 d_k exp(-d_k^2 / (2 b_k^2))
            out[k][i + 1] = out[k][i] - dt * kernel_derivative_sum(w, alpha[k], b[k], d)
    return out, phi
