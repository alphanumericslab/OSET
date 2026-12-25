"""
vcg_gen_direct_sum - Synthetic cardiac dipole/VCG from the closed-form sum of Gaussian kernels.

Revision History:
    2006: First release
    2023: Renamed from the deprecated version DipoleGenerator2
    2026: Python port
    2026: Phases wrapped with MATLAB's mod round-off (oset._compat.mmod: a remainder within
        round-off of 2*pi is 0) instead of np.mod

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mmod
from oset.ecg.modeling._common import wrap, xyz


def _gmm_xyz(phase, alpha, b, theta):
    """Gaussian sum of each dipole coordinate over a phase vector (shared with vcg_gen_var_hr).

    Parameters
    ----------
    phase : ndarray
        Cardiac phase in radians (1-D).
    alpha, b, theta : dict
        Keys 'x', 'y', 'z': amplitudes, widths (STD, radians) and centres (radians) of the
        Gaussian kernels of each coordinate (1-D float arrays).

    Returns
    -------
    dict
        Keys 'x', 'y', 'z': the coordinate at each phase sample, sum_k alpha_k
        exp(-d_k^2 / (2 b_k^2)) with the wrapped distance d_k = mod(phase - theta_k + pi,
        2 pi) - pi.
    """
    out = {}
    for k in "xyz":
        # Samples x kernels matrix of wrapped phase distances
        d = wrap(phase[:, None] - theta[k][None, :])
        out[k] = np.sum(alpha[k] * np.exp(-d ** 2 / (2 * b[k] ** 2)), axis=1)
    return out


def vcg_gen_direct_sum(N, fs, f, alpha, b, theta, theta0):
    """Synthetic cardiac dipole/VCG from the closed-form sum of Gaussian kernels.

    The cardiac dipole (the vectorcardiogram, VCG) is modelled as in
    Sameni et al. (2007), the three-dimensional extension of the dynamical
    ECG model of McSharry et al. (2003): each coordinate c = x, y, z is a
    sum of Gaussian kernels in the cardiac phase,

        c(n) = sum_k alpha_k^c exp(-d_k^c(n)^2 / (2 (b_k^c)^2)),
        d_k^c(n) = mod(phi(n) - theta_k^c + pi, 2 pi) - pi,

    and the phase rotates at the constant angular frequency w = 2 pi f.

    This function evaluates the model directly: the phase is

        phi(n) = mod(theta0 + pi + n w / fs, 2 pi) - pi,  n = 0, ..., N-1,

    and every coordinate is the Gaussian sum at phi(n). It is the exact
    (closed-form) counterpart of vcg_gen_state_space, which integrates the
    time derivative of the same model numerically; the two differ only by the
    integration error of the latter. Typical use: noise-free three-dimensional
    dipoles to be projected onto body-surface leads (e.g. for maternal/fetal
    ECG mixtures or lead-system studies).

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
        Keys 'x', 'y', 'z': centres of the kernels (same lengths as alpha,
        radians).
    theta0 : float
        Initial phase in radians.

    Returns
    -------
    vcg : dict
        Keys 'x', 'y', 'z': the dipole/VCG coordinates (1-D, length N; units of alpha).
    teta : ndarray
        Cardiac phase in radians, wrapped to [-pi, pi) (length N).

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
    w = 2 * np.pi * f
    dt = 1 / fs
    # Constant-rate phase, accumulated from theta0 and wrapped to [-pi, pi)
    teta = np.cumsum(np.concatenate([[theta0 + np.pi], w * dt * np.ones(N - 1)]))
    teta = mmod(teta, 2 * np.pi) - np.pi
    return _gmm_xyz(teta, xyz(alpha), xyz(b), xyz(theta)), teta
