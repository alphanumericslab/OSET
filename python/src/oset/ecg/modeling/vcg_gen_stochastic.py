"""
vcg_gen_stochastic - Synthetic cardiac dipole/VCG with beat-wise stochastic deviations.

Revision History:
    2022: First release
    2023: Renamed from the deprecated version DipoleGeneratorStochastic
    2026: Python port
    2026 (v5.1.0): The first sample is the Gaussian sum at the initial phase also for N = 1 (it was
        assigned inside the integration loop, which does not run for N = 1, and was returned as 0)

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import rand
from oset.ecg.modeling._common import kernel_derivative_sum, kernel_sum, wrap, xyz


def vcg_gen_stochastic(N, fs, f, f_deviations, alpha, delta_alpha, b, delta_b, theta,
                       delta_theta, teta0):
    """Synthetic cardiac dipole/VCG with beat-wise stochastic deviations.

    The cardiac dipole (the vectorcardiogram, VCG) is modeled as in Sameni et
    al. (2007), the three-dimensional extension of the dynamical ECG model of
    McSharry et al. (2003): each coordinate c = x, y, z is a sum of Gaussian
    kernels in the cardiac phase. As in vcg_gen_state_space, the phase
    advances at the angular frequency w and every coordinate is obtained by
    forward-Euler integration of the time derivative of its Gaussian sum
    (dt = 1/fs):

        c(n+1) = c(n) - dt sum_k w alpha_k^c / (b_k^c)^2 d_k^c(n)
                        exp(-d_k^c(n)^2 / (2 (b_k^c)^2)),
        d_k^c(n) = mod(phi(n) - theta_k^c + pi, 2 pi) - pi.

    In addition, each time the phase passes +pi (start of a new beat) it is
    wrapped to -pi and the beat parameters are drawn again (Clifford et al.,
    2010): every alpha_k^c, b_k^c and theta_k^c and the heart rate f are
    multiplied by independent factors uniform in 1 +/- delta/2. The result is
    a dipole with realistic beat-to-beat variability of RR interval and
    morphology, e.g. to be projected onto body-surface leads for multichannel
    ECG simulations.

    Parameters
    ----------
    N : int
        Number of samples.
    fs : float
        Sampling frequency in Hz.
    f : float
        Mean heart rate in Hz (BPM/60).
    f_deviations : float
        Beat-wise heart rate deviation, as a fraction of f (the rate of each
        beat is f times a factor uniform in 1 +/- f_deviations/2, clipped at 0).
    alpha : dict
        Keys 'x', 'y', 'z': amplitudes of the Gaussian kernels of each
        dipole/VCG coordinate (signal units).
    delta_alpha : float
        Beat-wise amplitude deviation, as a fraction (factor uniform in
        1 +/- delta_alpha/2).
    b : dict
        Keys 'x', 'y', 'z': widths of the kernels (same lengths as alpha, STD
        in radians).
    delta_b : float
        Beat-wise width deviation, as a fraction (factor uniform in
        1 +/- delta_b/2, clipped at 0).
    theta : dict
        Keys 'x', 'y', 'z': centers of the kernels (same lengths as alpha,
        radians).
    delta_theta : float
        Beat-wise center deviation, as a fraction (factor uniform in
        1 +/- delta_theta/2).
    teta0 : float
        Initial phase in radians.

    Returns
    -------
    vcg : dict
        Keys 'x', 'y', 'z': the dipole/VCG coordinates (1-D, length N; units of alpha).
    phi : ndarray
        Cardiac phase in radians, wrapped to (-pi, pi] (length N).

    Notes
    -----
    - The first beat uses the nominal parameters; random deviations start at
      the first phase wrap.
    - The factors are drawn independently for every kernel of every
      coordinate, so the three coordinates vary independently from beat to
      beat; the center deviations are relative to theta_k^c, so kernels at
      theta = 0 are never shifted.
    - The integration has no baseline restoring term: integration errors and
      any kernel mass left at +-pi when the parameters change are not pulled
      back and can accumulate slowly over beats.
    - Random numbers come from the OSET generator (oset.generic.random.rng), which
      reproduces MATLAB's rand stream; seed it for reproducible output.

    References
    ----------
    - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
      model for generating abnormal electrocardiographic rhythms. Physiological
      Measurement, 31(5), 595-609. https://doi.org/10.1088/0967-3334/31/5/001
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
    w = 2 * np.pi * f  # angular frequency of the current beat (rad/s)
    dt = 1 / fs
    phi = np.zeros(N)
    out = {k: np.zeros(N) for k in "xyz"}
    # The first beat uses the nominal kernel parameters
    phi[0] = teta0
    da, dth, db = dict(alpha), dict(theta), dict(b)
    # Initial values: the Gaussian sums at the initial phase
    for k in "xyz":
        out[k][0] = kernel_sum(da[k], db[k], wrap(teta0 - dth[k]))
    # Forward-Euler integration of the phase and of the derivatives of the Gaussian sums
    for i in range(N - 1):
        for k in "xyz":
            # Wrapped phase distances to the kernel centers of this coordinate
            d = wrap(phi[i] - dth[k])
            # dc/dt = -sum_k w alpha_k / b_k^2 d_k exp(-d_k^2 / (2 b_k^2))
            out[k][i + 1] = out[k][i] - dt * kernel_derivative_sum(w, da[k], db[k], d)
        phi[i + 1] = phi[i] + w * dt
        # New beat: wrap the phase and draw the parameters of the next beat, with factors
        # uniform in 1 +/- delta/2 for every kernel of every coordinate (MATLAB draw order:
        # alpha, theta, b of x, y, z, then the heart rate)
        if phi[i + 1] > np.pi:
            phi[i + 1] -= 2 * np.pi
            for k in "xyz":
                da[k] = alpha[k] * (1 + (rand(len(alpha[k])) - 0.5) * delta_alpha)
            for k in "xyz":
                dth[k] = theta[k] * (1 + (rand(len(theta[k])) - 0.5) * delta_theta)
            for k in "xyz":
                db[k] = b[k] * np.maximum(0, 1 + (rand(len(b[k])) - 0.5) * delta_b)
            w = 2 * np.pi * f * max(0.0, 1 + (rand() - 0.5) * f_deviations)
    return out, phi
