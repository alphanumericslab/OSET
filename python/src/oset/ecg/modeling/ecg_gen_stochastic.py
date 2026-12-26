"""
ecg_gen_stochastic - Synthetic single-channel ECG with beat-wise stochastic deviations.

Revision History:
    2022: First release
    2023: Renamed from the deprecated version SingleChannelECGGeneratorStochastic
    2026: Python port
    2026 (v5.1.0): The first sample is the Gaussian mixture at the initial phase also for N = 1 (it was
        assigned inside the integration loop, which does not run for N = 1, and was returned as 0)

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import rand
from oset.ecg.modeling._common import kernel_derivative_sum, kernel_sum, wrap

_FIELDS = ("f", "f_deviations", "alpha", "delta_alpha", "b", "delta_b", "theta", "delta_theta",
           "theta0")


def ecg_gen_stochastic(N, fs, *args):
    """Synthetic single-channel ECG with beat-wise stochastic deviations.

    Generates an ECG with the single-channel dynamical model of McSharry et
    al. (2003), in which each ECG wave is a Gaussian kernel in the cardiac
    phase domain, and randomizes the model from beat to beat (Clifford et al.,
    2010). The phase advances at the angular frequency w = 2 pi f and the ECG
    is obtained by forward-Euler integration of the time derivative of the
    Gaussian mixture:

        phi(n+1) = phi(n) + w dt,
        ecg(n+1) = ecg(n) - dt sum_k w alpha_k / b_k^2 d_k exp(-d_k^2 / (2 b_k^2)),
        d_k = mod(phi(n) - theta_k + pi, 2 pi) - pi,

    with dt = 1/fs; the first sample is the Gaussian mixture itself. Each time
    the phase passes +pi (start of a new beat), it is wrapped to -pi and the
    beat parameters are drawn again: every alpha_k, b_k and theta_k and the
    heart rate f are multiplied by independent factors uniform in
    1 +/- delta/2. The output is a single-channel ECG with realistic
    beat-to-beat variability in RR interval and morphology, e.g. for testing
    R-peak detectors, ECG denoising or beat averaging.

    Usage: ``ecg_gen_stochastic(N, fs, params)`` with a dict holding the
    fields below, or ``ecg_gen_stochastic(N, fs, f, f_deviations, alpha,
    delta_alpha, b, delta_b, theta, delta_theta, theta0)``.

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
    alpha : array_like
        Amplitudes of the L Gaussian kernels (signal units).
    delta_alpha : float
        Beat-wise amplitude deviation, as a fraction (factor uniform in
        1 +/- delta_alpha/2).
    b : array_like
        Widths of the kernels (length L, STD in radians).
    delta_b : float
        Beat-wise width deviation, as a fraction (factor uniform in
        1 +/- delta_b/2, clipped at 0).
    theta : array_like
        Centers of the kernels (length L, radians).
    delta_theta : float
        Beat-wise center deviation, as a fraction (factor uniform in
        1 +/- delta_theta/2).
    theta0 : float
        Initial phase in radians.

    Returns
    -------
    ecg : ndarray
        Synthetic ECG (length N; units of alpha).
    phi : ndarray
        Cardiac phase in radians, wrapped to (-pi, pi] (length N).

    Notes
    -----
    - The first beat uses the nominal parameters; random deviations start at
      the first phase wrap.
    - The center deviations are relative to theta_k, so a kernel at
      theta_k = 0 (e.g. the R-wave) is never shifted.
    - The ECG is integrated from its derivative, without the baseline
      restoring term of the McSharry model: the waveform is continuous across
      the beat boundaries, and the baseline is not pulled back to zero, so
      integration errors and any kernel mass left at +-pi when the parameters
      change accumulate slowly (negligible for kernels away from +-pi and fs
      of a few hundred Hz or more).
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
    if len(args) == 1 and isinstance(args[0], dict):
        p = [args[0][k] for k in _FIELDS]
    elif len(args) == 9:
        p = list(args)
    else:
        raise ValueError("Incorrect number of inputs")
    f, f_dev, alpha, d_a, b, d_b, theta, d_t, theta0 = p
    alpha, b, theta = (np.asarray(v, dtype=float).ravel() for v in (alpha, b, theta))
    N = int(N)
    w = 2 * np.pi * f  # angular frequency of the current beat (rad/s)
    dt = 1 / fs
    phi = np.zeros(N)
    ecg = np.zeros(N)
    # The first beat uses the nominal kernel parameters
    phi[0] = theta0
    da, dth, db = alpha, theta, b
    n = len(alpha)
    # Initial value: the Gaussian mixture at the initial phase
    ecg[0] = kernel_sum(da, db, wrap(theta0 - dth))
    # Forward-Euler integration of the phase and of the derivative of the Gaussian mixture
    for i in range(N - 1):
        # Wrapped phase distances to the kernel centers
        dtheta = wrap(phi[i] - dth)
        # d(ecg)/dt = -sum_k w alpha_k / b_k^2 d_k exp(-d_k^2 / (2 b_k^2))
        ecg[i + 1] = ecg[i] - dt * kernel_derivative_sum(w, da, db, dtheta)
        phi[i + 1] = phi[i] + w * dt
        # New beat: wrap the phase and draw the parameters of the next beat
        # (multiplicative factors uniform in 1 +/- delta/2; widths and rate clipped at 0)
        if phi[i + 1] > np.pi:
            phi[i + 1] -= 2 * np.pi
            da = alpha * (1 + (rand(n) - 0.5) * d_a)
            dth = theta * (1 + (rand(n) - 0.5) * d_t)
            db = b * np.maximum(0, 1 + (rand(n) - 0.5) * d_b)
            w = 2 * np.pi * f * max(0.0, 1 + (rand() - 0.5) * f_dev)
    return ecg, phi
