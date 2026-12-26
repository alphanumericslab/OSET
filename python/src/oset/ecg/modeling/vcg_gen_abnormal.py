"""
vcg_gen_abnormal - Synthetic cardiac dipole/VCG with beat types switched by a Markov chain.

Revision History:
    2008: First release
    2023: Renamed from the deprecated version DipoleGeneratorAbnormal
    2026: Python port (0-based Markov states)
    2026 (v5.1.0): The first sample is the Gaussian sum of the initial beat type S0 at the initial
        phase, also for N = 1 (it was assigned inside the integration loop, which does not run
        for N = 1, and was returned as 0; when the phase wrapped at the very first step it used
        the next beat type)

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import kernel_derivative_sum, kernel_sum, wrap, xyz
from oset.generic.machine_learning.markov_model_next_state_gen import markov_model_next_state_gen


def vcg_gen_abnormal(N, fs, f, alpha, b, theta, theta0, STM, S0):
    """Synthetic cardiac dipole/VCG with beat types switched by a Markov chain.

    Generates a cardiac dipole (vectorcardiogram, VCG) in which each beat
    belongs to one of several beat types (states), e.g. normal beats and
    ectopic beats, following the abnormal-rhythm model of Clifford et al.
    (2010). Each beat type has its own sum of Gaussian dipole model (Sameni et
    al., 2007, after McSharry et al., 2003): coordinate c = x, y, z of state s
    is a sum of Gaussian kernels in the cardiac phase with parameters
    alpha[s][c], b[s][c] and theta[s][c]. The phase advances at the constant
    angular frequency w = 2 pi f, and each coordinate is obtained by
    forward-Euler integration (dt = 1/fs) of the time derivative of the
    Gaussian sum of the current state, as in vcg_gen_state_space:

        c(n+1) = c(n) - dt sum_k w alpha_k / b_k^2 d_k(n) exp(-d_k(n)^2 / (2 b_k^2)),
        d_k(n) = mod(phi(n) - theta_k + pi, 2 pi) - pi.

    Each time the phase passes +pi (start of a new beat), the next state is
    drawn from the state transition matrix STM with
    markov_model_next_state_gen, so the sequence of beat types is a
    first-order Markov chain. Typical use: test signals with occasional
    abnormal beats for beat classification and arrhythmia analysis, after
    projection onto body-surface leads.

    Parameters
    ----------
    N : int
        Number of samples.
    fs : float
        Sampling frequency in Hz.
    f : float
        Heart rate in Hz (BPM/60), the same for all beat types.
    alpha : sequence of dict, or dict
        One dict per state with keys 'x', 'y', 'z': amplitudes of the
        Gaussian kernels of each dipole/VCG coordinate in that state (signal
        units). A single dict is one state.
    b : sequence of dict, or dict
        Kernel widths, as alpha (STD in radians).
    theta : sequence of dict, or dict
        Kernel centers, as alpha (radians).
    theta0 : float
        Initial phase in radians.
    STM : array_like
        State transition matrix (number of states x number of states), where
        STM[i, j] is the probability of going from state i to state j at the
        next beat; each row sums to 1.
    S0 : int
        Initial state (0-based index into alpha, b and theta).

    Returns
    -------
    vcg : dict
        Keys 'x', 'y', 'z': the dipole/VCG coordinates (1-D, length N; units of alpha).
    phi : ndarray
        Cardiac phase in radians, wrapped to (-pi, pi] (length N).

    Notes
    -----
    - STM is usually asymmetric, e.g. a high probability of staying in the
      normal state and of returning to it after an abnormal beat.
    - The state is updated at the sample where the phase wraps, so the new
      beat type applies from that sample; the first beat uses S0 (when
      theta0 is within one step of +pi, only its first sample does).
    - Because the coordinates are integrated, the dipole is continuous at the
      switch between beat types; the integration has no baseline restoring
      term, so any kernel mass left at +-pi at a switch accumulates as a
      baseline offset.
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
    alpha = [xyz(a) for a in _states(alpha)]
    b = [xyz(v) for v in _states(b)]
    theta = [xyz(v) for v in _states(theta)]
    w = 2 * np.pi * f
    dt = 1 / fs
    phi = np.zeros(N)
    out = {k: np.zeros(N) for k in "xyz"}
    phi[0] = theta0
    state = int(np.ravel(S0)[0])
    # Initial values: the Gaussian sums of the initial beat type at the initial phase
    for k in "xyz":
        out[k][0] = kernel_sum(alpha[state][k], b[state][k], wrap(theta0 - theta[state][k]))
    # Forward-Euler integration of the phase and of the derivatives of the Gaussian sums
    for i in range(N - 1):
        phi[i + 1] = phi[i] + w * dt
        # New beat: wrap the phase and draw the beat type of the next beat
        if phi[i + 1] > np.pi:
            phi[i + 1] -= 2 * np.pi
            state = markov_model_next_state_gen(STM, state)
        for k in "xyz":
            # Wrapped phase distances to the kernel centers of the current beat type
            d = wrap(phi[i] - theta[state][k])
            # dc/dt = -sum_k w alpha_k / b_k^2 d_k exp(-d_k^2 / (2 b_k^2))
            out[k][i + 1] = out[k][i] - dt * kernel_derivative_sum(w, alpha[state][k], b[state][k], d)
    return out, phi


def _states(v):
    """List of the per-state parameter dicts (a single dict is one state, as a 1 x 1 MATLAB struct)."""
    return [v] if isinstance(v, dict) else list(v)
