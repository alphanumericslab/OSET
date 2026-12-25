"""
ecg_gen_twa - Stochastic synthetic ECG with T-wave alternans (TWA).

Revision History:
    2023: First release
    2026: Python port (0-based Markov states); params alpha, b and theta
        are accepted in any orientation; the Markov state is drawn on every
        beat also with twa_off, which gives the same beats as with alternans
        for the same seed

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import linspace, randi, rng
from oset.ecg.modeling._beat_template import generate, tanh_function
from oset.generic.machine_learning.markov_model_next_state_gen import markov_model_next_state_gen


def ecg_gen_twa(N, fs, params, phase_bins, warping_order=None, seed=None, twa_off=None):
    """Stochastic synthetic ECG with T-wave alternans (TWA).

    Generates a single-channel synthetic ECG beat by beat, as in
    ecg_gen_warping, and scales the T-wave segment of each beat up or down
    according to a two-state Markov chain, which produces the A-B-A-B
    beat-to-beat alternation of the T-wave amplitude seen in TWA. Each beat is
    a Gaussian mixture template in the cardiac phase domain (one kernel per
    ECG wave, as in the dynamical ECG model of McSharry et al., 2003) with
    random beat-wise deviations of its parameters, time-warped to a random
    beat length. The T-wave segment is selected by the smooth window

        w(t) = tanh(a (t - t_on)) - tanh(a (t - t_off)),

    which is 2 inside [t_on, t_off] and 0 outside, with transitions of slope
    a = TWA_shape_factor per template sample; the template is multiplied by

        1 + s w(t) / 2 TWA_fluct_factor,

    with s = +1 in state 0 and s = -1 in state 1: the T-wave is scaled by
    1 + TWA_fluct_factor or 1 - TWA_fluct_factor, and the rest of the beat is
    unchanged. t_on and t_off are T_onset and T_offset (seconds after the
    R-peak) converted to template samples after the R-peak sample (phase 0)
    for the length of the current beat. The state sequence follows the state
    transition matrix STM (markov_model_next_state_gen): STM = [[0, 1],
    [1, 0]] gives strict alternation, and diagonal entries above 0 give phase
    reversals of the alternans. The function provides test signals for TWA
    detection and estimation, with the twa_off option giving the signal
    without alternans.

    Beat-by-beat construction, for each beat:

    1. The beat length is round(fs / (f u)) samples, with u uniform in
       1 +/- f_deviations/2.
    2. The kernel parameters alpha_k, b_k and theta_k are multiplied by
       independent factors uniform in 1 +/- delta/2, and the Gaussian mixture
       (gaussian_mixture_model) is evaluated on phase_bins equally spaced
       phases over [-pi, pi]: a phase-domain template of the beat.
    3. The next Markov state is drawn (also with twa_off) and the T-wave
       segment of the template is scaled by 1 +/- TWA_fluct_factor (unless
       twa_off is True).
    4. The line joining the first and last template samples is
       subtracted, so that every beat starts and ends at zero and consecutive
       beats join without steps.
    5. The template and the phase grid are resampled to the beat length with
       warping_transform (polynomial interpolation of order warping_order)
       and appended to the signal.

    Beats are generated until N plus one average beat is reached, and N
    samples are kept from a random or the first sample.

    Parameters
    ----------
    N : int
        Number of output samples.
    fs : float
        Sampling frequency in Hz.
    params : dict
        Model parameters:

        - 'f': mean heart rate in Hz (BPM/60);
        - 'f_deviations': beat-wise heart rate deviation, as a fraction of f
          (the rate of each beat is f times a factor uniform in
          1 +/- f_deviations/2, clipped at 0);
        - 'alpha': amplitudes of the L Gaussian kernels (signal units);
        - 'delta_alpha': beat-wise amplitude deviation, as a fraction (factor
          uniform in 1 +/- delta_alpha/2);
        - 'b': widths of the kernels (length L, STD in radians);
        - 'delta_b': beat-wise width deviation, as a fraction (factor uniform
          in 1 +/- delta_b/2, clipped at 0);
        - 'theta': centres of the kernels (length L, radians; the R-wave at 0);
        - 'delta_theta': beat-wise centre deviation, as a fraction (factor
          uniform in 1 +/- delta_theta/2);
        - 'STM': 2 x 2 state transition matrix of the alternans states, where
          STM[i, j] is the probability of moving from state i to state j at the
          next beat (rows sum to 1). State 0 scales the T-wave up, state 1 down
          (MATLAB states 1 and 2);
        - 'state0' (optional): initial state of the Markov chain (0 or 1), the
          state before the first beat. Default random (0 or 1);
        - 'T_onset': T-wave onset in seconds after the R-peak;
        - 'T_offset' (optional): T-wave offset in seconds after the R-peak; inf
          scales up to the end of the beat. Default inf;
        - 'TWA_fluct_factor': relative T-wave amplitude fluctuation (required):
          the T-wave is scaled by 1 + TWA_fluct_factor in state 0 and by
          1 - TWA_fluct_factor in state 1;
        - 'TWA_shape_factor' (optional): slope of the tanh transitions of the
          T-wave window, per template sample. Default 2.0;
        - 'randomize_start' (optional): True to start the output at a random
          sample of the first average beat (uniform in 1..round(fs/f), 1-based),
          False to start at the beginning of a beat (phase -pi). Default True.
    phase_bins : int
        Number of samples of the phase-domain template.
    warping_order : int, optional
        Interpolation order of warping_transform (integer >= 1). Default 2.
    seed : int, optional
        Seed passed to oset.generic.random.rng before generation. Default None (the
        current random state is used).
    twa_off : bool, optional
        True to skip the alternans: the same signal (same beats for the same
        seed) without the T-wave scaling. Default False.

    Returns
    -------
    ecg : ndarray
        Synthetic ECG (length N; units of alpha).
    phi : ndarray
        Cardiac phase of each sample in radians (length N): the phase grid
        warped with the beat, from -pi to pi in every beat.

    Notes
    -----
    - The centre deviations are relative to theta_k, so a kernel at
      theta_k = 0 (the R-wave) is never shifted.
    - Random numbers come from the OSET generator (oset.generic.random.rng), which
      reproduces MATLAB's rand/randi stream; seed it for reproducible output.
    - The state is updated before each beat, so the first beat already uses
      the state that follows state0.
    - The Markov state is drawn on every beat (one rand per beat), also with
      twa_off, so for the same seed the signal with twa_off has exactly the
      same beats (lengths, kernel parameters and random start) as the signal
      with alternans, and differs from it only by the T-wave scaling.

    References
    ----------
    - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
      model for generating abnormal electrocardiographic rhythms. Physiological
      Measurement, 31(5), 595-609. https://doi.org/10.1088/0967-3334/31/5/001
    - Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., &
      Sameni, R. (2026). A noise-robust model-based approach to T-wave
      amplitude measurement and alternans detection. IEEE Transactions on
      Biomedical Engineering, 73(5), 1828-1838.
      https://doi.org/10.1109/TBME.2025.3616055
    - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
      (2003). A dynamical model for generating synthetic electrocardiogram
      signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
      https://doi.org/10.1109/TBME.2003.808805
    - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
      Multichannel ECG and noise modeling: application to maternal and
      fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
      2007, 043407. https://doi.org/10.1155/2007/43407
    """
    # Optional inputs and default parameter fields
    warping_order = 2 if warping_order is None else warping_order
    if seed is not None:
        rng(seed)
    params = {"TWA_shape_factor": 2.0, "T_offset": np.inf, **params}
    if "state0" not in params:
        params["state0"] = int(randi([1, 2])) - 1  # same draw as MATLAB, 0-based state
    params.setdefault("randomize_start", True)
    theta = linspace(-np.pi, np.pi, int(phase_bins))
    r_index = np.flatnonzero(theta >= 0)[0] + 1  # 1-based template sample of the R-peak (phase 0)
    state = [int(params["state0"])]  # Markov state carried across the beats

    def shape(template, beat_len):
        # Scales the T-wave segment of one phase-domain template by the alternans gain.
        # Alternans state of this beat (state 0 scales the T-wave up, state 1 down),
        # drawn on every beat, also with twa_off, so that the random stream (beat
        # lengths, kernel draws, random start) is the same with and without alternans
        state[0] = markov_model_next_state_gen(params["STM"], state[0])
        if twa_off:
            return template
        # T-wave onset and offset converted from seconds after the R-peak to template
        # samples (phase_bins template samples span beat_len output samples)
        t_on = fs * params["T_onset"] * phase_bins / beat_len
        t_off = fs * params["T_offset"] * phase_bins / beat_len
        k = params["TWA_shape_factor"]
        # Window that is 2 over the T-wave segment and 0 elsewhere
        window = (tanh_function(int(phase_bins), np.ceil(r_index + t_on), k)
                  - tanh_function(int(phase_bins), np.ceil(r_index + t_off), k))
        mode = 1 if state[0] == 0 else -1
        # Gain 1 +/- TWA_fluct_factor over the T-wave, 1 elsewhere
        return template * (mode * window / 2 * params["TWA_fluct_factor"] + 1)

    return generate(int(N), fs, params, phase_bins, warping_order, shape)
