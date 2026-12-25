"""
ecg_gen_inv_t_wave - Stochastic synthetic ECG with inverted T-waves.

Revision History:
    2023: First release
    2026: Python port

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import linspace, rng
from oset.ecg.modeling._beat_template import generate, tanh_function


def ecg_gen_inv_t_wave(N, fs, params, phase_bins, warping_order=None, seed=None,
                       no_inversion=None):
    """Stochastic synthetic ECG with inverted T-waves.

    Generates a single-channel synthetic ECG beat by beat, as in
    ecg_gen_warping, and inverts the polarity of the T-wave segment of every
    beat. Each beat is a Gaussian mixture template in the cardiac phase domain
    (one kernel per ECG wave, as in the dynamical ECG model of McSharry et
    al., 2003) with random beat-wise deviations of its parameters, time-warped
    to a random beat length. The T-wave segment is inverted by multiplying the
    template with the smooth window

        w(t) = 1 - tanh(a (t - t_on)) + tanh(a (t - t_off)),

    which is +1 outside [t_on, t_off] and -1 inside, with transitions of slope
    a = T_inv_shape_factor per template sample. t_on and t_off are T_onset and
    T_offset (seconds after the R-peak) converted to template samples after
    the R-peak sample (phase 0) for the length of the current beat. Inverted
    T-waves are a common ECG abnormality (e.g. in ischaemia); the function
    provides test signals for T-wave and ST-T analysis, with the no_inversion
    option giving the same signal without inversion.

    Beat-by-beat construction, for each beat:

    1. The beat length is round(fs / (f u)) samples, with u uniform in
       1 +/- f_deviations/2.
    2. The kernel parameters alpha_k, b_k and theta_k are multiplied by
       independent factors uniform in 1 +/- delta/2, and the Gaussian mixture
       (gaussian_mixture_model) is evaluated on phase_bins equally spaced
       phases over [-pi, pi]: a phase-domain template of the beat.
    3. The T-wave segment of the template is multiplied by the window w(t)
       above (unless no_inversion is True).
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
        - 'T_onset': T-wave onset in seconds after the R-peak;
        - 'T_offset' (optional): T-wave offset in seconds after the R-peak; inf
          inverts up to the end of the beat. Default inf;
        - 'T_inv_shape_factor' (optional): slope of the tanh transitions of the
          inversion window, per template sample. Default 2.0;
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
    no_inversion : bool, optional
        True to skip the T-wave inversion, e.g. to compare the signals with
        and without inversion for the same seed. Default False.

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
    - The baseline line is subtracted after the inversion, so an inverted
      segment that reaches the end of the beat (T_offset = inf) changes the
      end value of the template and hence the subtracted line.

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
    params = {"T_inv_shape_factor": 2.0, "T_offset": np.inf, "randomize_start": True, **params}
    theta = linspace(-np.pi, np.pi, int(phase_bins))
    r_index = np.flatnonzero(theta >= 0)[0] + 1  # 1-based template sample of the R-peak (phase 0)

    def shape(template, beat_len):
        # Inverts the T-wave segment of one phase-domain template
        if no_inversion:
            return template
        # T-wave onset and offset converted from seconds after the R-peak to template
        # samples (phase_bins template samples span beat_len output samples)
        t_on = fs * params["T_onset"] * phase_bins / beat_len
        t_off = fs * params["T_offset"] * phase_bins / beat_len
        k = params["T_inv_shape_factor"]
        # Window that is -1 over the T-wave segment and +1 elsewhere
        window = (1 - tanh_function(int(phase_bins), np.ceil(r_index + t_on), k)
                  + tanh_function(int(phase_bins), np.ceil(r_index + t_off), k))
        return template * window

    return generate(int(N), fs, params, phase_bins, warping_order, shape)
