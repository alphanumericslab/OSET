"""
ecg_gen_warping - Stochastic synthetic ECG by warping randomized phase-domain beat templates.

Revision History:
    2023: First release
    2026: Python port

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.ecg.modeling._beat_template import generate


def ecg_gen_warping(N, fs, params, phase_bins, warping_order):
    """Stochastic synthetic ECG by warping randomized phase-domain beat templates.

    Generates a single-channel synthetic ECG beat by beat. Each beat is a
    Gaussian mixture template in the cardiac phase domain (one kernel per ECG
    wave, as in the dynamical ECG model of McSharry et al., 2003) with random
    beat-wise deviations of its parameters, and is then time-warped to a
    random beat length. Unlike the ODE-based generators (ecg_gen_stochastic),
    each beat is built independently, so the RR interval and the morphology
    vary from beat to beat without baseline drift. Typical use: test signals
    for R-peak detection, beat averaging and ECG denoising with controlled
    beat-to-beat variability.

    Beat-by-beat construction, for each beat:

    1. The beat length is round(fs / (f u)) samples, with u uniform in
       1 +/- f_deviations/2.
    2. The kernel parameters alpha_k, b_k and theta_k are multiplied by
       independent factors uniform in 1 +/- delta/2, and the Gaussian mixture
       (gaussian_mixture_model) is evaluated on phase_bins equally spaced
       phases over [-pi, pi]: a phase-domain template of the beat.
    3. The line joining the first and last template samples is
       subtracted, so that every beat starts and ends at zero and consecutive
       beats join without steps.
    4. The template and the phase grid are resampled to the beat length with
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
        - 'randomize_start' (optional): True to start the output at a random
          sample of the first average beat (uniform in 1..round(fs/f), 1-based),
          False to start at the beginning of a beat (phase -pi). Default True.
    phase_bins : int
        Number of samples of the phase-domain template.
    warping_order : int
        Interpolation order of warping_transform (integer >= 1).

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

    References
    ----------
    - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
      (2003). A dynamical model for generating synthetic electrocardiogram
      signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
      https://doi.org/10.1109/TBME.2003.808805
    - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
      Multichannel ECG and noise modeling: application to maternal and
      fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
      2007, 043407. https://doi.org/10.1155/2007/43407
    """
    # No shaping: the randomized template is used as is
    return generate(int(N), fs, params, phase_bins, warping_order, lambda t, _: t)
