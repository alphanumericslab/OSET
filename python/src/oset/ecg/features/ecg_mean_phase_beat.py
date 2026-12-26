"""
ecg_mean_phase_beat - Mean ECG beat in the cardiac phase domain, as a morphology feature vector.

Revision History:
    2026: First release (ECG feature extraction)
    2026: Python port

Authors:
    Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
    Emory University, Georgia, USA
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import round_digits
from oset.ecg.beats.avg_beat_calculator_phase_domain import avg_beat_calculator_phase_domain
from oset.ecg.phase.phase_calculator import phase_calculator


def ecg_mean_phase_beat(data, r_peak_impulse_train, num_phase_beans,
                        Flag_baseline_alignment=None):
    """Mean ECG beat in the cardiac phase domain, as a morphology feature vector.

    The cardiac phase is computed from the R-peaks (phase_calculator): it
    increases linearly by 2*pi over each RR interval and is wrapped to
    (-pi, pi], with the R-peaks at phase 0. The ECG samples are then grouped
    into num_phase_beans equal-width phase bins centered at
    -pi + 2*pi*k/num_phase_beans (k = 0, 1, ...) and averaged bin by bin (avg_beat_calculator_phase_domain), which
    aligns beats of different RR intervals without time warping and removes
    the heart-rate dependence of the beat length. The mean beat, one value per
    bin, is the feature vector (e.g. as the morphology input of an ECG
    classifier).

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, microvolts).
    r_peak_impulse_train : array_like
        R-peak impulse train (ones at the R-peaks).
    num_phase_beans : int
        Number of phase bins of the mean beat.
    Flag_baseline_alignment : int, optional
        1 (default) shifts the mean beat so that the mean of its first 10% of
        bins is zero; 0 leaves it as is (flag of
        avg_beat_calculator_phase_domain).

    Returns
    -------
    feature_vec : ndarray
        Mean beat (num_phase_beans values, microvolts, rounded to 3 decimals;
        bin 0 is centered at phase -pi, between two R-peaks, and the R-peak, at
        phase 0, is near the middle of the vector). Infinite values
        are set to NaN, and the whole vector is NaN if the mean beat cannot be
        computed (e.g. fewer than two R-peaks).
    feature_info : dict
        'names', 'units' and 'description' lists, one entry per bin.

    References
    ----------
    .. [1] R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel
       electrocardiogram decomposition using periodic component analysis,"
       IEEE Trans. Biomed. Eng. 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714.
    .. [2] R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A
       nonlinear Bayesian filtering framework for ECG denoising," IEEE Trans.
       Biomed. Eng. 54(12):2172-2185, 2007, doi:10.1109/TBME.2007.897817.
    .. [3] B. Vahabzadeh and R. Sameni, "The notion of cardiac phase and its
       applications in electrophysiological studies," Biomedical Engineering
       (BioMed 2012), Innsbruck, Austria, 2012, doi:10.2316/P.2012.764-127.
    """
    flag = 1 if Flag_baseline_alignment is None else Flag_baseline_alignment
    # Any failure (too few R-peaks, bad input) gives an all-NaN feature vector, so that
    # a batch feature extraction does not stop on one record
    try:
        # Cardiac phase (linear over each RR interval, 0 at the R-peaks, wrapped at +-pi),
        # then the bin-wise mean beat
        phase, _ = phase_calculator(r_peak_impulse_train)
        vec = round_digits(avg_beat_calculator_phase_domain(data, phase, num_phase_beans, flag)[0], 3)
        vec[np.isinf(vec)] = np.nan
    except Exception:  # noqa: BLE001 - any failure gives NaN features (as MATLAB's catch)
        vec = np.full(num_phase_beans, np.nan)
    # Feature names, units and descriptions, one per phase bin
    n = num_phase_beans
    info = {"names": [f"mean_ecg_beat_sample_{k}" for k in range(1, n + 1)],
            "units": ["uv"] * n,
            "description": [f"Average ECG beat sample {k}" for k in range(1, n + 1)]}
    return vec, info
