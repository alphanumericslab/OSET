"""
Beat-by-beat construction shared by ecg_gen_warping, ecg_gen_inv_t_wave and ecg_gen_twa.

Each beat is a randomized Gaussian mixture template on a phase grid over [-pi, pi], optionally
shaped (T-wave inversion or alternans), detrended so that it starts and ends at zero, and
time-warped to a random beat length. The random numbers are drawn in the same order as in the
MATLAB functions, so a common seed gives the same signals.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import linspace, mround, rand, randi
from oset.ecg.modeling.gaussian_mixture_model import gaussian_mixture_model
from oset.generic.resampling.warping_transform import warping_transform


def tanh_function(length, center, alpha):
    """Smooth step tanh(alpha (t - center)) over the 1-based template samples t = 1..length.

    It is -1 before the sample index center and +1 after it, with slope alpha per sample;
    with center = inf (T_offset = inf) it is -1 everywhere.
    """
    t = np.arange(1, length + 1)  # 1-based sample numbers, as the MATLAB centres
    with np.errstate(invalid="ignore"):
        return np.tanh(alpha * (t - center))


def random_template(params, theta):
    """Random beat length (samples) and randomized Gaussian template on the phase grid theta.

    The heart rate and each kernel parameter are multiplied by independent factors uniform
    in 1 +/- delta/2 (rate and widths clipped at 0); the draws follow the MATLAB order
    (rate, alpha, theta, b).
    """
    n = len(np.ravel(params["alpha"]))
    beat_len = int(mround(params["fs"] / (params["f"] * max(0.0, 1 + (rand() - 0.5) * params["f_deviations"]))))
    p = {"alpha": np.ravel(params["alpha"]) * (1 + (rand(n) - 0.5) * params["delta_alpha"]),
         "theta": np.ravel(params["theta"]) * (1 + (rand(n) - 0.5) * params["delta_theta"]),
         "b": np.ravel(params["b"]) * np.maximum(0, 1 + (rand(n) - 0.5) * params["delta_b"])}
    return beat_len, gaussian_mixture_model(p, theta)


def generate(N, fs, params, phase_bins, warping_order, shape):
    """Concatenated warped beats: the first N samples from a random or the first start.

    shape(template, beat_len) modifies each phase-domain template before detrending (identity
    for ecg_gen_warping). Beats are appended until N plus one average beat, the margin needed
    for the random start (params['randomize_start'], default True). Returns the ECG and the
    warped phase, both of length N.
    """
    params = dict(params, fs=fs)
    theta = linspace(-np.pi, np.pi, int(phase_bins))
    avg_beat_len = int(mround(fs / params["f"]))
    ecg, phi = [], []
    signal_len = 0
    # Append beats until N samples plus one average beat (margin for the random start)
    while signal_len < N + avg_beat_len:
        beat_len, template = random_template(params, theta)
        template = shape(template, beat_len)
        # Subtract the line joining the first and last samples: each beat starts and
        # ends at zero, so consecutive beats join without steps
        template = template - linspace(template[0], template[-1], int(phase_bins))
        # Warp the template and the phase grid from phase_bins samples to beat_len samples
        M = warping_transform(int(phase_bins), beat_len, warping_order)
        ecg.append(M @ template)
        phi.append(M @ theta)
        signal_len += len(ecg[-1])
    ecg = np.concatenate(ecg)
    phi = np.concatenate(phi)
    # Keep N samples, from a random sample of the first average beat or from the start
    start = int(randi(avg_beat_len)) - 1 if params.get("randomize_start", True) else 0
    return ecg[start:start + N], phi[start:start + N]
