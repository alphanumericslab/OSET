"""Shared helpers of the maternal-fetal ECG generator examples."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_ecg_params

from oset._compat import aryule, randn, resample
from oset.generic import tvar_identify_kalman
from oset.generic.noise import biosignal_noise_gen

# maternal (M_) and fetal (F_) dipole models of the legacy synthetic maternal-fetal examples
M_THETA = {"x": [-1.09, -0.83, -0.19, -.07, 0, .06, 0.22, 1.2, 1.42, 1.68],
           "y": [-1.1, -0.9, -0.76, -0.11, -.01, 0.065, 0.8, 1.58],
           "z": [-1.1, -0.93, -0.7, -.4, -0.15, .095, 1.05, 1.25, 1.55]}
M_ALPHA = {"x": [0.03, .08, -0.13, .85, 1.11, .75, 0.06, 0.1, 0.17, 0.39],
           "y": [0.035, 0.015, -0.019, 0.32, .51, -0.32, 0.04, 0.08],
           "z": [-0.03, -0.14, -0.035, .045, -0.4, .46, -.12, -.2, -.35]}
M_B = {"x": [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.6040, 0.3020, 0.1812],
       "y": [0.07, .07, 0.04, 0.055, 0.037, 0.0604, 0.450, 0.3],
       "z": [.03, .12, .04, .4, .045, .05, .8, .4, .2]}
F_THETA = {"x": [-0.7, -0.17, 0, 0.18, 1.4], "y": [-0.9, -0.08, 0, 0.05, 1.3], "z": [-0.8, -.3, -0.1, .06, 1.35]}
F_ALPHA = {"x": [0.07, -0.11, 1.3, 0.07, 0.275], "y": [0.04, 0.3, .45, -0.35, 0.05], "z": [-0.14, .03, -0.4, .46, -0.1]}
F_B = {"x": [.1, .03, .045, 0.02, 0.3], "y": [.1, .05, .03, .04, .3], "z": [.1, .4, .03, .03, .3]}


def stack(dip):
    """The 3 x N dipole (VCG) of a vcg_gen_* output dictionary."""
    return np.vstack([dip["x"], dip["y"], dip["z"]])


def ecg_params_vcg(name):
    """(alpha, b, theta) dictionaries of the x, y and z dipole models of a VCG parameter file
    (datasets/ecg-parameters-dataset/synthetic-params, e.g. "params_02000")."""
    beats = [load_ecg_params(name, k) for k in (1, 2, 3)]
    return tuple({ax: beat[key] for ax, beat in zip("xyz", beats)} for key in ("a", "b", "theta"))


def ar_noise(num_ch, N, fs, w):
    """num_ch channels of synthetic ECG noise: white noise through the time-variant AR model (Kalman
    filter) of a real noise template (baseline wander, electrode movement and muscle artifacts)."""
    M = 10800
    template = np.ravel(biosignal_noise_gen(5, 1, 0, M, 360, w, 999))  # start sample 999 (MATLAB 1000)
    order = 12
    a0, _ = aryule(template, order)
    q = (0.05 * np.max(np.abs(a0[1:]))) ** 2
    Ahat = tvar_identify_kalman(template, order, a0[1:], q, 1, 1e6 * q, 1)[0]
    noise = np.zeros((num_ch, N))
    for j in range(num_ch):
        x = randn(1, M).ravel()
        y1 = np.zeros(M)
        for i in range(order, M - 1):
            y1[i] = x[i] - Ahat[:, i] @ y1[i - 1::-1][:order]
        noise[j] = resample((y1 - y1.mean()) / np.std(y1, ddof=1), fs, 360)[100:N + 100]
    return noise


def add_noise(s0, noise, snr):
    """s0 plus the noise scaled to the given channel-wise SNR (dB)."""
    g = np.sqrt(np.sum(s0 ** 2, axis=1)) / np.sqrt(np.sum(noise ** 2, axis=1)) / np.sqrt(10 ** (snr / 10))
    return s0 + g[:, None] * noise
