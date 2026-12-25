"""Inputs of the tests of ecg_delineate_12lead: sample records of datasets/sample-data and a synthetic 12-lead ECG.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import scipy.io as sio

NEW = Path(__file__).resolve().parents[3]
LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
UV_PER_MV = 1000.0          # uV per mV
ECG_0007_S = 10.0              # s: the excerpt of ecg_0007
SYNTH_FS = 257.3            # Hz: a non-integer sampling frequency
SYNTH_S = 10.0              # s: length of the synthetic ECG
SYNTH_RR_S = 0.86           # s: RR interval of the synthetic ECG
SYNTH_NOISE_UV = 10.0       # uV: SD of the white noise
SYNTH_WANDER_UV = 100.0     # uV: amplitude of the baseline wander
SYNTH_WANDER_HZ = 0.25      # Hz: frequency of the baseline wander
#: (centre s from the R peak, width s, amplitude uV) of the Gaussian waves of a beat: P, Q, R, S, T
SYNTH_WAVES = ((-0.17, 0.022, 120.0), (-0.02, 0.008, -80.0), (0.0, 0.010, 1200.0), (0.03, 0.012, -250.0),
               (0.28, 0.045, 300.0))
#: unitless: gain of each of the 12 leads
SYNTH_GAINS = (1.0, 0.8, -0.2, -0.9, 0.6, 0.3, -0.5, 0.2, 0.7, 1.1, 1.0, 0.8)
PACE_LEAD_MS = 40.0         # ms: a pace spike precedes the R peak by this
PACE_UV = 3000.0            # uV: amplitude of the pace spikes
LSIM_SEED = 0               # seed of OSET's random stream (oset._compat.rng) and NumPy's before every case


def synthetic():
    """(ecg, fs): a 12-lead ECG of Gaussian waves with noise and baseline wander, at a non-integer fs."""
    fs = SYNTH_FS
    n = int(np.floor(SYNTH_S * fs + 1e-9))
    t = np.arange(n) / fs
    rng = np.random.default_rng(11)
    r = np.round(np.arange(0.5, SYNTH_S - 0.4, SYNTH_RR_S) * fs).astype(int)
    beat = np.zeros(n)
    for k in r:
        for c, w, a in SYNTH_WAVES:
            beat += a * np.exp(-0.5 * ((t - k / fs - c) / w) ** 2)
    x = np.asarray(SYNTH_GAINS)[:, None] * beat[None] + SYNTH_NOISE_UV * rng.standard_normal((12, n))
    return x + SYNTH_WANDER_UV * np.sin(2 * np.pi * SYNTH_WANDER_HZ * t)[None], fs


def inputs(name, new=NEW):
    """(ecg in uV, leads x samples; fs) of a test input."""
    s = Path(new) / "datasets" / "sample-data"
    if name == "ecg_0006":
        return sio.loadmat(s / "ecg_0006.mat")["data"].astype(float), 500.0   # 1000 per mV: uV
    if name == "ecg_0007_10s":
        d = sio.loadmat(s / "ecg_0007.mat")
        fs = float(d["fs"][0, 0])
        return d["data"][:12, :round(ECG_0007_S * fs)].astype(float) * UV_PER_MV, fs
    if name == "synthetic":
        return synthetic()
    raise KeyError(name)


def add_pace_spikes(x, fs, r):
    """x with one-sample pace spikes PACE_LEAD_MS before the R peaks r (polarity alternating over the leads)."""
    x = np.array(x, dtype=float)
    spikes = np.asarray(r, dtype=int) - round(PACE_LEAD_MS * fs / 1000.0)
    sign = np.where(np.arange(x.shape[0]) % 2 == 0, 1.0, -1.0)[:, None]
    x[:, spikes] += PACE_UV * sign
    return x
