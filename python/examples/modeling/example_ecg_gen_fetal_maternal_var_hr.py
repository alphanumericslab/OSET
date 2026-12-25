"""Synthetic maternal-fetal ECG mixtures with beat-wise (time-varying) maternal and fetal heart rates.

Synthetic maternal-fetal mixtures with time-varying heart rates: the maternal and fetal VCGs are
generated beat by beat with given heart rates (`vcg_gen_var_hr`), from the dipole model parameters
of `datasets/ecg-parameters-dataset`, and projected onto 32 channels by random matrices whose
column spaces are separated by at least 40 degrees (`random_mat_max_col_space_ang`). The fetal
ECG is weak relative to the maternal ECG (SIR = -15 dB) and to the noise (SNR = -10 dB), as in
real abdominal recordings. The sampling rate is 500 Hz, which is enough for this synthetic mixture: a
fetal QRS complex of about 40-50 ms spans 20-25 samples.

What to look for: the heart rates measured on the generated maternal and fetal components (with
`peak_det_likelihood`) follow the specified beat-wise heart rate profiles, with their small random
variations; the short windows show the separate maternal, fetal and noise parts of a channel, and
the fetal beats hidden under the maternal ones.

Python twin of matlab/examples/modeling/example_ecg_gen_fetal_maternal_var_hr.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # _fetal_maternal helper
from _fetal_maternal import ecg_params_vcg, stack

from oset._compat import rand, randn
from oset.ecg import peak_det_likelihood_long_recs, vcg_gen_var_hr
from oset.generic.linear_algebra import random_mat_max_col_space_ang
from oset.generic.noise import biosignal_noise_gen

# %% [markdown]
# ## Parameters
# %%
fs = 500  # sampling rate (Hz); a fetal QRS of about 40-50 ms spans 20-25 samples
dim, SIR, SNR, beta = 32, -15, -10, 2  # channels, SIR (dB), SNR (dB), noise color

# %% [markdown]
# ## Beat-wise heart rates
# The maternal heart rate rises from 84 to 120 bpm and falls to 72 bpm; the fetal heart rate rises
# from 120 to 140 bpm and falls to 100 bpm; 1 bpm of random variation is added to each beat.
# %%
BPM_m = np.concatenate([84 * np.ones(50), np.arange(84, 121), 120 * np.ones(20), np.arange(120, 71, -1), 72 * np.ones(20)])
BPM_m = BPM_m + 1 * randn(1, len(BPM_m)).ravel()
BPM_f = np.concatenate([120 * np.ones(50), np.arange(120, 141), np.arange(140, 99, -1), 100 * np.ones(100)])
BPM_f = BPM_f + 1 * randn(1, len(BPM_f)).ravel()

# %% [markdown]
# ## Maternal and fetal VCGs
# %%
DIP_m = vcg_gen_var_hr(BPM_m, fs, *ecg_params_vcg("params_02000"), np.pi / 3.1, "MATRIX")[0]  # maternal VCG
DIP_f = vcg_gen_var_hr(BPM_f, fs, *ecg_params_vcg("params_02001"), np.pi / 3.1, "MATRIX")[0]  # fetal VCG

# %% [markdown]
# ## Noise and mixtures
# Colored noise with a random power in each channel; the maternal and fetal components are scaled to
# the SIR and SNR.
# %%
N = min(len(DIP_m["x"]), len(DIP_f["x"]))
ns = np.vstack([np.ravel(biosignal_noise_gen(1, 1, 0, N, fs, beta, i % 2)) for i in range(1, dim + 1)])
noise = np.diag(rand(dim, 1).ravel()) @ ns  # random noise power in each channel
A, B = random_mat_max_col_space_ang(40, dim, 3, 1)[:2]
xm, xf = (A @ stack(DIP_m))[:, :N], (B @ stack(DIP_f))[:, :N]
xfpower = np.sum(xf ** 2)
g_m = np.sqrt(xfpower / np.sum(xm ** 2) / 10 ** (SIR / 10))     # maternal gain (SIR)
g_n = np.sqrt(xfpower / np.sum(noise ** 2) / 10 ** (SNR / 10))  # noise gain (SNR)
x = g_m * xm + xf + g_n * noise

# %% [markdown]
# ## Measured heart rates
# The R-peaks are detected on the first channel of the noise-free maternal and fetal components with
# `peak_det_likelihood_long_recs` (`peak_det_likelihood` in 10-s segments padded with 1 s of the
# neighbouring samples). The heart rate measured from each RR interval is compared with the
# specified beat-wise heart rate, which checks the generator. Beat k of `vcg_gen_var_hr` lasts
# round(60 fs / HR[k]) samples (the first beat only its fraction (pi - theta0) / (2 pi), since it
# starts at the phase theta0), which gives the specified heart rate at every sample.
# %%
Im = peak_det_likelihood_long_recs(xm[0], fs, 10, 1)[2]  # consensus R-peaks (0-based samples)
If = peak_det_likelihood_long_recs(xf[0], fs, 10, 1)[2]
mat_hr = fs * 60 / np.diff(Im)  # bpm, one value per RR interval
fet_hr = fs * 60 / np.diff(If)


def specified_hr(bpm, theta0):
    """The specified heart rate (bpm) at each of the N samples."""
    durations = np.round(60 * fs / bpm).astype(int)
    durations[0] = int(np.round(durations[0] * (np.pi - theta0) / (2 * np.pi)))
    return np.repeat(bpm, durations)[:N]


hr_spec_m, hr_spec_f = specified_hr(BPM_m, np.pi / 3.1), specified_hr(BPM_f, np.pi / 3.1)
t = np.arange(N) / fs
t_rr_m, t_rr_f = (Im[:-1] + Im[1:]) / 2 / fs, (If[:-1] + If[1:]) / 2 / fs  # RR interval centres (s)
err_m = mat_hr - hr_spec_m[np.round(t_rr_m * fs).astype(int)]
err_f = fet_hr - hr_spec_f[np.round(t_rr_f * fs).astype(int)]
print(f"maternal: {len(Im)} R-peaks for {len(BPM_m)} specified beats; measured - specified HR = "
      f"{np.median(err_m):+.2f} bpm (median), {np.max(np.abs(err_m)):.2f} bpm (max)")
print(f"fetal: {len(If)} R-peaks for {len(BPM_f)} specified beats; measured - specified HR = "
      f"{np.median(err_f):+.2f} bpm (median), {np.max(np.abs(err_f)):.2f} bpm (max)")

# %% [markdown]
# ## Results
# **The variable heart rates.** The specified heart rates (lines) and those measured from the RR
# intervals of the generated maternal and fetal components (dots, plotted at the centre of each RR
# interval), in bpm against time: the generated beats follow the profiles, including their 1-bpm
# beat-to-beat variations.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 6))
for a, ts, spec, tm, hr, c, name in ((ax[0], t, hr_spec_m, t_rr_m, mat_hr, "b", "maternal"),
                                     (ax[1], t, hr_spec_f, t_rr_f, fet_hr, "r", "fetal")):
    a.plot(ts, spec, "k", linewidth=1, label="specified")
    a.plot(tm, hr, c + ".", markersize=5, label="measured (peak_det_likelihood)")
    a.set_ylabel("heart rate (bpm)")
    a.set_title(f"{name} heart rate")
    a.grid(True)
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].set_xlabel("time (s)")
fig.tight_layout()

# %% [markdown]
# **The components of one channel (4 s).** Channel 1 of the mixture and its three parts, each in
# its own panel with the same y-scale (arbitrary units of the dipole model): the maternal ECG
# (scaled to SIR = -15 dB over all channels), the fetal ECG and the colored noise (SNR = -10 dB over
# all channels, with a random gain per channel, which is small on channel 1). The fetal ECG is much
# weaker than the maternal ECG, as in real abdominal recordings; the R-peaks are marked (maternal:
# blue circles, fetal: red triangles).
# %%
win = (t >= 40) & (t < 44)  # 4 s while the maternal heart rate rises
parts = ((x[0], "mixture (channel 1)", "k"), (g_m * xm[0], "maternal ECG", "b"),
         (xf[0], "fetal ECG", "r"), (g_n * noise[0], "noise", "0.5"))


def mark_peaks(a, sig, sel, show_m=True, show_f=True):
    """The maternal and fetal R-peaks of the window sel on the trace sig."""
    for idx, mk, c, show in ((Im, "o", "b", show_m), (If, "v", "r", show_f)):
        k = idx[sel[idx]]
        if show:
            a.plot(t[k], sig[k], mk, color=c, fillstyle="none", markersize=7)


fig, ax = plt.subplots(4, 1, sharex=True, sharey=True, figsize=(14, 9))
for a, (sig, name, c) in zip(ax, parts):
    a.plot(t[win], sig[win], color=c, linewidth=1)
    mark_peaks(a, sig, win, name != "fetal ECG" and name != "noise", name != "maternal ECG" and name != "noise")
    a.set_ylabel("amplitude (a.u.)")
    a.set_title(name)
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.tight_layout()

# %% [markdown]
# **Zoom on coinciding beats (2.4 s).** Around a maternal R-peak that coincides (within 20 ms) with
# a fetal R-peak: the noise-free sum of the maternal and fetal ECGs (top) and the fetal ECG alone
# (bottom, on its own scale): the fetal QRS overlaps the maternal one and is hidden in the sum.
# %%
near = [i for i in Im if t[i] > 5 and np.min(np.abs(If - i)) < 0.02 * fs]
c0 = near[0] if near else Im[len(Im) // 2]
zoom = (t >= t[c0] - 1.2) & (t < t[c0] + 1.2)
clean = g_m * xm[0] + xf[0]
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 6))
ax[0].plot(t[zoom], clean[zoom], "k", linewidth=1)
mark_peaks(ax[0], clean, zoom)
ax[0].set_title("maternal + fetal ECG (no noise), channel 1: maternal R-peaks (o), fetal R-peaks (v)")
ax[1].plot(t[zoom], xf[0, zoom], "r", linewidth=1)
mark_peaks(ax[1], xf[0], zoom, show_m=False)
ax[1].set_title("fetal ECG alone, channel 1")
for a in ax:
    a.set_ylabel("amplitude (a.u.)")
    a.grid(True)
ax[1].set_xlabel("time (s)")
fig.tight_layout()

# %% [markdown]
# **Four of the 32 mixtures (4 s).** The same window on channels 1 to 4, one panel each with the
# same y-scale: the random mixing matrices give each channel its own maternal and fetal
# morphologies.
# %%
fig, ax = plt.subplots(4, 1, sharex=True, sharey=True, figsize=(14, 9))
for k, a in enumerate(ax):
    a.plot(t[win], x[k, win], "k", linewidth=1)
    a.set_ylabel(f"ch {k + 1} (a.u.)")
    a.grid(True)
ax[0].set_title("mixtures (maternal + fetal + noise)")
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()
