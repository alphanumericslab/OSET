"""Synthetic ECG with the phase of a real ECG: the model of its mean beat replayed along its phase.

A synthetic ECG that follows the rhythm of a real ECG: the cardiac phase of a real record is
computed from its R-peaks (`phase_calculator`), its phase-domain average beat is modeled by a sum of
Gaussian kernels (the morphology part of the dynamical ECG model of McSharry et al., 2003, as used
for ECG filtering by Sameni et al., 2007), and the model is evaluated along the real phase
(`ecg_gen_gmm`). The result has the beat timing of the real ECG but an ideal, noise-free and
identical morphology in every beat, which is useful as a reference in denoising studies.

What to look for: the synthetic ECG is aligned with the real one beat by beat; the residual (real
minus synthetic) holds the noise of the record and the beat-to-beat changes of morphology that a
single average beat cannot capture.

References:
P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for generating
synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
doi:10.1109/TBME.2003.808805.
R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
framework for ECG denoising," IEEE Trans. Biomed. Eng., 54(12):2172-2185, 2007,
doi:10.1109/TBME.2007.897817.

Python twin of matlab/examples/modeling/example_ecg_gen_real_phase.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import (
    avg_beat_calculator_phase_domain,
    ecg_beat_fitter_gmm_gui,
    ecg_gen_gmm,
    peak_det_likelihood,
    phase_calculator,
)
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Real ECG, its R-peaks and its cardiac phase
# Lead II of record ecg_0011 (PTB Diagnostic ECG Database, 1000 Hz, in mV), the first 30 s, with the
# baseline wander removed by subtracting a zero-phase lowpass at 0.7 Hz (below the heart rate). The
# R-peaks are detected by `peak_det_likelihood` (default parameters; its consensus peaks), and the
# cardiac phase is a sawtooth from -pi to pi that is 0 at every R-peak (`phase_calculator`).
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
duration = 30.0  # s
data = rec["data"][1, :round(duration * fs)]  # lead II (mV)
t = np.arange(len(data)) / fs
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # 0.7 Hz: below the heart rate
r = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)  # consensus R-peaks (0-based)
peaks = np.zeros(len(x))
peaks[r] = 1
phase, _ = phase_calculator(peaks)
rr = np.diff(r) / fs  # s
print(f"{len(r)} R-peaks; RR {1000 * rr.min():.0f} to {1000 * rr.max():.0f} ms (median {1000 * np.median(rr):.0f} ms)")

# %% [markdown]
# What to look for: the phase restarts at 0 on every detected R-peak (red dots) and wraps from pi to
# -pi half-way between two R-peaks, in the TP segment.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 5.5), sharex=True, layout="constrained")
ax[0].plot(t, x, "k", linewidth=0.8, label="ECG (lead II)")
ax[0].plot(t[r], x[r], "ro", label="R-peaks (peak_det_likelihood)")
ax[0].set_ylabel("Amplitude (mV)")
ax[0].set_title("Lead II and its R-peaks")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax[1].plot(t, phase, "b", linewidth=1, label="cardiac phase")
ax[1].plot(t[r], phase[r], "ro", label="phase at the R-peaks (0)")
ax[1].set_ylabel("Phase (rad)")
ax[1].set_yticks([-np.pi, 0, np.pi], ["-pi", "0", "pi"])
ax[1].set_xlabel("Time (s)")
ax[1].set_title("The cardiac phase is 0 at every R-peak and wraps at +/-pi between beats")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
for a in ax:
    a.grid(True)
ax[1].set_xlim(0, 5)
plt.show()

# %% [markdown]
# The first 5 s; the phase is the time axis of the beat model below.
#
# ## Average beat and Gaussian-kernel model
# The beats are averaged in the phase domain over 250 phase bins (0.025 rad, 4 ms at the median RR
# interval), with the baseline of the mean beat aligned on zero. The mean beat is then fitted by six
# Gaussian kernels $\alpha_i \exp(-(\theta - \theta_i)^2 / 2b_i^2)$ (`ecg_beat_fitter_gmm_gui`,
# without interaction). The initial kernels are example inputs read off the mean beat: P, Q, R and
# S waves, the T wave, and one wide negative kernel for the level of the PR and ST segments, which
# lie below the TP baseline in this lead (with five kernels the fit was poor: about 10% error).
# %%
bins = 250  # phase bins over [-pi, pi)
ECGmean, ECGsd, meanphase, *_ = avg_beat_calculator_phase_domain(x, phase, bins, 1)
names = ["P", "Q", "R", "S", "PR/ST level", "T"]
init_alpha = [0.1, -0.3, 1.5, -0.5, -0.1, 0.4]  # mV
init_b = [0.15, 0.06, 0.06, 0.06, 0.3, 0.3]  # rad
init_theta = [-1.1, -0.1, 0.0, 0.1, 0.6, 1.7]  # rad
params, beat_model, error_pct = ecg_beat_fitter_gmm_gui(
    ECGmean, ECGsd, meanphase,
    options={"init_params": init_alpha + init_b + init_theta, "interactive": False})
L = len(params) // 3  # number of Gaussian kernels
alphai, bi, tetai = params[:L], params[L:2 * L], params[2 * L:]
print(f"fit error {error_pct:.2f}% of the mean-beat power")
print(f"{'kernel':12s} {'alpha (mV)':>10s} {'b (rad)':>8s} {'theta (rad)':>11s} {'theta (ms)':>10s}")
for k in range(L):
    print(f"{names[k]:12s} {alphai[k]:10.3f} {bi[k]:8.3f} {tetai[k]:11.3f} "
          f"{1000 * tetai[k] / (2 * np.pi) * np.median(rr):10.0f}")

# %% [markdown]
# What to look for: each kernel shapes one wave of the beat, and their sum (red) follows the mean
# beat (black) closely; the grey band is the beat-to-beat standard deviation of each phase bin.
# (The times in ms are the kernel centres at the median RR interval.)
# %%
fig, ax = plt.subplots(figsize=(14, 5), layout="constrained")
order = np.argsort(meanphase)
ph, mn, sd = meanphase[order], ECGmean[order], ECGsd[order]
ax.fill_between(ph, mn - sd, mn + sd, color="0.85", label="mean beat +/- 1 SD")
ax.plot(ph, mn, "k", linewidth=2, label="mean beat")
for k in range(L):
    kern = np.ravel(ecg_gen_gmm(ph, 0, alphai[k:k + 1], bi[k:k + 1], tetai[k:k + 1])[0])
    ax.plot(ph, kern, "--", linewidth=1.2, label=f"kernel {names[k]}")
ax.plot(ph, np.ravel(ecg_gen_gmm(ph, 0, alphai, bi, tetai)[0]), "r", linewidth=1.5, label="sum of the kernels")
ax.set_xlabel("Cardiac phase (rad)")
ax.set_ylabel("Amplitude (mV)")
ax.set_title(f"Six Gaussian kernels model the mean beat (fit error {error_pct:.1f}%)")
ax.set_xlim(-np.pi, np.pi)
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.show()

# %% [markdown]
# The P and T kernels are wide and low, the Q, R and S kernels narrow. The kernels are fitted
# shapes, not the waves themselves: the Q kernel is much deeper than the small Q wave, because with
# the R kernel it shapes the steep upstroke of the QRS, and the wide negative kernel lowers the PR
# and ST segments. The small dip after the T wave is not modeled (no kernel was placed there).
#
# ## Synthetic ECG along the real phase
# The kernel model is evaluated along the phase of the real ECG, so every synthetic beat has the
# length of the real beat at the same place.
# %%
ECG = np.ravel(ecg_gen_gmm(phase, 0, alphai, bi, tetai)[0])
res = x - ECG
print(f"residual RMS {np.sqrt(np.mean(res ** 2)):.3f} mV (ECG RMS {np.sqrt(np.mean(x ** 2)):.3f} mV); "
      f"median residual {np.median(res):.3f} mV")

# %% [markdown]
# What to look for: over three beats the synthetic ECG (red) lies on the real one (black). The
# residual has three parts: the high-frequency noise of the record; a small negative offset between
# the beats (the median residual), because the mean beat was aligned on zero in the TP segment while
# the TP level of the baseline-removed record is slightly below zero; and short deflections at the
# QRS complexes and T waves, where small beat-to-beat changes of shape or timing give large sample
# differences.
# %%
t1, t2 = r[10] / fs - 0.5, r[12] / fs + 0.5  # three beats (s)
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True, layout="constrained")
ax[0].plot(t, x, "k", linewidth=1, label="real ECG (lead II)")
ax[0].plot(t, ECG, "r", linewidth=1.2, label="synthetic ECG")
ax[0].set_ylabel("Amplitude (mV)")
ax[0].set_title("The synthetic ECG follows the real ECG beat by beat")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax[1].plot(t, res, "b", linewidth=0.8, label="residual (real - synthetic)")
ax[1].set_ylabel("Amplitude (mV)")
ax[1].set_xlabel("Time (s)")
ax[1].set_title("Residual: noise and beat-to-beat morphology changes")
ax[1].set_ylim(ax[0].get_ylim())  # same scale as the ECG
ax[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
for a in ax:
    a.grid(True)
ax[1].set_xlim(t1, t2)
plt.show()

# %% [markdown]
# The residual is drawn on the scale of the ECG: it is small next to the beat. The model has a
# single beat shape, so a synthetic ECG built this way has none of the morphological variability of
# the real record (see example_ecg_gen_stochastic for random beat-to-beat variations).
