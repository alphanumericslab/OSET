"""Synthetic ECG by beat-wise time warping of randomized phase-domain Gaussian templates.

`ecg_gen_warping` generates a synthetic ECG beat by beat: for each beat, the Gaussian kernel
parameters and the beat duration are varied randomly, the beat template is computed in the phase
domain (a fixed number of phase bins), and it is warped in time to the duration of the beat
(`warping_transform`). This produces realistic beat-to-beat variations of both the morphology and
the heart rate.

What to look for: the R-peaks fall where the phase crosses 0, and the phase wraps from π to -π
between the T-wave and the next P-wave; the beats have slightly different shapes and durations, and
a shorter beat has a steeper phase. Try other deviation fractions or another warping order.

Python counterpart of matlab/examples/modeling/example_ecg_gen_warping.m.
Reza Sameni, 2023 (Python version 2026)
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_ecg_params

from oset.ecg.modeling import ecg_gen_warping

# %% [markdown]
# ## Model parameters
# 75 bpm with 10% of beat-wise variations of the heart rate and of the kernel parameters.
# The kernel amplitudes of `datasets/ecg-parameters-dataset` have no documented unit, so
# the ECG is plotted in the units of the parameter set.
# %%
params = load_ecg_params("params_00001", 1)
p = {"alpha": params["a"], "b": params["b"], "theta": params["theta"],
     "f": 75 / 60, "f_deviations": 0.1, "delta_alpha": 0.1, "delta_theta": 0.1, "delta_b": 0.1}

# %% [markdown]
# ## Simulation
# 10 s at 1 kHz, 200 phase bins, cubic warping.
# %%
warping_order = 3
T, fs, phase_bins = 10.0, 1000, 200
N = round(T * fs)

ecg, phi = ecg_gen_warping(N, fs, p, phase_bins, warping_order)

# %% [markdown]
# ## Results
# The phase runs from -π to π in every beat and crosses 0 at the R-wave: the R-wave kernel of this
# parameter set is centered at 0.017 rad (2 ms after phase 0 at 75 bpm). It wraps from π to -π
# between the T-wave and the next P-wave.
# %%
time = np.arange(N) / fs
r0 = np.flatnonzero((phi[1:] >= 0) & (phi[:-1] < 0)) + 1  # samples where the phase crosses 0
wraps = np.flatnonzero(np.diff(phi) < -np.pi) + 1          # first samples after the phase wraps
rr = np.diff(r0) / fs                                       # beat-to-beat intervals (s)
print(f"{len(r0)} beats; RR interval {1000 * rr.min():.0f} to {1000 * rr.max():.0f} ms "
      f"({60 / rr.max():.1f} to {60 / rr.min():.1f} bpm)")

# %% [markdown]
# **Figure 1.** Four seconds of the ECG (top) and of its cardiac phase (bottom) on a shared time
# axis. Dashed lines and red markers: the samples where the phase crosses 0, which fall on the
# R-peaks; dotted lines and black crosses: the ±π wraps, between the T-wave and the next P-wave.
# %%
win = (time >= 2) & (time < 6)
rw, ww = r0[win[r0]], wraps[win[wraps]]
fig, axs = plt.subplots(2, 1, sharex=True, figsize=(14, 7))
axs[0].plot(time[win], ecg[win], label="ECG")
axs[0].plot(time[rw], ecg[rw], "v", color="C3", label="Phase = 0")
axs[0].set_ylabel("Amplitude\n(parameter-set units)")
axs[0].set_title("Synthetic ECG by beat-wise warping")
axs[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
axs[1].plot(time[win], phi[win], "k")
axs[1].plot(time[rw], phi[rw], "o", color="C3", label="Phase = 0 (R-peak)")
axs[1].plot(time[ww] - 0.5 / fs, np.pi * np.ones(len(ww)), "kx", markersize=9, label="±π wrap")
axs[1].set_yticks([-np.pi, 0, np.pi], ["-π", "0", "π"])
axs[1].set_ylabel("Phase (rad)")
axs[1].set_xlabel("Time (s)")
axs[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for ax in axs:
    for r in rw:
        ax.axvline(time[r], color="C3", linestyle="--", linewidth=0.8)
    for w in ww:
        ax.axvline(time[w], color="k", linestyle=":", linewidth=0.8)
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 2.** The complete beats against the time from their phase-0 sample (left; different
# durations) and against their cardiac phase (right): in the phase domain all the beats share the
# same axis, and the warping stretches or compresses each one to its own duration.
# %%
starts = np.r_[0, wraps]
ends = np.r_[wraps, N]
fig, axs = plt.subplots(1, 2, sharey=True, figsize=(14, 5))
for s, e in zip(starts[1:-1], ends[1:-1]):  # complete beats only
    r = s + np.argmax(phi[s:e] >= 0)
    axs[0].plot((np.arange(s, e) - r) / fs, ecg[s:e], linewidth=0.8)
    axs[1].plot(phi[s:e], ecg[s:e], linewidth=0.8)
axs[0].set_xlabel("Time from the phase-0 sample (s)")
axs[0].set_ylabel("Amplitude (parameter-set units)")
axs[0].set_title("Beats in time")
axs[1].set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi], ["-π", "-π/2", "0", "π/2", "π"])
axs[1].set_xlabel("Cardiac phase (rad)")
axs[1].set_title("The same beats in phase")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 3.** The phase slope of each beat (top, rad/s: 2π divided by the beat duration) and the
# heart rate between consecutive phase-0 samples (bottom, bpm): a steeper phase is a faster beat.
# %%
dur = (ends - starts)[1:-1] / fs  # durations of the complete beats (s)
fig, axs = plt.subplots(2, 1, sharex=True, figsize=(14, 6))
axs[0].stem(np.arange(2, len(dur) + 2), 2 * np.pi / dur, basefmt=" ")
axs[0].set_ylabel("Phase slope (rad/s)")
axs[0].set_title("Phase slope per beat")
axs[1].stem(np.arange(2, len(rr) + 2), 60 / rr, linefmt="C1-", markerfmt="C1o", basefmt=" ")
axs[1].set_ylabel("Heart rate (bpm)")
axs[1].set_xlabel("Beat number")
axs[1].set_title("Heart rate from the intervals between phase-0 samples")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()
