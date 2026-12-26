"""Rising and falling segments of an electrodermal activity (EDA) signal.

The skin conductance rises within a few seconds after a stimulus (a skin conductance response) and recovers
slowly. eda_features smooths the EDA, divides it at its local maxima and minima, and describes every rising
segment (trough to peak) and every falling segment (peak to trough) by its level change, its duration and its
mean and median level; the features are returned per segment and as time series of the length of the signal.

OSET has no EDA recording, so the signal here is synthetic, with responses of known onset, amplitude and rise
time: at each response the conductance rises by a known amount in a known time and then decays
exponentially toward the resting level until the next response.

What to look for: every response is found as one rising segment that starts near its true onset; the measured
amplitudes agree with the true ones within a few percent, and the rise times are a few tenths of a second
longer than the true ones, since the turning points of a noisy signal are not sharply defined. Try more noise
(the turning points move further), or two responses closer than the search window 1/f_peaks.

Reference: W. Boucsein, Electrodermal Activity, 2nd ed., Springer, 2012, doi:10.1007/978-1-4614-1126-0.

Python twin of matlab/examples/generic/example_eda_features.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import rand
from oset.eda import eda_features
from oset.generic.random import rng

# %% [markdown]
# ## A synthetic EDA with known responses
# 120 s at 50 Hz, in microsiemens (uS). The resting level is 4 uS and the record starts 0.6 uS above it, in the
# recovery of an earlier response. Six responses start at known times; each rises by its amplitude (`amp_true`,
# uS) in its rise time (`rise_true`, s), as a quarter of a sine (steep at the onset, flat at the peak), and the
# level then decays exponentially (time constant 8 s) toward the resting level until the next response. Uniform
# white noise of standard deviation 0.01 uS (rand after rng(0): the same numbers in MATLAB and Python) is added.
# %%
fs = 50.0  # Hz
t = np.arange(int(120 * fs)) / fs  # s
rest = 4.0  # uS
tau = 8.0  # s, time constant of the recovery
onset_true = np.array([10.0, 28.0, 45.0, 62.0, 85.0, 100.0])  # s
amp_true = np.array([0.5, 1.0, 0.3, 0.8, 0.6, 0.4])  # uS
rise_true = np.array([2.0, 3.0, 1.5, 2.5, 2.0, 1.5])  # s
eda_clean = np.full(len(t), rest)
level_0 = rest + 0.6  # uS, level at the first sample
before = t < onset_true[0]
eda_clean[before] = rest + (level_0 - rest) * np.exp(-t[before] / tau)
level = rest + (level_0 - rest) * np.exp(-onset_true[0] / tau)  # level at the onset of the current response
for k in range(len(onset_true)):
    t_peak = onset_true[k] + rise_true[k]
    t_next = onset_true[k + 1] if k + 1 < len(onset_true) else np.inf
    rising = (t >= onset_true[k]) & (t < t_peak)
    eda_clean[rising] = level + amp_true[k] * np.sin(0.5 * np.pi * (t[rising] - onset_true[k]) / rise_true[k])
    falling = (t >= t_peak) & (t < t_next)
    eda_clean[falling] = rest + (level + amp_true[k] - rest) * np.exp(-(t[falling] - t_peak) / tau)
    level = rest + (level + amp_true[k] - rest) * np.exp(-(t_next - t_peak) / tau)  # where the next response starts
noise_sd = 0.01  # uS
rng(0)
eda = eda_clean + noise_sd * np.sqrt(12) * (rand(1, len(t)).ravel() - 0.5)  # uS

# %% [markdown]
# ## Rising and falling segments
# The smoothing cutoff is 1 Hz (a response lasts seconds, so only the noise is removed) and the search window is
# 5 s (`f_peaks` = 0.2 Hz: responses at least 5 s apart). The segments are returned as sample indexes (0-based in
# Python, 1-based in MATLAB).
#
# What to look for in the figure: the smoothed EDA (black) on the noisy one (gray); each rising segment (red) runs
# from a trough (blue mark) to the next peak (red mark) and starts near the true onset of a response (dotted line).
# %%
f_smooth = 1.0  # Hz
f_peaks = 0.2  # Hz
feat = eda_features(eda, fs, f_smooth, f_peaks)
eda_lp = feat["eda_lp"]
rise = feat["rise_segments"]
fall = feat["fall_segments"]
print(f"{len(rise['onset'])} rising and {len(fall['onset'])} falling segments; {len(onset_true)} true responses")

fig, ax = plt.subplots(figsize=(14, 5))
ax.plot(t, eda, color="0.7", linewidth=0.8, label="EDA")
ax.plot(t, eda_lp, "k", linewidth=1, label="smoothed EDA (eda_lp)")
for k in range(len(rise["onset"])):
    seg = slice(rise["onset"][k], rise["offset"][k] + 1)
    ax.plot(t[seg], eda_lp[seg], "C3", linewidth=3, label="rising segments" if k == 0 else None)
ax.plot(t[feat["peak_indexes"]], eda_lp[feat["peak_indexes"]], "rv", markersize=7, label="maxima")
ax.plot(t[feat["nadir_indexes"]], eda_lp[feat["nadir_indexes"]], "b^", markersize=7, label="minima")
for k, o in enumerate(onset_true):
    ax.axvline(o, color="k", linestyle=":", linewidth=0.8, label="true onsets" if k == 0 else None)
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("skin conductance (uS)")
ax.set_title("Each response is one rising segment, from a minimum to the next maximum")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
fig.tight_layout()

# %% [markdown]
# ## The measured responses against the truth
# Each response is matched with the rising segment that starts nearest to its true onset (within 1 s). The
# level changes slowly just before an onset and around a peak, so the noise moves the minimum and the maximum by
# a few tenths of a second along a nearly flat stretch: the amplitude is hardly changed, but the measured rise is
# longer than the true one.
#
# What to look for in the figure: the measured amplitudes (left) lie on the line of identity; the measured rise
# times (right) are 0.2 to 0.6 s above it.
# %%
t_onset = rise["onset"] / fs  # s (0-based sample indexes)
matched = np.array([int(np.argmin(np.abs(t_onset - o))) for o in onset_true])  # the segment of each response
found = np.abs(t_onset[matched] - onset_true) < 1.0  # within 1 s of the true onset
amp_est = rise["amp"][matched[found]]  # uS
rise_est = rise["width"][matched[found]]  # s
print("response  onset (s)  amplitude true/measured (uS)  rise time true/measured (s)")
for j, k in enumerate(np.flatnonzero(found)):
    print(f"{k + 1:8d} {onset_true[k]:10.1f} {amp_true[k]:15.2f} / {amp_est[j]:.2f} "
          f"{rise_true[k]:18.2f} / {rise_est[j]:.2f}")
print("responses without a rising segment:", (np.flatnonzero(~found) + 1).tolist())

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
for a, truth, est, name, unit in ((ax[0], amp_true[found], amp_est, "amplitude", "uS"),
                                  (ax[1], rise_true[found], rise_est, "rise time", "s")):
    lim = [0, 1.2 * max(truth.max(), est.max())]
    a.plot(lim, lim, "k--", linewidth=1, label="identity")
    a.plot(truth, est, "o", color="C3", markersize=8, label="responses")
    a.set_xlim(lim)
    a.set_ylim(lim)
    a.set_xlabel(f"true {name} ({unit})")
    a.set_ylabel(f"measured {name} ({unit})")
    a.set_title(f"Response {name}: measured against true")
    a.legend(loc="upper left", fontsize=8)
    a.grid(True)
fig.tight_layout()

# %% [markdown]
# ## The features as time series
# Each feature is also returned as a signal of the length of the EDA, for use with other signals on the same time
# base: the value of a segment is held over its samples, interpolated between the segments and smoothed.
#
# What to look for in the figure: the series `rise_amp` (line) passes through the amplitude of every rising segment
# (marks, drawn at the middle of the segment) and moves gradually from one response to the next.
# %%
t_mid = 0.5 * (rise["onset"] + rise["offset"]) / fs  # s
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t, feat["rise_amp"], "C3", linewidth=1.5, label="rise_amp (time series)")
ax.plot(t_mid, rise["amp"], "ko", markersize=7, label="amplitude of each rising segment")
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("rise amplitude (uS)")
ax.set_title("The rise amplitude as a time series: held over each segment, interpolated in between")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
fig.tight_layout()

plt.show()
