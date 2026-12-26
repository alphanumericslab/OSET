"""Systolic, diastolic, mean and pulse pressure trends of a continuous blood pressure waveform.

A continuous blood pressure waveform (an arterial line, or a volume-clamp finger cuff) swings at every heart
beat between the diastolic pressure (its trough) and the systolic pressure (its peak). bp_features finds the
peak and the trough of every beat and returns the two pressures as smooth time series of the length of the
waveform, with the mean arterial pressure MAP = SBP/3 + 2 DBP/3 and the pulse pressure PP = SBP - DBP.

OSET has no blood pressure recording, so the waveform here is synthetic, with known systolic and diastolic
pressures: each beat is a systolic wave followed by a smaller dicrotic wave, scaled between a diastolic
pressure and a systolic pressure that change slowly, at a pulse rate that varies around 72 beats/min, with
measurement noise.

What to look for: one peak and one trough per beat, and envelopes that lie on the true systolic and diastolic
pressures, within about 1 mmHg away from the two ends of the record. Try a faster change of the pressures
(the envelopes follow only what is slower than f_trend), a pulse rate far from f_pulse, or a valid range that
excludes part of the waveform.

Python twin of matlab/examples/generic/example_bp_features.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import rand
from oset.bp import bp_features
from oset.generic.random import rng

# %% [markdown]
# ## A synthetic blood pressure waveform with known pressures
# 120 s at 100 Hz, in mmHg. The pulse rate is 72 beats/min (1.2 Hz), modulated by +/-3 beats/min every 10 s.
# Within a beat (phase 0 to 1) the pulse is a systolic Gaussian wave at phase 0.25 followed by a dicrotic wave
# (0.35 of its height) at phase 0.55, scaled to span 0 to 1; the waveform is DBP(t) + (SBP(t) - DBP(t)) x pulse,
# with SBP(t) = 120 + 10 sin(2 pi t / 60) and DBP(t) = 80 + 5 sin(2 pi t / 90) mmHg. Uniform white noise of
# standard deviation 0.3 mmHg (rand after rng(0): the same numbers in MATLAB and Python) is added.
# %%
fs = 100.0  # Hz
t = np.arange(int(120 * fs)) / fs  # s
f_pulse = 1.2  # Hz: 72 beats/min
phase = np.mod(f_pulse * t + 0.08 * np.sin(2 * np.pi * 0.1 * t), 1)  # beat phase, 0 to 1
pulse = np.exp(-((phase - 0.25) ** 2) / (2 * 0.07 ** 2)) + 0.35 * np.exp(-((phase - 0.55) ** 2) / (2 * 0.09 ** 2))
pulse = (pulse - pulse.min()) / (pulse.max() - pulse.min())  # 0 at the trough, 1 at the peak
sbp_true = 120 + 10 * np.sin(2 * np.pi * t / 60)  # mmHg
dbp_true = 80 + 5 * np.sin(2 * np.pi * t / 90)  # mmHg
noise_sd = 0.3  # mmHg
rng(0)
bp = dbp_true + (sbp_true - dbp_true) * pulse + noise_sd * np.sqrt(12) * (rand(1, len(t)).ravel() - 0.5)  # mmHg

# %% [markdown]
# ## The peak and the trough of every beat
# `bp_features` needs the expected pulse rate (here 1.2 Hz), which sets the window in which one maximum and one
# minimum are searched for; the trend cutoff keeps its default (0.05 Hz: changes slower than 20 s).
#
# What to look for in the figure (10 s of the record): one systolic peak (red) and one diastolic trough (blue) per
# beat; the dicrotic wave after each peak is not taken for a beat.
# %%
f_trend = 0.05  # Hz
feat = bp_features(bp, fs, f_pulse, f_trend)
i_sbp = feat["sbp_indexes"]
i_dbp = feat["dbp_indexes"]
num_beats_true = int(np.sum(np.diff(phase) < 0))  # phase wraps: one per beat
print(f"{len(i_sbp)} systolic peaks and {len(i_dbp)} diastolic troughs; {num_beats_true} beat starts in the record")

t_lim = (30.0, 40.0)  # s shown
fig, ax = plt.subplots(figsize=(14, 4.5))
ax.plot(t, bp, "k", linewidth=0.8, label="blood pressure waveform")
ax.plot(t[i_sbp], bp[i_sbp], "rv", markersize=7, label="systolic peaks")
ax.plot(t[i_dbp], bp[i_dbp], "b^", markersize=7, label="diastolic troughs")
ax.set_xlim(t_lim)
ax.set_xlabel("time (s)")
ax.set_ylabel("pressure (mmHg)")
ax.set_title("One systolic peak and one diastolic trough per beat")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
fig.tight_layout()

# %% [markdown]
# ## The pressure trends against the truth
# The systolic and diastolic series are the envelopes of the beat values, smoothed at `f_trend`. They are compared
# with the true pressures away from the first and last 20 s (1/`f_trend`), where the lowpass filter has signal on
# one side only.
#
# What to look for in the figure: the two envelopes (red and blue) lie on the true pressures (black dashes) and
# enclose the waveform (gray); the mean arterial pressure (green) is one third of the way from the diastolic to
# the systolic pressure.
# %%
sbp = feat["sbp"]
dbp = feat["dbp"]
inner = (t >= 1 / f_trend) & (t <= t[-1] - 1 / f_trend)
err_sbp = np.max(np.abs(sbp[inner] - sbp_true[inner]))  # mmHg
err_dbp = np.max(np.abs(dbp[inner] - dbp_true[inner]))  # mmHg
map_true = sbp_true / 3 + 2 * dbp_true / 3
err_map = np.max(np.abs(feat["map"][inner] - map_true[inner]))  # mmHg
err_pp = np.max(np.abs(feat["pp"][inner] - (sbp_true[inner] - dbp_true[inner])))  # mmHg
print(f"largest errors from 20 s to 100 s: SBP {err_sbp:.2f}, DBP {err_dbp:.2f}, MAP {err_map:.2f}, "
      f"PP {err_pp:.2f} mmHg")

fig, ax = plt.subplots(figsize=(14, 5))
ax.plot(t, bp, color="0.8", linewidth=0.5, label="blood pressure waveform")
ax.plot(t, sbp, "C3", linewidth=2, label="systolic pressure (sbp)")
ax.plot(t, dbp, "C0", linewidth=2, label="diastolic pressure (dbp)")
ax.plot(t, feat["map"], "C2", linewidth=2, label="mean arterial pressure (map)")
ax.plot(t, sbp_true, "k--", linewidth=1, label="true systolic and diastolic")
ax.plot(t, dbp_true, "k--", linewidth=1)
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("pressure (mmHg)")
err_max = max(err_sbp, err_dbp)  # mmHg
ax.set_title(f"The envelopes follow the true pressures (largest error {err_max:.1f} mmHg from 20 to 100 s)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
fig.tight_layout()

plt.show()
