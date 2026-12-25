r"""ECG phase from the R-peaks (phase-wrapped ECG), phase shifting and the phase-domain mean beat.

The cardiac phase is a key concept of OSET (Sameni et al., 2008): between two consecutive R-peaks,
the phase increases linearly from $-\pi$ to $\pi$, with the R-peak at 0 (`phase_calculator`). It
maps every sample to a position in the cardiac cycle, independently of the heart rate, so that beats
of different lengths can be compared and averaged in the phase domain
(`avg_beat_calculator_phase_domain`), and synchronous samples of different beats can be found.

What to look for: in part 1, the ECG wrapped around a cylinder by its phase (each beat makes one
turn); in part 2, the effect of a phase shift (`phase_shifter`), which moves the phase origin (e.g.
to start the cycle before the P wave); in part 3, the mean beat and its standard deviation in the
phase domain. The time plots show a 5 s window of the records (about six beats), so that each beat
and each turn of the phase can be seen; the phase is computed on the whole record.

Python twin of matlab/examples/ecg/example_ecg_phase_and_mean_beat.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import (
    avg_beat_calculator_phase_domain,
    peak_det_local_search,
    phase_calculator,
    phase_shifter,
)
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data
# Sample record ecg_0011 (PTB, 15 leads, 1 kHz, in mV) for parts 1 and 3, and the single-lead sample
# record ecg_0001 (1 kHz; amplitude unit not documented, a.u.) for part 2. `f` is the approximate heart
# rate (Hz) given to the R-peak detector, and `window` the 5 s window shown in the time plots (about six
# beats: the whole 60 s record would squeeze about 70 beats into the width of a figure).
# %%
f = 1  # approximate R-peak frequency (Hz)
rec = load_sample("ecg_0011")
fs = rec["fs"]
window = (10, 15)  # time window of the time plots (s)

# %% [markdown]
# ## Part 1: the ECG phase
# Lead vz (lead 15) of the 15-lead ECG, baseline removed (zero-phase lowpass at 0.7 Hz subtracted). (a)
# The ECG and its R-peaks; (b) its phase $\phi$ in $[-\pi, \pi)$ (zero at the R-peaks) and the same
# phase in $[0, 2\pi)$ ($\phi_{positive}$), with the R-peaks as dotted lines; (c) the ECG plotted versus
# the phase in 3-D, on the unit circle $(\cos\phi, \sin\phi)$: the whole 60 s record.
#
# What to look for: in (b) the phase increases linearly between consecutive R-peaks and wraps from
# $\pi$ to $-\pi$ half-way between them, whatever the length of the beat; in (c) every beat makes one
# turn of the cylinder and the beats are superimposed, with the R-peaks at $\phi = 0$ (the point
# $(1, 0)$).
# %%
# Part 1: the ECG phase (lead 15)
data = rec["data"][14]
t = np.arange(len(data)) / fs
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline wander removal
peaks1, _ = peak_det_local_search(x, f / fs)
phase1, phasepos1 = phase_calculator(peaks1)
I = np.flatnonzero(peaks1)
w = (t >= window[0]) & (t <= window[1])
Iw = I[(t[I] >= window[0]) & (t[I] <= window[1])]
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
ax[0].plot(t[w], x[w], "b", label="ECG (lead vz)")
ax[0].plot(t[Iw], x[Iw], "ro", label="R-peaks")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("(a) The ECG and its R-peaks")
ax[1].plot(t[w], phasepos1[w], "c--", label=r"$\phi_{positive}$ in $[0, 2\pi)$")
ax[1].plot(t[w], phase1[w], "g", linewidth=2, label=r"$\phi$ in $[-\pi, \pi)$")
for k, i in enumerate(Iw):
    ax[1].axvline(t[i], color="r", ls=":", lw=1, label="R-peaks" if k == 0 else None)
ax[1].set_ylabel("phase (rad)")
ax[1].set_xlabel("time (s)")
ax[1].set_title("(b) The ECG phase")
for a in ax:
    a.grid(True)
    a.legend(loc="upper right", ncol=3)
    a.margins(y=0.2)
fig.suptitle(f"ECG phase from the R-peaks (ecg_0011, lead vz, {window[0]}-{window[1]} s)", fontsize=14)
ax = plt.figure(figsize=(8, 7), layout="constrained").add_subplot(projection="3d")
ax.plot(np.cos(phase1), np.sin(phase1), x, lw=0.5, label="ECG (lead vz), 60 s")
ax.set_title("(c) The phase-wrapped ECG (ecg_0011, lead vz, whole record)")
ax.set_xlabel(r"$\cos\phi$")
ax.set_ylabel(r"$\sin\phi$")
ax.set_zlabel("amplitude (mV)")
ax.legend(loc="upper left")

# %% [markdown]
# ## Part 2: phase shifting
# A shift of $-\pi/5$ of the phase of the single-lead ECG ecg_0001, baseline removed as above. (a) The
# ECG and its R-peaks; (b) the phase and the shifted phase.
#
# What to look for: the shifted phase is the phase delayed by $\pi/5$ (a tenth of a cycle): its zero
# crossings come a tenth of a beat after the R-peaks, and its wraps from $\pi$ to $-\pi$ move
# likewise; the shift moves the origin of the cycle, not the R-peaks.
# %%
# Part 2: phase shifting (single-lead ECG)
rec2 = load_sample("ecg_0001")
fs2 = rec2["fs"]
data = rec2["data"][0]
t = np.arange(len(data)) / fs2
x2 = data - lp_filter_zero_phase(data, 0.7 / fs2)  # baseline wander removal
peaks2, _ = peak_det_local_search(x2, f / fs2)
phase2, _ = phase_calculator(peaks2)
pphase2 = phase_shifter(phase2, -np.pi / 5)
I2 = np.flatnonzero(peaks2)
w = (t >= window[0]) & (t <= window[1])
Iw = I2[(t[I2] >= window[0]) & (t[I2] <= window[1])]
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
ax[0].plot(t[w], x2[w], "b", label="ECG")
ax[0].plot(t[Iw], x2[Iw], "ro", label="R-peaks")
ax[0].set_ylabel("amplitude (a.u.)")
ax[0].set_title("(a) The ECG and its R-peaks")
ax[1].plot(t[w], phase2[w], "c--", label="phase")
ax[1].plot(t[w], pphase2[w], "g", label=r"phase shifted by $-\pi/5$")
for k, i in enumerate(Iw):
    ax[1].axvline(t[i], color="r", ls=":", lw=1, label="R-peaks" if k == 0 else None)
ax[1].set_ylabel("phase (rad)")
ax[1].set_xlabel("time (s)")
ax[1].set_title("(b) The phase and the shifted phase")
for a in ax:
    a.grid(True)
    a.legend(loc="upper right", ncol=3)
    a.margins(y=0.2)
fig.suptitle(f"Phase shifting (ecg_0001, {window[0]}-{window[1]} s)", fontsize=14)

# %% [markdown]
# ## Part 3: the mean beat in the phase domain
# Lead aVL (lead 5) of ecg_0011, the first 15 s, baseline removed; 500 phase bins (`bins` = fs/2, a
# bin of 2π/500 rad, about 2 ms at 60 beats per minute). The mean beat (red) with a band of plus or minus
# half the standard deviation of the beats in each bin (blue, the legacy display), versus the phase.
#
# What to look for: the P wave before $\phi = 0$, the QRS complex at $\phi = 0$ and the T wave after
# it; the band is widest where the beats differ most (the QRS, where a small jitter of the R-peaks
# gives a large amplitude difference, and the T wave).
# %%
# Part 3: the mean beat in the phase domain (lead 5)
data = rec["data"][4, :15000]
x = data - lp_filter_zero_phase(data, 0.7 / fs)
peaks3, _ = peak_det_local_search(x, f / fs)
phase3, _ = phase_calculator(peaks3)
pphase3 = phase_shifter(phase3, 0)
ECGmean, ECGsd, meanphase, *_ = avg_beat_calculator_phase_domain(x, pphase3, int(fs / 2), 1)
plt.figure(figsize=(14, 5), layout="constrained")
plt.fill_between(meanphase, ECGmean - ECGsd / 2, ECGmean + ECGsd / 2, color="b", alpha=0.3, lw=0,
                 label="mean ± SD/2")
plt.plot(meanphase, ECGmean, "r", label="mean beat")
plt.legend(loc="upper left")
plt.xlabel("phase (rad)")
plt.ylabel("amplitude (mV)")
plt.xlim(-np.pi, np.pi)
plt.grid(True)
plt.title("The mean beat in the phase domain (ecg_0011, lead aVL, first 15 s, 500 phase bins)")
plt.show()
