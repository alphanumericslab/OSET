"""ECG baseline wander estimates: median/mean sliding windows, lowpass, DFT and Kalman filters.

Baseline wander (a slow drift of the ECG caused by respiration, movements and electrode
impedance changes) must be removed before most ECG analyses. Several baseline estimators of OSET
are compared on the same ECG:

* sliding median (`baseline_sliding_window`, 0.3 s): robust to the QRS complexes, which are shorter
  than the window;
* two cascaded sliding windows (`baseline_sliding_window_twice`, 0.3 and 0.6 s), with medians or
  means: the second window smooths the steps of the first one;
* a zero-phase lowpass filter (0.1 Hz), a DFT-domain lowpass filter (0.7 Hz) and a Kalman lowpass
  filter (0.2 Hz).

What to look for: how each estimate follows a fast baseline jump (zoom), what is left in the
baseline-corrected ECG over a few beats, the edge artefact of the DFT filter (which treats the
record as periodic), and, on an ECG with a known added baseline, the RMS error of each method. The
baseline-corrected ECG is the ECG minus the estimate.

Python twin of matlab/examples/ecg/example_baseline_filters.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic import lp_filter_kalman
from oset.generic.filters import (
    baseline_knot_lines,
    baseline_sliding_window,
    baseline_sliding_window_twice,
    bp_filter_dft,
    lp_filter_zero_phase,
)
from oset.generic.quantization import mround

# %% [markdown]
# ## Data
# Lead aVL of a 15-lead PTB ECG (sample record ecg_0011, 1 kHz, in mV), the first 15 s; its baseline
# jumps by about 0.6 mV between 3.3 and 4 s.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
data = rec["data"][4, :15000]
t = np.arange(len(data)) / fs


# %% [markdown]
# ## Baseline estimates
# The window lengths and cut-off frequencies are the tuning values of the legacy demo.
# %%
def baselines(x):
    """The six baseline estimates of x, in the order of `names`."""
    return (baseline_sliding_window(x, fs * 0.3, "md"),
            baseline_sliding_window_twice(x, fs * 0.3, fs * 0.6, "md")[0],
            baseline_sliding_window_twice(x, fs * 0.3, fs * 0.6, "mn")[0],
            lp_filter_zero_phase(x, 0.1 / fs),
            bp_filter_dft(x, 0, 0.7 / fs),
            lp_filter_kalman(x, 0.2 / fs, mround(3 * fs), mround(0.5 * fs))[0])  # R adaptation (3 s), innovation monitoring (0.5 s)


names = ["median 0.3 s", "median 0.3 s + median 0.6 s", "mean 0.3 s + mean 0.6 s", "zero-phase lowpass 0.1 Hz",
         "DFT lowpass 0.7 Hz", "Kalman lowpass 0.2 Hz"]
colors = ["C0", "C1", "C2", "C3", "C4", "C5"]
b0, b1, b2, b3, b4, b5 = baselines(data)
b = np.vstack([np.ravel(v) for v in (b0, b1, b2, b3, b4, b5)])  # one estimate per row

# %% [markdown]
# ## The six estimates over 15 s
# (a) The sliding-window estimates and (b) the lowpass estimates, on the ECG (grey).
#
# What to look for: all estimates follow the slow drift and the jump at 3.3-4 s; the 0.1 Hz lowpass
# is the slowest to follow the jump, and the DFT lowpass bends away at both ends of the record.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 7), layout="constrained", sharex=True)
for a, idx, title in zip(ax, ((0, 1, 2), (3, 4, 5)), ("(a) Sliding-window estimates", "(b) Lowpass estimates")):
    a.plot(t, data, color="0.6", lw=0.8, label="ECG")
    for k in idx:
        a.plot(t, b[k], colors[k], lw=1.5, label=names[k])
    a.grid(True)
    a.set_ylabel("amplitude (mV)")
    a.set_title(title)
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].set_xlabel("time (s)")
fig.suptitle("Six baseline estimates of 15 s of lead aVL", fontsize=14)

# %% [markdown]
# ## Zoom on the baseline jump
# 2.5-6.5 s, all six estimates on the ECG.
#
# What to look for: the median and mean windows follow the jump within about 0.3 s, but the single
# 0.3 s median also climbs onto the T waves (around 5 and 6 s), which are as long as its window; the
# second window of the cascades smooths these bumps. The 0.1 Hz lowpass lags the jump by more than
# a second, the Kalman lowpass by a few tenths of a second, and the DFT lowpass overshoots it
# slightly.
# %%
zoom = (t >= 2.5) & (t <= 6.5)
plt.figure(figsize=(14, 5), layout="constrained")
plt.plot(t[zoom], data[zoom], color="0.6", lw=1, label="ECG")
for k in range(6):
    plt.plot(t[zoom], b[k, zoom], colors[k], lw=1.5, label=names[k])
plt.grid(True)
plt.xlabel("time (s)")
plt.ylabel("amplitude (mV)")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.title("Around a baseline jump: windows follow it, the 0.1 Hz lowpass lags behind")

# %% [markdown]
# ## The baseline-corrected ECG over three beats
# The ECG minus three of the estimates (the cascaded medians, the 0.1 Hz lowpass and the Kalman
# lowpass), 3.5-6.5 s, just after the jump.
#
# What to look for: with the cascaded medians the TP segments return to zero right after the jump;
# with the 0.1 Hz lowpass the beat after the jump sits on a residual baseline of about 0.2 mV, which
# would bias ST-level measurements; the Kalman lowpass leaves a smaller residual (about 0.05 mV).
# %%
zoom = (t >= 3.5) & (t <= 6.5)
plt.figure(figsize=(14, 5), layout="constrained")
for k in (1, 3, 5):
    plt.plot(t[zoom], data[zoom] - b[k, zoom], colors[k], lw=1.2, label=f"ECG - {names[k]}")
plt.axhline(0, color="k", lw=0.8)
plt.grid(True)
plt.xlabel("time (s)")
plt.ylabel("amplitude (mV)")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.title("Baseline-corrected ECG after the jump: the lowpass corrections leave a residual baseline")

# %% [markdown]
# ## Edge artefact of the DFT filter
# The first and the last second of the record: the ECG, the DFT lowpass estimate and the cascaded
# median estimate.
#
# What to look for: the DFT filter treats the record as one period of a periodic signal, so the
# baseline levels at its two ends (about -1.5 mV at the start, -0.5 mV at the end) are smoothed
# into each other: its estimate bends towards their mean near both ends, by up to about 0.5 mV.
# The sliding windows have no such artefact.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), layout="constrained", sharey=True)
for a, sel, title in zip(ax, (t <= 1, t >= t[-1] - 1), ("(a) The first second", "(b) The last second")):
    a.plot(t[sel], data[sel], color="0.6", lw=1, label="ECG")
    for k in (4, 1):
        a.plot(t[sel], b[k, sel], colors[k], lw=1.8, label=names[k])
    a.grid(True)
    a.set_xlabel("time (s)")
    a.set_title(title)
ax[0].set_ylabel("amplitude (mV)")
ax[1].legend(loc="upper left")
fig.suptitle("The DFT lowpass bends at both ends of the record (circular edge effect)", fontsize=14)

# %% [markdown]
# ## A known baseline: the error of each method
# To measure the errors, a reference ECG with a flat baseline is made from another 15 s of the same
# lead (40-55 s): R-peaks by `peak_det_likelihood`, then the baseline removed by straight lines
# between knots 80 ms before each R-peak, in the PR segment (`baseline_knot_lines`, level averaged
# over 20 ms), a method independent of the six compared here. A known baseline is added: a 0.25 Hz
# respiration-like sinusoid of 0.25 mV and a 0.4 mV step at 9 s rising over about 0.2 s (an
# electrode movement). The six methods estimate it; the error is the estimate minus the added
# baseline (the small residual wander of the reference is counted as error too).
# %%
ref_raw = rec["data"][4, 40000:55000]
r_peaks = peak_det_likelihood(ref_raw, fs)[2]
knots = r_peaks - mround(0.08 * fs)  # 80 ms before the R-peaks, in the PR segment
ref = baseline_knot_lines(ref_raw, knots[knots >= 0], mround(0.02 * fs))[0]
true_bl = 0.25 * np.sin(2 * np.pi * 0.25 * t) + 0.4 / (1 + np.exp(-(t - 9) / 0.04))  # mV
x_syn = ref + true_bl
err = np.vstack([np.ravel(v) for v in baselines(x_syn)]) - true_bl
inner = (t >= 1) & (t <= t[-1] - 1)
rms_all = np.sqrt(np.mean(err ** 2, axis=1))
rms_inner = np.sqrt(np.mean(err[:, inner] ** 2, axis=1))
for k in range(6):
    print(f"{names[k]:28s} RMS error {1000 * rms_all[k]:6.1f} uV (whole record), "
          f"{1000 * rms_inner[k]:6.1f} uV (1 s from the ends excluded)")

# %% [markdown]
# (a) The ECG with the known baseline and the baseline itself; (b) the error of each method (its
# estimate minus the true baseline) over the record; (c) the RMS errors, over the whole record and
# with the first and last second excluded.
#
# What to look for: the cascaded medians have the smallest error; the single median is pulled up by
# every T wave; the 0.1 Hz lowpass cannot follow the 0.25 Hz respiration nor the step, and the
# Kalman lowpass lags both. All the errors also sit some 30-50 uV above zero: the median or mean of
# the ECG over a beat is not its PR level (the T waves raise it), so these estimators place the
# baseline slightly above the isoelectric line of the reference. The known baseline starts and ends
# at similar levels, so the DFT lowpass has little edge artefact here (compare with the real record
# above, whose ends differ by about 1 mV).
# %%
fig, ax = plt.subplots(3, 1, figsize=(14, 10), layout="constrained")
ax[0].plot(t, x_syn, color="0.5", lw=0.8, label="reference ECG + known baseline")
ax[0].plot(t, true_bl, "k", lw=2, label="known baseline")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("(a) The test ECG: a flat-baseline ECG plus a respiration-like sinusoid and a step at 9 s")
for k in range(6):
    ax[1].plot(t, 1000 * err[k], colors[k], lw=1.2, label=names[k])
ax[1].axhline(0, color="k", lw=0.8)
ax[1].set_ylabel("error (uV)")
ax[1].set_title("(b) Estimate minus known baseline")
for a in ax[:2]:
    a.grid(True)
    a.set_xlabel("time (s)")
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
pos = np.arange(6)
ax[2].bar(pos - 0.2, 1000 * rms_all, 0.4, color="0.4", label="whole record")
ax[2].bar(pos + 0.2, 1000 * rms_inner, 0.4, color="C0", label="1 s from each end excluded")
ax[2].set_xticks(pos, [nm.replace(" + ", " +\n").replace("lowpass ", "lowpass\n") for nm in names])
ax[2].set_ylabel("RMS error (uV)")
ax[2].grid(True, axis="y")
ax[2].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[2].set_title("(c) RMS error of each method")
fig.suptitle("A known baseline: the error of each estimate", fontsize=14)
plt.show()
