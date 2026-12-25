"""Baseline wander removal and outlier (spike) filters on a 12-lead ECG.

A known baseline drift (a slow sine and a linear trend) is added to lead II of a PTB-XL ECG and
estimated by median filters (baseline_filter), a trimmed moving mean (trimmed_filter), a Tikhonov
smoothness prior (smoothness_prior_filter_tikhonov), a polynomial fit (polynomial_fit) and straight
lines between knots placed before the QRS complexes (baseline_knot_lines). Spikes are then added and
removed by the outlier filters (outlier_filter, outlier_filter_median).

The baseline wander of an ECG (respiration, electrode motion, sweat) is a slow drift, below about
0.5-1 Hz, under the P-QRS-T waves. Each method separates it from the ECG differently: sliding
medians ignore the sharp QRS complexes; the smoothness prior finds the smoothest curve close to the
signal; a polynomial follows a smooth trend over the whole record; the knot lines join the signal
levels in the PR segments, where the ECG is close to isoelectric, and leave the ST-T waves
untouched. Spikes (impulsive artifacts) are removed by comparing every sample with a local median
or mean.

What to look for: the RMS difference between each baseline estimate and the added drift (it also
contains the record's own baseline wander), the corrected level at the knots (a few tens of uV at
most: the knot level is the mean of several samples), and the spikes removed by both outlier filters:
outlier_filter_median keeps the QRS complexes, while outlier_filter also clips a few of their sharp
peaks (its threshold is on the first differences, which are large on the QRS complexes too). Try
other window lengths, regularization weights and polynomial orders.

Python twin of matlab/examples/generic/example_baseline_outlier_filters.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import (
    baseline_filter,
    baseline_knot_lines,
    outlier_filter,
    outlier_filter_median,
    smoothness_prior_filter_tikhonov,
    trimmed_filter,
)
from oset.generic.modeling import polynomial_fit

# %% [markdown]
# ## Data
# Lead II of the 12-lead PTB-XL record ecg_0006 (10 s, fs = 500 Hz, in uV: 1000 per mV) with an
# added drift of 300 uV at 0.15 Hz (a breathing-like wander) and a linear trend of 100 uV/s.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]  # Hz
s = rec["data"][1]  # uV: lead II
t = np.arange(len(s)) / fs  # s
drift = 300.0 * np.sin(2 * np.pi * 0.15 * t) + 100.0 * t  # uV
x = s + drift


def rms_to_drift(b):
    e = np.ravel(b) - drift
    return np.sqrt(np.mean((e - np.mean(e)) ** 2))


# %% [markdown]
# ## Baseline estimates
# baseline_filter 'MDMN' takes a moving median of 0.4 s (longer than a QRS complex, so that it
# ignores it) and smooths it by a moving mean of 0.6 s; trimmed_filter takes the mean of the central
# samples of a 1 s window (the 200 largest and smallest samples are discarded); the Tikhonov
# smoothness prior of second order with the weight 1e6 gives a curve with very small second
# differences; polynomial_fit fits a polynomial of order 4 to the whole record (enough for a sine of
# 1.5 cycles and a trend). The lower panel shows the difference between each estimate and the added
# drift (mean removed): what remains is the record's own wander and what each method lets through
# from the ECG waves.
# %%
w_median = round(0.4 * fs) + 1  # samples: odd, longer than a QRS complex
w_mean = round(0.6 * fs) + 1  # samples: smooths the median steps
w_trim = round(1.0 * fs) + 1  # samples: about one beat
n_trim = 200  # samples discarded at each end of the sorted window
lam = 1e6  # Tikhonov weight: the larger, the smoother the baseline
poly_order = 4
bl = {"baseline_filter (MDMN)": baseline_filter(x, "MDMN", {"wlen1": w_median, "wlen2": w_mean})[0],
      "trimmed_filter": trimmed_filter(x, "trmean", w_trim, n_trim),
      "smoothness_prior_filter_tikhonov": smoothness_prior_filter_tikhonov(x, 2, lam),
      "polynomial_fit": polynomial_fit(x, fs, poly_order)[0]}
fig, ax = plt.subplots(2, 1, figsize=(11, 8))
ax[0].plot(t, x, color="0.7", label="ECG + drift")
ax[0].plot(t, drift, "k", lw=1.5, label="added drift")
for name, b in bl.items():
    print(f"{name:34s} RMS difference to the drift {rms_to_drift(b):6.1f} uV")
    ax[0].plot(t, np.ravel(b), label=name)
    e = np.ravel(b) - drift
    ax[1].plot(t, e - np.mean(e), label=name)
ax[0].grid(True); ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("uV"); ax[0].legend(loc="upper left", fontsize=8)
ax[0].set_title("Baseline estimates: all follow the added drift (black) under the ECG")
ax[1].grid(True); ax[1].set_xlabel("time (s)"); ax[1].set_ylabel("uV"); ax[1].legend(loc="upper left", fontsize=8)
ax[1].set_title("Estimate minus the added drift: the record's own wander and what each method takes from the ECG")
fig.tight_layout()

# %% [markdown]
# ## Straight lines between knots
# The R peaks are detected by peak_det_likelihood and a knot is placed 70 ms before each of them, in
# the PR segment. baseline_knot_lines joins the mean levels of the 5 samples (10 ms) ending at the
# knots by straight lines. The knot indexes are printed (1-based in MATLAB, 0-based in Python). The
# lower panel zooms on 3 s of the corrected ECG: the PR segments, at the knots, are at zero, and the
# ST segments and T waves keep their shape.
# %%
r_peaks = np.asarray(peak_det_likelihood(s, fs)[2], dtype=int)
knots = r_peaks - round(0.07 * fs)  # samples: 70 ms before the R peaks
knot_window = 5  # samples (10 ms) averaged at every knot
y_knots, b_knots = baseline_knot_lines(x, knots, window=knot_window)
y_knots, b_knots = np.ravel(y_knots), np.ravel(b_knots)
print("knots:", knots)
print(f"baseline_knot_lines                RMS difference to the drift {rms_to_drift(b_knots):6.1f} uV")
print("corrected level at the knots (uV):", np.round(y_knots[knots], 1))
fig, ax = plt.subplots(2, 1, figsize=(11, 8))
ax[0].plot(t, x, lw=1, label="ECG + drift")
ax[0].plot(t, b_knots, lw=1, label="knot-line baseline")
ax[0].plot(knots / fs, b_knots[knots], "ko", label="knots")
ax[0].grid(True); ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("uV"); ax[0].legend(loc="upper left", fontsize=8)
ax[0].set_title("Knot-line baseline: straight lines between the levels of the PR segments")
ax[1].plot(t, y_knots, lw=1, label="corrected ECG")
ax[1].plot(knots / fs, y_knots[knots], "ko", label="knots")
ax[1].axhline(0, color="k", ls=":")
ax[1].set_xlim(2, 5); ax[1].grid(True); ax[1].set_xlabel("time (s)"); ax[1].set_ylabel("uV")
ax[1].legend(loc="upper right", fontsize=8)
ax[1].set_title("Corrected ECG (zoom): the PR segments at zero, the ST-T waves untouched")
fig.tight_layout()

# %% [markdown]
# ## Spike removal
# Spikes of +-1500 uV are added to the corrected ECG every 0.73 s (alternating in sign). outlier_filter
# replaces the samples whose first difference exceeds the 99th percentile of the absolute first
# differences by the local median of 11 samples; outlier_filter_median replaces the samples farther
# than 500 uV from the median of a 7-sample window (14 ms, shorter than the QRS complex) and also
# returns a low-passed version (cutoff 0.1 of fs, i.e. 50 Hz). The lower panel shows what each filter
# leaves of the spikes or changes in the ECG: its difference from the spike-free ECG.
# %%
spikes = np.arange(round(0.5 * fs), len(t), round(0.73 * fs))  # samples
xs = y_knots.copy()
xs[spikes] += 1500.0 * (-1.0) ** np.arange(len(spikes))  # uV
half_wlen = 5  # samples: a window of 11 samples (22 ms)
diff_pct = 99  # percent: the largest 1% of the first differences
y_out = np.ravel(outlier_filter(xs, "MEDIAN", half_wlen, diff_pct))
y_med, y_med_lp = outlier_filter_median(xs, 7, 500.0, 0.1)
y_med = np.ravel(y_med)
for name, y in (("with spikes", xs), ("outlier_filter", y_out), ("outlier_filter_median", y_med)):
    print(f"{name:22s} largest deviation from the spike-free ECG {np.max(np.abs(y - y_knots)):7.1f} uV")
fig, ax = plt.subplots(2, 1, figsize=(11, 8))
ax[0].plot(t, xs, color="0.7", label="ECG with spikes")
ax[0].plot(t, y_med, lw=1, label="outlier_filter_median")
ax[0].set_xlim(0, 3); ax[0].grid(True); ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("uV")
ax[0].legend(loc="lower left", fontsize=8)
ax[0].set_title("Spike removal: the spikes (grey) are replaced by local medians, the QRS complexes are kept")
ax[1].plot(t, y_out - y_knots, lw=1, label="outlier_filter")
ax[1].plot(t, y_med - y_knots, lw=1, label="outlier_filter_median")
ax[1].set_xlim(0, 3); ax[1].grid(True); ax[1].set_xlabel("time (s)"); ax[1].set_ylabel("uV")
ax[1].legend(loc="lower left", fontsize=8)
ax[1].set_title("Output minus the spike-free ECG: what is left of the spikes or changed in the ECG")
fig.tight_layout()
plt.show()
