"""More R-peak detectors of OSET, one point each, on real ECGs.

A compact tour of the single-lead R-peak detectors of `ecg/peak_detection` that have no tutorial of
their own, each shown on a real record with the one property that sets it apart:

* `peak_det_simple` and `peak_det_amp_threshold`: the extremum of each window of about one expected
  beat period, and the same with a rejection of the small extrema;
* `peak_det_adaptive_hr`: the same search, with a window that follows the heart rate;
* `peak_det_pan_tompkins`: the published Pan-Tompkins detector, with adaptive thresholds;
* `peak_det_matched_filter_robust`: a matched filter without a threshold, with passes that adapt the
  search window to the heart rate;
* `peak_det_matched_filter_segment`: a matched filter whose template is a segment of the ECG, with
  the correction of the RR-interval outliers;
* `peak_det_top_local_maxima` and `peak_det_intermed`: the largest local maxima, and the dominant
  wave between consecutive R peaks (here the T waves).

The other detectors have their own notebooks: `peak_det_likelihood` and
`peak_det_likelihood_long_recs` (ecg/example_peak_det_likelihood, the flagship), `peak_det_local_search`,
`peak_det_modified_pan_tompkins` and `peak_det_matched_filter` (ecg/example_peak_detection),
`peak_det_matched_filter_pwr_env` (ecg/example_peak_det_matched_filter_pwr_env),
`peak_det_two_stage_matched_filter` (ecg/example_peak_det_two_stage_matched_filter), and the multilead
corrections `peak_det_refine_multilead`, `peak_det_reject_low_energy` and `peak_det_gap_search`
(ecg/example_multilead_peaks_and_pacing).

Records (datasets/sample-data): lead 2 of `ecg_0005` (15 min Holter ECG at 250 Hz, QT database, in
mV, with 30 R peaks and T waves annotated by an expert between 601 and 623 s), its lead 1 for the T
waves, and channel 2 of `ecg_0004` (8.7 s at 128 Hz, units not documented), with large T waves. The
detections are scored against the annotated R peaks within 150 ms (ANSI/AAMI EC57).

What to look for: each figure shows one setting that makes a detector fail, and the option or the
detector that repairs it.

Python twin of matlab/examples/ecg/example_peak_detectors.m (same text, parameters and printed
results; the sample indexes are 0-based here and 1-based in MATLAB).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _peak_examples import plot_scored_peaks, se_ppv
from oset_examples import load_sample

from oset.ecg.peak_detection import (
    peak_det_adaptive_hr,
    peak_det_amp_threshold,
    peak_det_intermed,
    peak_det_matched_filter_robust,
    peak_det_matched_filter_segment,
    peak_det_modified_pan_tompkins,
    peak_det_pan_tompkins,
    peak_det_simple,
    peak_det_top_local_maxima,
)
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround

# %% [markdown]
# ## Data
# The baseline wander of each ECG is removed by subtracting a zero-phase low-pass filtered copy
# (cut-off 0.7 Hz, below the heart rates of the records). The heart rate of ecg_0005 is about
# 79 bpm (1.3 Hz), that of ecg_0004 about 74 bpm.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # 250 Hz
x = rec["data"][1] - lp_filter_zero_phase(rec["data"][1], 0.7 / fs)  # lead 2, mV
t = np.arange(len(x)) / fs  # s
ref = rec["ann_r"].ravel().astype(int) - 1  # expert R peaks (0-based)
tol = int(mround(0.150 * fs))  # 150 ms, in samples
rec4 = load_sample("ecg_0004")
fs4 = rec4["fs"]  # 128 Hz
x4 = rec4["data"][1] - lp_filter_zero_phase(rec4["data"][1], 0.7 / fs4)  # channel 2, units not documented
t4 = np.arange(len(x4)) / fs4  # s


def report(name, idx):
    """Print the number of peaks and the scores against the annotated beats of ecg_0005."""
    se, ppv = se_ppv(idx, ref, tol)
    print(f"{name:>40s}: {len(idx)} peaks in 15 min; annotated beats: Se {se:.1f} %, PPV {ppv:.1f} %")


# %% [markdown]
# ## peak_det_simple and peak_det_amp_threshold: rejecting the small extrema
# Both detectors keep the extremum of each window of about one beat period at the expected rate
# `ff` (normalized by fs). Here the rate is set to 2 Hz, for a recording that may reach 120 bpm: the
# window is then shorter than the RR interval of ecg_0004 (about 810 ms), and a second extremum, the
# negative end of the large T wave, fits in each beat. `peak_det_amp_threshold` rejects the
# candidates below `th` = 0.5 of the largest candidate amplitude: the T-wave ends are about a fifth
# of the R amplitude, the R peaks above 0.8 of it.
# %%
_, i_simple4 = peak_det_simple(x4, 2.0 / fs4, 2)  # flag 2: the polarity of the larger extrema
_, i_amp4 = peak_det_amp_threshold(x4, 2.0 / fs4, 0.5)
print(f"ecg_0004, expected rate 2 Hz: peak_det_simple {len(i_simple4)} peaks, "
      f"peak_det_amp_threshold {len(i_amp4)} peaks in {t4[-1]:.1f} s")

# %% [markdown]
# **Figure 1. An amplitude threshold removes the extrema of the T waves.** Channel 2 of ecg_0004 with
# the peaks of `peak_det_simple` (top) and `peak_det_amp_threshold` (bottom), both with an expected
# rate of 2 Hz. What to look for: on top, every beat has two peaks, the R peak and the end of the T
# wave; at the bottom only the R peaks remain.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True, sharey=True)
for a, idx, name in zip(ax, (i_simple4, i_amp4), ("peak_det_simple", "peak_det_amp_threshold (th = 0.5)")):
    a.plot(t4, x4, color="0.25", lw=0.9, label="channel 2")
    a.plot(t4[idx], x4[idx], "o", mfc="none", mec="tab:red", ms=9, mew=2, label=f"{name}: {len(idx)} peaks")
    a.set_ylabel("amplitude (a.u.)")
    a.legend(loc="upper right", ncol=2)
    a.grid(True, alpha=0.4)
ax[0].set_ylim(np.min(x4) - 0.1, np.max(x4) + 0.6)  # room for the legend
ax[0].set_title("ecg_0004, channel 2, expected rate 2 Hz")
ax[1].set_xlabel("time (s)")
ax[1].set_xlim(0, t4[-1])
fig.tight_layout()

# %% [markdown]
# ## peak_det_adaptive_hr: a window that follows the heart rate
# `peak_det_adaptive_hr` runs the same search twice: first with the rough rate `ff`, then with a
# window of 0.8 local beat periods, the period being the smoothed RR interval of the first round. It
# is compared with `peak_det_simple` on lead 2 of ecg_0005 with a rough guess of 2 Hz, 1.5 times the
# true rate.
# %%
_, i_simple = peak_det_simple(x, 2.0 / fs, 2)
_, i_adapt = peak_det_adaptive_hr(x, 2.0, fs)
report("peak_det_simple, ff = 2 Hz", i_simple)
report("peak_det_adaptive_hr, ff = 2 Hz", i_adapt)

# %% [markdown]
# **Figure 2. The adaptive window repairs a wrong rate guess.** 8 s of lead 2 with the peaks scored
# against the expert annotation: matched (green circles), false (red crosses) and missed (orange
# triangles). What to look for: with the window of a 2 Hz rate, `peak_det_simple` adds a false peak
# on most T waves; `peak_det_adaptive_hr` estimates the rate from its first round and keeps one peak
# per beat.
# %%
w = (t >= 605.0) & (t <= 613.0)
n1 = np.flatnonzero(w)[0]
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True, sharey=True)
for a, idx, name in zip(ax, (i_simple, i_adapt), ("peak_det_simple", "peak_det_adaptive_hr")):
    plot_scored_peaks(a, t[w], x[w], idx[w[idx]] - n1, ref[w[ref]] - n1, tol)
    a.set_title(f"{name}, ff = 2 Hz")
    a.set_ylabel("amplitude (mV)")
    a.legend(loc="lower right", ncol=4, fontsize=9)
    a.grid(True, alpha=0.4)
ax[0].set_ylim(-0.95, 0.35)  # mV: room for the legend
ax[1].set_xlabel("time (s)")
ax[1].set_xlim(605, 613)
fig.tight_layout()

# %% [markdown]
# ## peak_det_pan_tompkins: adaptive thresholds
# The published detector (Pan and Tompkins, 1985) keeps running estimates of the signal and noise
# peak levels of its integrated signal, and its threshold lies between them, so it follows a change of
# the QRS amplitude; `peak_det_modified_pan_tompkins` uses one threshold for the whole record, a
# fraction of the largest envelope value. Both are run with their default (published) settings.
# %%
_, i_pt, info = peak_det_pan_tompkins(x, fs, return_info=True)
i_mpt = np.flatnonzero(peak_det_modified_pan_tompkins(x, fs)[0])
report("peak_det_pan_tompkins", i_pt)
report("peak_det_modified_pan_tompkins", i_mpt)

# %% [markdown]
# **Figure 3. Adaptive thresholds follow the QRS amplitude.** Lead 2 of ecg_0005 from 390 to 398 s,
# where the beats shrink in a noisy stretch. Top: the ECG with the peaks of both detectors. Bottom:
# the integrated signal of `peak_det_pan_tompkins` with its detections and, at each of them, the
# threshold it passed. What to look for: the threshold falls with the beats, from about 11 to 4, so
# the three small beats at 393 to 395 s are detected; the fixed threshold of the modified detector,
# set by the largest beats of the record, misses them.
# %%
w = (t >= 390.0) & (t <= 398.0)
d = info["detections"]
k = np.flatnonzero(w[d])
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True)
ax[0].plot(t[w], x[w], color="0.25", lw=0.9, label="lead 2")
ax[0].plot(t[i_pt[w[i_pt]]], x[i_pt[w[i_pt]]], "o", mfc="none", mec="tab:red", ms=10, mew=2,
           label="peak_det_pan_tompkins")
ax[0].plot(t[i_mpt[w[i_mpt]]], x[i_mpt[w[i_mpt]]] - 0.08, "^", color="tab:green", ms=9,
           label="peak_det_modified_pan_tompkins (marker below the peak)")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_ylim(-0.75, 0.55)  # mV: room for the legend
ax[0].set_title("ecg_0005, lead 2: Pan-Tompkins with adaptive and with fixed thresholds")
ax[1].plot(t[w], info["integrated"][w], color="tab:blue", lw=1.2, label="integrated signal")
ax[1].plot(t[d[k]], info["integrated"][d[k]], "o", mfc="none", mec="tab:red", ms=10, mew=2, label="detections")
ax[1].plot(t[d[k]], info["thresholds"][k, 0], "_", color="k", ms=30, mew=2.5, label="threshold passed")
ax[1].set_ylabel("integrated signal (mV$^2$/s$^2$)")
ax[1].set_xlabel("time (s)")
for a in ax:
    a.legend(loc="upper right", ncol=3, fontsize=9)
    a.grid(True, alpha=0.4)
ax[1].set_xlim(390, 398)
fig.tight_layout()

# %% [markdown]
# ## peak_det_matched_filter_robust: no threshold, adaptive passes
# The ECG is correlated with a template (the QRS complex of the first annotated beat, +/- 50 ms) and
# the R peaks are the maxima of the output within +/- half a beat period at the maximum rate `fmax`,
# with no amplitude threshold, so that a few large artefacts do not hide the beats. The window must
# then match the heart rate: with `fmax` = 1.8 Hz it is shorter than the RR interval, and a second
# pass (`itr` = 2) resets it from the median RR interval of the first.
# %%
half = int(mround(0.050 * fs))  # +/- 50 ms
template = x[ref[0] - half:ref[0] + half + 1]
pk_1, r_mf = peak_det_matched_filter_robust(x, fs, template, 1.8, 1)
pk_2, _ = peak_det_matched_filter_robust(x, fs, template, 1.8, 2)
i_rb1, i_rb2 = np.flatnonzero(pk_1), np.flatnonzero(pk_2)
report("peak_det_matched_filter_robust, 1 pass", i_rb1)
report("peak_det_matched_filter_robust, 2 passes", i_rb2)

# %% [markdown]
# **Figure 4. A second pass adapts the window.** The matched filter output on lead 2 from 19 to 27 s,
# with the peaks of one pass (red circles) and of two passes (green crosses). What to look for: with
# one pass, the window of a 1.8 Hz rate lets the small output bumps of some T waves (20.7 and
# 23.7 s) be maxima of their windows; the second pass, with the window of the measured rate, keeps
# only the beats.
# %%
w = (t >= 19.0) & (t <= 27.0)
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t[w], r_mf[w], color="tab:blue", lw=1.2, label="matched filter output")
ax.plot(t[i_rb1[w[i_rb1]]], r_mf[i_rb1[w[i_rb1]]], "o", mfc="none", mec="tab:red", ms=11, mew=2, label="1 pass")
ax.plot(t[i_rb2[w[i_rb2]]], r_mf[i_rb2[w[i_rb2]]], "x", color="tab:green", ms=10, mew=2.2, label="2 passes")
ax.set_xlabel("time (s)")
ax.set_ylabel("output (mV$^2$)")
ax.set_title("ecg_0005, lead 2: peak_det_matched_filter_robust, fmax = 1.8 Hz")
ax.set_xlim(19, 27)
ax.legend(loc="upper right", ncol=3)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## peak_det_matched_filter_segment: a template cut from the ECG, and the RR correction
# The template is given by its first and last samples in the ECG (here the +/- 50 ms around the first
# annotated R peak). The power envelope of the matched filter output is smoothed over `wlen` = 50 ms,
# its maxima are searched at the expected rate of 1.5 Hz, and the RR intervals farther than
# `PP_diff_th` = 200 ms from their running median over 5 beats are replaced by the median (a missed
# or an extra beat changes an RR interval by hundreds of milliseconds).
# %%
rr_corrected, rr_raw, i_seg = peak_det_matched_filter_segment(
    x, ref[0] - half, ref[0] + half, "median", int(mround(0.050 * fs)), 5, int(mround(0.200 * fs)), 1.5, fs, 0)
report("peak_det_matched_filter_segment", i_seg)
print(f"peak_det_matched_filter_segment: {int(np.sum(rr_corrected != rr_raw))} RR intervals corrected")

# %% [markdown]
# **Figure 5. The RR correction repairs the RR series, not the peaks.** Top: lead 2 from 338 to
# 347 s, where the heart rate is a little slower (RR about 790 ms) and the search window of a 1.5 Hz
# rate (about 670 ms) lets a second envelope bump, on the small positive wave after each QRS, through.
# Bottom: the RR intervals over the 15 min, detected (grey) and corrected (red). What to look for: the
# extra peaks split RR intervals into short pairs; isolated ones (near 112, 316 and 397 s, and the
# long interval at 474 s) differ from the running median by more than 200 ms and are replaced by it.
# In the runs of extra peaks (118 to 122 s and 339 to 346 s) the running median of 5 beats is itself
# made of short intervals, and the correction cannot repair them; the peaks are never moved.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 7))
w = (t >= 338.0) & (t <= 347.0)
ax[0].plot(t[w], x[w], color="0.25", lw=0.9, label="lead 2")
ax[0].plot(t[i_seg[w[i_seg]]], x[i_seg[w[i_seg]]], "o", mfc="none", mec="tab:red", ms=10, mew=2,
           label="peak_det_matched_filter_segment")
ax[0].set_xlim(338, 347)
ax[0].set_ylim(-0.65, 0.35)  # mV: room for the legend
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("ecg_0005, lead 2: peak_det_matched_filter_segment, expected rate 1.5 Hz")
ax[1].plot(t[i_seg[1:]], rr_raw / fs * 1000.0, ".-", color="0.6", lw=0.8, ms=4, label="RR intervals, detected")
ax[1].plot(t[i_seg[1:]], rr_corrected / fs * 1000.0, ".-", color="tab:red", lw=1, ms=4,
           label="RR intervals, corrected")
ax[1].set_xlim(0, t[-1])
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("RR interval (ms)")
for a in ax:
    a.legend(loc="upper right", ncol=2)
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## peak_det_top_local_maxima and peak_det_intermed: the largest maxima and the T waves
# On lead 1 of ecg_0005, from 601 to 623 s (the annotated segment): `peak_det_top_local_maxima`
# returns the 5 largest local maxima, each the largest sample over +/- 0.6 s (about one beat period,
# so that each one is an R peak). `peak_det_intermed` searches, in each interval between consecutive
# annotated R peaks, the dominant peak, with a minimum distance of 0.48 s between candidates (about
# two thirds of the RR interval); in this lead the T waves are inverted, so negative peaks are
# searched (flag 0), interval by interval (method 0). The result is compared with the T-wave peaks
# annotated by the expert (`ann_t`).
# %%
n0, n_end = int(mround(601.0 * fs)), int(mround(623.0 * fs))
x1 = rec["data"][0, n0:n_end] - lp_filter_zero_phase(rec["data"][0, n0:n_end], 0.7 / fs)  # lead 1, mV
t1 = np.arange(len(x1)) / fs + 601.0  # s
ref1 = ref - n0
ref1 = ref1[(ref1 >= 0) & (ref1 < len(x1))]
top = np.flatnonzero(peak_det_top_local_maxima(x1, int(mround(0.6 * fs)), 5))
print("5 largest local maxima at (s): " + " ".join(f"{v:.2f}" for v in t1[top]))
r_train = np.zeros(len(x1))
r_train[ref1] = 1
inter, _ = peak_det_intermed(x1, r_train, int(mround(0.48 * fs)), 1, 0, 0)
i_t = np.flatnonzero(inter)
i_t = i_t[i_t > ref1[0]]  # the peaks after the first R peak
r_before = ref1[np.searchsorted(ref1, i_t) - 1]  # the R peak preceding each T wave
ann_t = rec["ann_t"].ravel().astype(int) - 1 - n0
ann_t = ann_t[(ann_t >= 0) & (ann_t < len(x1))]
print(f"{len(i_t)} T waves, median R-T distance {np.median(i_t - r_before) / fs * 1000:.0f} ms "
      f"(expert annotation: {np.median(ann_t - ref1[:len(ann_t)]) / fs * 1000:.0f} ms)")

# %% [markdown]
# **Figure 6. The largest maxima, and the waves between the beats.** Lead 1 of ecg_0005 over the 22 s
# of the annotated segment, with the expert R peaks and T waves, the 5 largest local maxima and the
# T waves found by `peak_det_intermed`. What to look for: the 5 maxima are R peaks; the expert marks
# each R peak a few milliseconds early, on the upstroke of the QRS; the T waves of `peak_det_intermed`
# coincide with the expert ones, about 290 ms after each R peak.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5))
ax.plot(t1, x1, color="0.25", lw=0.9, label="lead 1")
ax.plot(t1[ref1], x1[ref1], "x", color="k", ms=10, mew=1.5, label="expert R peaks")
ax.plot(t1[top], x1[top], "o", mfc="none", mec="tab:red", ms=13, mew=2, label="5 largest local maxima")
ax.plot(t1[ann_t], x1[ann_t], "^", color="tab:green", ms=9, label="expert T waves")
ax.plot(t1[i_t], x1[i_t], "s", mfc="none", mec="tab:purple", ms=11, mew=2, label="T waves (peak_det_intermed)")
ax.set_xlim(601, 623)
ax.set_ylim(np.min(x1) - 0.05, np.max(x1) + 0.35)  # mV: room for the legend
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title("ecg_0005, lead 1: peak_det_top_local_maxima and peak_det_intermed")
ax.legend(loc="upper right", ncol=5, fontsize=9)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Things to try
#
# * Set the expected rate of Figures 1 and 5 to 1.3 Hz, the heart rate of the records.
# * Run `peak_det_pan_tompkins` with `return_info=True` on a noisier record and look at the beats
#   found by searchback (`info["searchback"]`).
# %%
plt.show()
