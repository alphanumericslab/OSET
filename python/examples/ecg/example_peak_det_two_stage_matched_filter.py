"""Fetal R-peak detection by wide and narrow matched filters (two stages) on a maternal-fetal mixture.

In an abdominal ECG the fetal beats are small and buried in noise (and in the maternal ECG, which
is removed beforehand or detected separately). `peak_det_two_stage_matched_filter` detects them in three steps:

1. two matched filters, one with a wide template (the whole fetal QRS complex) and one with a narrow
   template (its sharp R wave), each followed by a power envelope; the product of the two envelopes
   is large only where both templates match, and its local maxima at the expected fetal rate are
   the R peaks;
2. the RR intervals are smoothed by a running median, and the intervals far from it are replaced
   (a corrected RR series for heart-rate analysis);
3. rules on the change of RR from one beat to the next move misplaced peaks, delete extra peaks and
   insert missing ones.

Record (datasets/sample-data): channel 2 of `fetal_ecg_0002` (five abdominal channels, 300 s at
1000 Hz, units not documented), the record of the legacy example; its maternal beats are not
visible, and channel 2 is the one with the lowest fetal signal-to-noise ratio. It comes with the fetal ECG
source signal separated from the mixture; the R peaks of this clean source, detected by
`peak_det_likelihood_long_recs`, are the reference (an automatic reference, not expert
annotations). The detections are scored within 50 ms (not the 150 ms of ANSI/AAMI EC57 for adult
ECG: the fetal RR interval is about 480 ms, so 150 ms would accept a detection a third of a beat
away).

What to look for: the product of the envelopes finds the beats that one envelope alone misses, and
times them more precisely; the RR smoothing repairs the RR series, not the peaks; the rules repair
isolated errors but not a run of irregular beats.

Python twin of matlab/examples/ecg/example_peak_det_two_stage_matched_filter.m (same text, parameters
and printed results; the sample indexes are 0-based here and 1-based in MATLAB).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _peak_examples import score_beats, se_ppv
from oset_examples import load_sample

from oset.ecg import (
    peak_det_likelihood_long_recs,
    peak_det_matched_filter_pwr_env,
    peak_det_two_stage_matched_filter,
)
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and reference
# The reference R peaks are detected on the fetal source by `peak_det_likelihood_long_recs` in
# 10 s segments with 1 s of padding (its usual setting for long records). Channel 2 is zero in its
# last 2 s (the end of the recording), so the reference beats there are left out of the scores.
# %%
rec = load_sample("fetal_ecg_0002")
fs = rec["fs"]  # 1000 Hz
x = rec["data"][1]  # channel 2 (MATLAB channel 2), units not documented
source = rec["fetal_ecg_source"][0]  # fetal ECG source, units not documented
N = len(x)
t = np.arange(N) / fs  # s
_, _, ref_all, _ = peak_det_likelihood_long_recs(source, fs, 10.0, 1.0)
last_sample = np.flatnonzero(x)[-1]  # the last non-zero sample of channel 2
ref = ref_all[ref_all <= last_sample]
tol = int(mround(0.050 * fs))  # 50 ms, in samples
print(f"fetal_ecg_0002, channel 2: {N / fs:.0f} s at {fs:.0f} Hz, zero after {t[last_sample]:.2f} s")
print(f"reference: {len(ref_all)} fetal R peaks on the source (median RR {np.median(np.diff(ref_all)) / fs * 1000.0:.0f} ms, "
      f"{60.0 * fs / np.median(np.diff(ref_all)):.1f} bpm); {len(ref)} before the end of channel 2 are scored")

# %% [markdown]
# **Figure 1. The fetal beats are barely above the noise (15 to 18 s).** Top: channel 2 with the
# reference fetal R peaks (green bars). Bottom: the fetal source, where the same beats are clear.
# What to look for: in channel 2 the fetal R waves are spikes of about 2 to 4 a.u. in noise of
# about 1 a.u.; some noise spikes, such as the one at 17.37 s, are as large as the beats, so a
# threshold on the amplitude alone cannot separate them.
# %%
w = (t >= 15.0) & (t <= 18.0)
rw = ref[w[ref]]
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True)
ax[0].plot(t[w], x[w], color="0.25", lw=0.9, label="channel 2 (abdominal ECG)")
ax[0].vlines(t[rw], np.min(x[w]), np.max(x[w]), color="tab:green", lw=3, alpha=0.35, label="reference fetal R peaks")
ax[0].set_ylabel("amplitude (a.u.)")
ax[0].set_title("fetal_ecg_0002: an abdominal channel and the fetal source")
ax[1].plot(t[w], source[w], color="tab:blue", lw=0.9, label="fetal ECG source")
ax[1].plot(t[rw], source[rw], "o", mfc="none", mec="tab:green", ms=9, mew=2, label="reference fetal R peaks")
ax[1].set_ylabel("amplitude (a.u.)")
ax[1].set_xlabel("time (s)")
for a in ax:
    a.legend(loc="upper right", ncol=2)
    a.grid(True, alpha=0.4)
    yl = a.get_ylim()
    a.set_ylim(yl[0], yl[1] + 0.3 * (yl[1] - yl[0]))  # room for the legend
ax[1].set_xlim(15, 18)
fig.tight_layout()

# %% [markdown]
# ## The two templates
# Both templates are cut from one fetal beat of channel 2 (the beat at 23.57 s, samples 23538 to
# 23599 in MATLAB numbering) and time-reversed, which makes them the impulse responses of the
# matched filters: the wide one (62 ms) covers the whole fetal QRS complex, the narrow one (25 ms)
# its sharp R wave. The parameters, each with its reason:
#
# * `wide_wlen` = 30 ms and `narrow_wlen` = 10 ms: the power-envelope windows, about half the
#   length of each template, so that each match gives one smooth bump;
# * `average_peak_det_rate` = 2.2 Hz: a little above the fetal heart rate (about 2.1 Hz,
#   126 bpm), since the search window spans one beat period at this rate;
# * `PP_diff_wlen` = 5 beats and `type` = 'median': each RR interval is compared with the running
#   median of 5 beats;
# * `PP_diff_th` = 100 ms (100 samples): about a fifth of the fetal RR interval, well above its
#   normal beat-to-beat variation (about 10 ms) and below the change made by a missed or an extra
#   beat.
# %%
wide_start, wide_stop = 23538, 23599  # MATLAB (1-based) template bounds
narrow_start, narrow_stop = 23554, 23578
wide_matched_template = x[wide_stop - 1:wide_start - 2:-1]  # time-reversed
narrow_matched_template = x[narrow_stop - 1:narrow_start - 2:-1]
wide_wlen = int(mround(0.03 * fs))  # samples (30 ms)
narrow_wlen = int(mround(0.01 * fs))  # samples (10 ms)
average_peak_det_rate = 2.2  # Hz
PP_diff_wlen = 5  # beats
PP_diff_th = 100  # samples (100 ms)
flgDbg = 0  # 1 plots the RR series and the peaks after each correction rule

# %% [markdown]
# **Figure 2. The templates.** Left: 0.4 s around the template beat, with the wide (orange) and
# narrow (purple) spans. Right: the two impulse responses. What to look for: the narrow template is
# the steepest part of the wide one; the wide template also contains the slower Q and S waves.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4), gridspec_kw={"width_ratios": [2, 1]})
w = (t >= 23.37) & (t <= 23.77)
ax[0].plot(t[w], x[w], color="0.25", lw=1, label="channel 2")
ax[0].axvspan(t[wide_start - 1], t[wide_stop - 1], color="tab:orange", alpha=0.25, label="wide template (62 ms)")
ax[0].axvspan(t[narrow_start - 1], t[narrow_stop - 1], color="tab:purple", alpha=0.3, label="narrow template (25 ms)")
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel("amplitude (a.u.)")
ax[0].set_title("fetal_ecg_0002, channel 2: the fetal beat cut as templates")
ax[0].legend(loc="upper right")
ax[1].plot(np.arange(len(wide_matched_template)) / fs * 1000.0, wide_matched_template, "-", color="tab:orange", lw=2,
           label=f"wide ({len(wide_matched_template)} samples)")
ax[1].plot((np.arange(len(narrow_matched_template)) + wide_stop - narrow_stop) / fs * 1000.0, narrow_matched_template,
           "-", color="tab:purple", lw=2, label=f"narrow ({len(narrow_matched_template)} samples)")
ax[1].set_xlabel("time (ms)")
ax[1].set_ylabel("amplitude (a.u.)")
ax[1].set_title("Impulse responses (time-reversed templates)")
ax[1].legend(loc="upper left")
for a in ax:
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Step 1: two envelopes and their product
# `peak_det_two_stage_matched_filter` computes the power envelope of each matched filter with
# `peak_det_matched_filter_pwr_env`; this function is called here with the same arguments to show
# the two envelopes, and its own detections (one envelope alone) are scored for comparison.
# %%
multi_matched_peaks_indexes, PeakToPeak_corrected, peak_location_cdi, PeakToPeak_corrected_Rule = \
    peak_det_two_stage_matched_filter(x, wide_matched_template, narrow_matched_template, "median", wide_wlen,
                                      narrow_wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, flgDbg)
multi_matched_peaks_indexes_1 = np.asarray(multi_matched_peaks_indexes) + 1  # MATLAB (1-based) indexes
peak_location_cdi_1 = np.asarray(peak_location_cdi) + 1
_, _, peaks_wide, env_wide = peak_det_matched_filter_pwr_env(x, wide_matched_template, "median", wide_wlen,
                                                             PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs)
_, _, peaks_narrow, env_narrow = peak_det_matched_filter_pwr_env(x, narrow_matched_template, "median", narrow_wlen,
                                                                 PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs)
env_product = env_wide * env_narrow
steps = (("wide envelope alone", peaks_wide), ("narrow envelope alone", peaks_narrow),
         ("product (step 1)", multi_matched_peaks_indexes), ("after the rules (step 3)", peak_location_cdi))
scores_stages = np.zeros((len(steps), 4))  # Se (%), PPV (%), mean and std of the timing error (ms)
for k, (name, idx) in enumerate(steps):
    se, ppv = se_ppv(idx, ref, tol)
    err = score_beats(idx, ref, tol)[3] / fs * 1000.0
    scores_stages[k] = [se, ppv, np.mean(err), np.std(err)]
    print(f"{name:>25s}: {len(idx)} peaks; Se {se:.1f} %, PPV {ppv:.1f} %, timing error {np.mean(err):+.1f} "
          f"+/- {np.std(err):.1f} ms")

# %% [markdown]
# **Figure 3. Each envelope fails where the other succeeds; their product does not.** Two 2.5 s
# windows, one per column; from top to bottom: channel 2 with the reference fetal R peaks (green
# bars), the wide envelope, the narrow envelope and their product, each with its own detections
# (red circles). What to look for: left, the wide envelope peaks on a slow noise bump at 32.5 s,
# 90 ms before the beat, while the narrow one is right; right, the narrow envelope peaks on a noise
# spike at 101.1 s, between two beats, while the wide one is right. In both, the product keeps the
# beat that both templates match.
# %%
windows = ((31.5, 34.0), (100.0, 102.5))
rows = (("channel 2", x, multi_matched_peaks_indexes, "tab:gray"),
        ("wide envelope", env_wide, peaks_wide, "tab:orange"),
        ("narrow envelope", env_narrow, peaks_narrow, "tab:purple"),
        ("product of the envelopes", env_product, multi_matched_peaks_indexes, "tab:blue"))
fig, ax = plt.subplots(4, 2, figsize=(14, 10), sharex="col")
for col, (t1, t2) in enumerate(windows):
    w = (t >= t1) & (t <= t2)
    rw = ref[w[ref]]
    for row, (name, sig, idx, color) in enumerate(rows):
        a = ax[row, col]
        a.plot(t[w], sig[w], color="0.25" if row == 0 else color, lw=1, label=name)
        a.vlines(t[rw], np.min(sig[w]), np.max(sig[w]), color="tab:green", lw=3, alpha=0.35,
                 label="reference fetal R peaks")
        if row > 0:
            d = idx[w[idx]]
            a.plot(t[d], sig[d], "o", mfc="none", mec="tab:red", ms=9, mew=2, label="detections")
        a.set_ylabel("amplitude (a.u.)" if row == 0 else "envelope (a.u.)")
        a.legend(loc="upper right", fontsize=8, ncol=3)
        yl = a.get_ylim()
        a.set_ylim(yl[0], yl[1] + 0.35 * (yl[1] - yl[0]))  # room for the legend
        a.grid(True, alpha=0.4)
    ax[0, col].set_title(f"fetal_ecg_0002, channel 2, {t1:.1f} to {t2:.1f} s")
    ax[3, col].set_xlabel("time (s)")
    ax[3, col].set_xlim(t1, t2)
fig.tight_layout()

# %% [markdown]
# **Figure 4. The product times the beats more precisely.** The distribution of the timing error
# (detection minus reference R peak) of the matched beats, for each envelope alone and for their
# product. What to look for: the broad bump of the wide envelope has two maxima, and its peaks fall
# in two groups, about 10 ms early and 18 ms late; the narrow envelope and the product are within
# 10 ms of the reference, the product with the smallest bias and spread.
# %%
bins = np.arange(-50.0, 52.0, 2.0)  # ms (the 50 ms tolerance)
fig, ax = plt.subplots(figsize=(14, 4))
for k, color in zip(range(3), ("tab:orange", "tab:purple", "tab:blue")):
    err = score_beats(steps[k][1], ref, tol)[3] / fs * 1000.0
    ax.hist(err, bins=bins, histtype="step", lw=2, color=color,
            label=f"{steps[k][0]}: {scores_stages[k, 2]:+.1f} +/- {scores_stages[k, 3]:.1f} ms")
ax.set_xlabel("timing error, detection minus reference (ms)")
ax.set_ylabel("number of beats")
ax.set_title("fetal_ecg_0002, channel 2: timing error of the detected fetal R peaks")
ax.legend(loc="upper right")
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Step 2: the RR smoothing
# Each RR interval of the step-1 peaks is compared with its running median over 5 beats; the
# intervals farther than 100 ms from it are replaced by the median (`PeakToPeak_corrected`). The
# peaks are not moved.
# %%
rr_step1 = np.diff(multi_matched_peaks_indexes)
n_replaced = int(np.sum(PeakToPeak_corrected != rr_step1))
print(f"step 2: {n_replaced} of {len(rr_step1)} RR intervals replaced by their running median")

# %% [markdown]
# **Figure 5. The RR smoothing repairs the RR series.** The RR intervals of the step-1 peaks (grey),
# after the smoothing (red) and of the reference (green). Top: the whole record; bottom: 205 to
# 225 s. What to look for: each wrong peak makes one RR interval too short and its neighbour too long
# (the grey spikes); the smoothing replaces them by the local median, close to the reference RR
# intervals, except in the run of irregular detections around 213 s.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 7))
for a, (t1, t2) in zip(ax, ((0.0, 300.0), (205.0, 225.0))):
    a.plot(t[multi_matched_peaks_indexes[1:]], rr_step1 / fs * 1000.0, ".-", color="0.6", lw=0.8, ms=5,
           label="RR intervals, step 1")
    a.plot(t[multi_matched_peaks_indexes[1:]], PeakToPeak_corrected / fs * 1000.0, ".-", color="tab:red", lw=1,
           ms=5, label="RR intervals, smoothed (step 2)")
    a.plot(t[ref[1:]], np.diff(ref) / fs * 1000.0, "-", color="tab:green", lw=1.5, alpha=0.8,
           label="RR intervals, reference")
    a.set_xlim(t1, t2)
    a.set_ylabel("RR interval (ms)")
    a.legend(loc="upper right", ncol=3)
    a.grid(True, alpha=0.4)
ax[0].set_ylim(0, 1000)
ax[0].set_title("fetal_ecg_0002, channel 2: RR intervals before and after the smoothing")
ax[1].set_xlabel("time (s)")
fig.tight_layout()

# %% [markdown]
# ## Step 3: the rule-based correction
# The rules look at the second difference of the peak times (the change of RR from one beat to the
# next), with T the mean RR interval: a peak displaced between two correct ones gives an
# alternating pattern and is moved to the midpoint of its neighbours; a peak with an incoming RR
# shorter than the previous one by more than T/5 and an outgoing RR below 0.8 T is deleted; a peak
# with an incoming RR longer than the previous one by more than T/2.5 and an outgoing RR above 1.2 T
# is replaced by two peaks at one and two thirds of the span. The corrected peaks are
# `peak_location_cdi`.
# %%
moved = np.setdiff1d(peak_location_cdi, multi_matched_peaks_indexes)
removed = np.setdiff1d(multi_matched_peaks_indexes, peak_location_cdi)
print(f"step 3: {len(multi_matched_peaks_indexes)} peaks before the rules, {len(peak_location_cdi)} after: "
      f"{len(removed)} removed, {len(moved)} placed (moved or inserted)")

# %% [markdown]
# **Figure 6. What the rules repair, and what they do not.** Three windows of channel 2 with the
# reference fetal R peaks (green bars), the step-1 peaks (red circles) and the peaks after the rules
# (blue crosses). Left: a peak on a noise spike at 17.39 s is moved to the midpoint of its
# neighbours, onto the fetal beat at 17.55 s. Middle: an extra peak at 89.24 s is deleted. Right:
# around 213 s the fetal beats fade in channel 2 and several are missed in a row; the rules assume a
# regular rhythm and insert peaks at even spacing between the detections, which do not land on the
# beats.
# %%
windows = ((16.4, 18.6, "misplaced peak moved"), (88.2, 90.4, "extra peak deleted"),
           (211.8, 215.6, "a run of errors: not repaired"))
fig, ax = plt.subplots(1, 3, figsize=(14, 4.5), gridspec_kw={"width_ratios": [2.2, 2.2, 3.8]})
for a, (t1, t2, name) in zip(ax, windows):
    w = (t >= t1) & (t <= t2)
    rw = ref[w[ref]]
    d1 = multi_matched_peaks_indexes[w[multi_matched_peaks_indexes]]
    d3 = peak_location_cdi[w[peak_location_cdi]]
    a.plot(t[w], x[w], color="0.25", lw=0.9, label="channel 2")
    a.vlines(t[rw], np.min(x[w]), np.max(x[w]), color="tab:green", lw=3, alpha=0.35, label="reference")
    a.plot(t[d1], x[d1], "o", mfc="none", mec="tab:red", ms=10, mew=2, label="step 1")
    a.plot(t[d3], x[d3], "x", color="tab:blue", ms=10, mew=2.2, label="after the rules")
    a.set_xlim(t1, t2)
    a.set_title(name)
    a.set_xlabel("time (s)")
    yl = a.get_ylim()
    a.set_ylim(yl[0], yl[1] + 0.3 * (yl[1] - yl[0]))  # room for the legend
    a.legend(loc="upper right", fontsize=8, ncol=2)
    a.grid(True, alpha=0.4)
ax[0].set_ylabel("amplitude (a.u.)")
fig.tight_layout()

# %% [markdown]
# **Figure 7. Each step adds to the detection.** Sensitivity (Se) and positive predictive value
# (PPV) of the fetal R peaks against the reference, within 50 ms, for each envelope alone, their
# product and the peaks after the rules. What to look for: the product alone scores about as well as
# either envelope (within 1 %), but it times the beats better (Figure 4); the rules then repair most
# of the remaining isolated errors (Se and PPV above 98 %). The beats that are still missed are in the run around 213 s and in the first second of
# the record, while the filters and the search start up.
# %%
fig, ax = plt.subplots(figsize=(14, 4))
pos = np.arange(len(steps))
for j, (name, color) in enumerate((("Se", "tab:blue"), ("PPV", "tab:orange"))):
    bars = ax.bar(pos + (j - 0.5) * 0.35, scores_stages[:, j], 0.35, color=color, label=name)
    ax.bar_label(bars, fmt="%.1f", fontsize=9)
ax.set_xticks(pos)
ax.set_xticklabels([s[0] for s in steps])
ax.set_ylim(90, 100.5)
ax.set_ylabel("Se, PPV (%)")
ax.set_title("fetal_ecg_0002, channel 2: fetal R peaks against the reference (50 ms tolerance)")
ax.legend(loc="upper left")
ax.grid(True, axis="y", alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Things to try
#
# * Set `flgDbg = 1` to plot the RR series and the peaks after each correction rule.
# * Swap the templates for a beat cut elsewhere in the record, or lengthen the wide one to include
#   the fetal T wave, and compare Figure 7.
# * Run the detector on the other channels of `fetal_ecg_0002`, where the fetal beats are weaker.
# %%
plt.show()
