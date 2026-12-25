"""R-peak detection by a matched filter and its power envelope, with RR-interval outlier correction.

A matched filter is the optimal linear detector of a known waveform in white noise: the ECG is
filtered with the time-reversed template of a beat (equivalently, correlated with the beat), and its
output peaks where the beats occur. `peak_det_matched_filter_pwr_env` squares the matched filter
output, smooths it by a moving average of `wlen` samples and takes the square root: a power
envelope with one bump per beat. The R peaks are the maxima of the envelope found by
`peak_det_local_search` in windows of about one beat period at the expected rate
`average_peak_det_rate`. Finally, the RR intervals are smoothed by a running median over
`PP_diff_wlen` beats, and every RR interval farther than `PP_diff_th` samples from its smoothed
value (a missed or an extra beat) is replaced by the smoothed value.

Records (datasets/sample-data): a 30 s window of lead 1 of `ecg_0005` (QT database, 250 Hz, in
mV), with the R peaks of 30 beats marked by an expert, scored within 150 ms (ANSI/AAMI EC57); and
`fetal_ecg_0003` (abdominal ECG, 1 kHz, units not documented), the record of the legacy example,
to show the role of the expected rate.

What to look for: the envelope peaks at every beat; the T waves also give envelope bumps, so the
baseline must be removed first (on the raw ECG four of the 30 beats are lost to their T waves); the RR
correction repairs the RR intervals of these errors but not the peaks themselves; an expected rate
below the true heart rate misses beats.

Python twin of matlab/examples/ecg/example_peak_det_matched_filter_pwr_env.m (same text, parameters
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

from oset.ecg import peak_det_matched_filter_pwr_env
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and template
# A 30 s window of lead 1 of ecg_0005 (597 to 627 s) contains the 30 annotated beats. The baseline
# wander is removed by subtracting a zero-phase low-pass filtered copy (cut-off 0.5 Hz, below the
# heart rate). The template is the QRS complex of the first annotated beat, +/- 60 ms around its R
# peak (about the QRS width), time-reversed: the impulse response of the matched filter.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # 250 Hz
n0, n_len = int(mround(597.0 * fs)), int(mround(30.0 * fs))  # 597 to 627 s
x_raw = rec["data"][0, n0:n0 + n_len]  # mV
x = x_raw - lp_filter_zero_phase(x_raw, 0.5 / fs)  # baseline removed
t = np.arange(n_len) / fs + 597.0  # s
ref = rec["ann_r"].ravel().astype(int) - 1 - n0  # expert R peaks, in samples of the window
tol = int(mround(0.150 * fs))  # 150 ms (AAMI EC57), in samples
half_tpl = int(mround(0.06 * fs))  # +/- 60 ms
beat = x[ref[0] - half_tpl:ref[0] + half_tpl + 1]
template = beat[::-1]  # matched filter impulse response

# %% [markdown]
# **Figure 1. The template.** Left: 2 s around the first annotated beat, with the template span
# shaded. Right: the template as impulse response of the matched filter (the beat time-reversed).
# What to look for: the template covers the QRS complex only; a longer one would include the P and T
# waves and blur the timing of the envelope peaks.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4), gridspec_kw={"width_ratios": [2, 1]})
w = np.abs(t - t[ref[0]]) <= 1.0
ax[0].plot(t[w], x[w], color="0.25", lw=1, label="lead 1, baseline removed")
ax[0].axvspan(t[ref[0] - half_tpl], t[ref[0] + half_tpl], color="tab:orange", alpha=0.3, label="template span")
ax[0].plot(t[ref[0]], x[ref[0]], "o", mfc="none", mec="tab:green", ms=10, mew=2, label="expert R peak")
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("ecg_0005, lead 1: the beat cut as template")
ax[0].legend(loc="upper right")
tt = np.arange(len(template)) / fs * 1000.0
ax[1].plot(tt, template, "o-", color="tab:orange", ms=4)
ax[1].set_xlabel("time (ms)")
ax[1].set_ylabel("amplitude (mV)")
ax[1].set_title(f"Impulse response ({len(template)} samples)")
for a in ax:
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Detection and RR-interval correction
# The parameters, each with its reason:
#
# * `wlen` = 50 ms: the moving-average window of the power envelope, about half a QRS width, so that
#   each QRS gives one smooth bump;
# * `average_peak_det_rate` = 1.5 Hz: a little above the heart rate of the record (about 1.37 Hz,
#   82 bpm), since the search window spans one beat period at this rate (a lower rate gives a window
#   longer than the RR interval, and beats are missed);
# * `PP_diff_wlen` = 5 beats and `type` = 'median': the RR intervals are compared with their running
#   median over 5 beats;
# * `PP_diff_th` = 200 ms (50 samples): a missed or an extra beat changes an RR interval by hundreds
#   of milliseconds, much more than the normal beat-to-beat variation (tens of milliseconds).
#
# The detector is run on the ECG with the baseline removed, and on the raw ECG for comparison.
# %%
wlen = int(mround(0.05 * fs))  # samples (50 ms)
average_peak_det_rate = 1.5  # Hz
PP_diff_wlen = 5  # beats
PP_diff_th = int(mround(0.2 * fs))  # samples (200 ms)
rr_corrected, rr_raw, peak_indexes, envelope = peak_det_matched_filter_pwr_env(
    x, template, "median", wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs)
peak_indexes_1 = np.asarray(peak_indexes) + 1  # MATLAB (1-based) indexes
rr_corrected_raw, rr_raw_raw, peak_indexes_raw, envelope_raw = peak_det_matched_filter_pwr_env(
    x_raw, template, "median", wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs)
for name, idx, rr_c, rr_r in (("baseline removed", peak_indexes, rr_corrected, rr_raw),
                              ("raw ECG", peak_indexes_raw, rr_corrected_raw, rr_raw_raw)):
    matched, false, missed, err = score_beats(idx, ref, tol)
    se, ppv = se_ppv(idx, ref, tol)
    print(f"{name:>16s}: {len(idx)} peaks in 30 s; annotated beats: {len(matched)} matched, {len(missed)} missed, "
          f"{len(false)} false: Se {se:.1f} %, PPV {ppv:.1f} %, error {np.mean(err) / fs * 1000.0:+.1f} ms; "
          f"{int(np.sum(rr_c != rr_r))} RR intervals corrected")
missed_raw = score_beats(peak_indexes_raw, ref, tol)[2]
print("raw ECG: beat missed at " + ", ".join(f"{v:.2f}" for v in t[missed_raw]) + " s")

# %% [markdown]
# **Figure 2. The two stages, on 10 s.** Top: the ECG (baseline removed) with the expert R peaks
# (green bars) and the detected peaks (red circles). Bottom: the power envelope of the matched
# filter output, with the detections at its maxima. What to look for: one envelope bump per QRS,
# with every annotated beat detected within a few milliseconds; the detections are the envelope
# maxima, not the ECG maxima, so the circles sit on the QRS slope, close to the R peak. The smaller
# bumps between the beats are the T waves, which also resemble the template a little.
# %%
w = (t >= 605.0) & (t <= 615.0)
rw = ref[w[ref]]
dw = peak_indexes[w[peak_indexes]]
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True)
ax[0].plot(t[w], x[w], color="0.25", lw=0.9, label="lead 1, baseline removed")
ax[0].vlines(t[rw], np.min(x[w]), np.max(x[w]), color="tab:green", lw=3, alpha=0.4, label="expert R peaks")
ax[0].plot(t[dw], x[dw], "o", mfc="none", mec="tab:red", ms=10, mew=2, label="detected")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("ecg_0005, lead 1: R peaks of peak_det_matched_filter_pwr_env")
ax[0].legend(loc="upper right", ncol=3)
ax[1].plot(t[w], envelope[w], color="tab:purple", lw=1.2, label="power envelope of the matched filter output")
ax[1].plot(t[dw], envelope[dw], "o", mfc="none", mec="tab:red", ms=10, mew=2, label="envelope maxima (R peaks)")
ax[1].set_ylabel("envelope (a.u.)")
ax[1].set_xlabel("time (s)")
ax[1].set_xlim(605, 615)
ax[1].set_ylim(0, 1.3 * np.max(envelope[w]))  # room for the legend
ax[1].legend(loc="upper right", ncol=2)
for a in ax:
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# **Figure 3. Why the baseline must be removed (601 to 605 s).** Left: on the raw ECG, the baseline
# wander passes through the matched filter (the template has a non-zero mean), so the T waves and the
# slow baseline give envelope bumps as large as the QRS complexes: the detections of the beats at
# 601.4, 602.2 and 602.9 s land on their T waves (orange triangles: the missed beats). Right: with
# the baseline removed, every beat is found.
# %%
w = (t >= 601.0) & (t <= 605.0)
fig, ax = plt.subplots(2, 2, figsize=(14, 6.5), sharex=True)
for col, (sig, env, idx, title) in enumerate(((x_raw, envelope_raw, peak_indexes_raw, "raw ECG"),
                                               (x, envelope, peak_indexes, "baseline removed"))):
    matched, false, missed, _ = score_beats(idx, ref, tol)
    d = idx[w[idx]]
    ax[0, col].plot(t[w], sig[w], color="0.25", lw=1, label="lead 1")
    ax[0, col].plot(t[d], sig[d], "o", mfc="none", mec="tab:red", ms=10, mew=2, label="detected")
    m = missed[w[missed]]
    ax[0, col].plot(t[m], sig[m], "v", color="tab:orange", ms=11, label="annotated beat missed")
    ax[0, col].set_ylabel("amplitude (mV)")
    ax[0, col].set_title(f"{title}: {len(missed)} missed, {len(false)} false")
    ax[0, col].legend(loc="upper right", fontsize=8)
    ax[1, col].plot(t[w], env[w], color="tab:purple", lw=1.2)
    ax[1, col].plot(t[d], env[d], "o", mfc="none", mec="tab:red", ms=10, mew=2)
    ax[1, col].set_ylabel("envelope (a.u.)")
    ax[1, col].set_xlabel("time (s)")
    ax[1, col].set_xlim(601, 605)
for a in ax.ravel():
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# **Figure 4. The RR-interval correction (raw ECG).** The RR intervals of the detections on the raw
# ECG (grey), the corrected ones (red) and those of the expert annotations (green). What to look
# for: each misplaced detection makes one RR interval too long and the next too short; they differ
# from their running median by more than 200 ms and are replaced by it, so the corrected series
# follows the expert one. The correction repairs the RR series (for heart-rate analysis), not the
# peak positions.
# %%
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t[peak_indexes_raw[1:]], rr_raw_raw / fs * 1000.0, "o-", color="0.6", ms=6, label="RR intervals, detected")
ax.plot(t[peak_indexes_raw[1:]], rr_corrected_raw / fs * 1000.0, "s--", color="tab:red", ms=5, lw=1,
        label="RR intervals, corrected")
ax.plot(t[ref[1:]], np.diff(ref) / fs * 1000.0, "^-", color="tab:green", ms=6, label="RR intervals, expert annotations")
ax.set_xlabel("time (s)")
ax.set_ylabel("RR interval (ms)")
ax.set_xlim(597, 627)
ax.set_title("ecg_0005, lead 1 (raw ECG): RR intervals before and after the outlier correction")
ax.legend(loc="upper right", ncol=3)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## The expected rate
# The legacy example detected the beats of `fetal_ecg_0003` (abdominal ECG, 1 kHz) with a template
# cut from the record itself (samples 3420 to 3490, 71 ms), a 50 ms envelope window and an expected
# rate of 1 Hz. The beat of this template recurs about every 0.39 s (about 155 bpm), so the rate is
# set to 2.6 Hz here, a little above it, and both are compared.
# %%
rec2 = load_sample("fetal_ecg_0003")
fs2 = rec2["fs"]  # 1000 Hz
x2 = rec2["data"][0]  # units not documented
x2 = x2 - lp_filter_zero_phase(x2, 0.5 / fs2)  # baseline removed
t2 = np.arange(len(x2)) / fs2
template2 = x2[3419:3490][::-1]  # MATLAB samples 3420 to 3490, time-reversed
wlen2 = int(mround(0.05 * fs2))  # samples (50 ms)
runs = []
for rate in (1.0, 2.6):  # Hz
    _, _, idx2, env2 = peak_det_matched_filter_pwr_env(x2, template2, "median", wlen2, 5, int(mround(0.2 * fs2)),
                                                       rate, fs2)
    runs.append((rate, idx2, env2))
    print(f"fetal_ecg_0003, expected rate {rate:.1f} Hz: {len(idx2)} peaks in 20 s, median RR "
          f"{np.median(np.diff(idx2)) / fs2 * 1000.0:.0f} ms")

# %% [markdown]
# **Figure 5. An expected rate below the heart rate misses beats (fetal_ecg_0003, 5 s).** Top: the
# ECG with the detections of both runs. Bottom: the envelope. What to look for: with 1 Hz, the search
# window (about 1 s) holds two or three beats and keeps only the largest envelope peak (blue
# crosses); with 2.6 Hz every beat of the template's rhythm is detected (red circles).
# %%
w2 = (t2 >= 2.0) & (t2 <= 7.0)
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True)
ax[0].plot(t2[w2], x2[w2], color="0.25", lw=0.8, label="abdominal ECG, baseline removed")
ax[1].plot(t2[w2], runs[1][2][w2], color="tab:purple", lw=1.2, label="power envelope")
for (rate, idx2, env2), style in zip(runs, ({"marker": "x", "color": "tab:blue", "ms": 11, "mew": 2.2, "ls": "none"},
                                            {"marker": "o", "mfc": "none", "mec": "tab:red", "ms": 10, "mew": 2, "ls": "none"})):
    d = idx2[w2[idx2]]
    ax[0].plot(t2[d], x2[d], label=f"detected, {rate:.1f} Hz ({len(idx2)} peaks in 20 s)", **style)
    ax[1].plot(t2[d], env2[d], label=f"envelope maxima, {rate:.1f} Hz", **style)
ax[0].set_ylabel("amplitude (a.u.)")
ax[0].set_title("fetal_ecg_0003: the expected rate of peak_det_matched_filter_pwr_env")
ax[1].set_ylabel("envelope (a.u.)")
ax[1].set_xlabel("time (s)")
ax[1].set_xlim(2, 7)
for a in ax:
    lo, hi = a.get_ylim()
    a.set_ylim(lo, hi + 0.35 * (hi - lo))  # room for the legend
    a.legend(loc="upper right", ncol=3)
    a.grid(True, alpha=0.4)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Things to try
#
# * Use the 'NON-CAUSAL' mode (zero-phase filters) and compare the timing errors.
# * Cut a template with the P and T waves (+/- 300 ms) and look at the envelope.
# * Lower `PP_diff_th` to 50 ms and see which RR intervals are corrected.
