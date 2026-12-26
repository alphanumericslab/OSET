"""R-peak detection by local maxima search, the modified Pan-Tompkins algorithm and a matched filter.

Three classical R-peak detectors of OSET, compared on the same ECGs:

* local maxima search (`peak_det_local_search`): the largest sample (or the smallest, for a
  negative QRS) in each window of about one expected beat period;
* the modified Pan-Tompkins algorithm (`peak_det_modified_pan_tompkins`): band-pass filter,
  derivative, squaring and moving integration give an energy envelope, thresholded at a fixed
  fraction of its maximum, with the refractory and T-wave rules of Pan and Tompkins (1985);
* a matched filter (`peak_det_matched_filter`): the ECG correlated with a template beat, thresholded
  at a fraction of its maximum, with one peak per window of the shortest expected beat period.

Records (datasets/sample-data): `ecg_0001` (20 s at 1 kHz, units not documented), the record of the
legacy example, where the three detectors agree; lead 2 of `ecg_0005` (15 min Holter ECG at 250 Hz,
QT database, in mV, with 30 beats annotated by an expert), where they disagree on a few beats; and
channel 2 of `ecg_0004` (8.7 s at 128 Hz, units not documented), with T waves as large as the QRS
complexes.

What to look for: on clean beats the detectors agree within a few milliseconds; they differ on
artifacts, low-amplitude beats, short RR intervals and large T waves, each for a reason that
follows from how it works.

Python twin of matlab/examples/ecg/example_peak_detection.m (same text, parameters and printed
results; the sample indexes are 0-based here and 1-based in MATLAB).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _peak_examples import disagreements, plot_detector_rows, score_beats, se_ppv
from oset_examples import load_sample

from oset.ecg import peak_det_local_search, peak_det_matched_filter, peak_det_modified_pan_tompkins
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround

names = ["local search", "modified Pan-Tompkins", "matched filter"]
colors = ["tab:red", "tab:green", "tab:purple"]
markers = ["v", "s", "d"]

# %% [markdown]
# ## A clean ECG (ecg_0001)
# The baseline wander is removed by subtracting a zero-phase low-pass filtered copy (cut-off 0.7 Hz,
# below the heart rate). The parameters are those of the legacy example: an expected rate `f` of
# 1 Hz for the local search (a little below the heart rate, about 72 bpm or 1.2 Hz, so that the
# search window of about one beat period at this rate holds one QRS complex); the default settings of
# the modified Pan-Tompkins detector; for the matched filter, the 100 samples (100 ms) around the
# largest absolute sample as template, a threshold of 0.2 times the maximum of the filter output and
# a maximum heart rate of 1.5 Hz (peaks at least 667 ms apart).
# %%
rec = load_sample("ecg_0001")
data = rec["data"][0]  # units not documented
fs = rec["fs"]  # 1000 Hz
t = np.arange(len(data)) / fs  # s
f = 1  # Hz, expected heart rate of the local search
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline wander removal
peaks1 = peak_det_local_search(x, f / fs)[0]  # binary impulse trains
peaks2 = peak_det_modified_pan_tompkins(x, fs)[0]
I = int(np.argmax(np.abs(x)))
peaks3 = peak_det_matched_filter(x, fs, x[I - 50:I + 50], 0.2, 1.5)[0]
idx1 = [np.flatnonzero(p) for p in (peaks1, peaks2, peaks3)]  # sample indexes
for name, d in zip(names, idx1):
    dt = (d - idx1[0]) / fs * 1000.0 if len(d) == len(idx1[0]) else np.array([np.nan])
    print(f"ecg_0001, {name:>21s}: {len(d)} peaks, median RR {np.median(np.diff(d)) / fs * 1000.0:.0f} ms; "
          f"largest offset from the local search {np.max(np.abs(dt)):.0f} ms")

# %% [markdown]
# **Figure 1. On a clean ECG the three detectors find the same beats.** The 20 s of ecg_0001 with
# the peaks of each detector (one row of markers per detector, under the ECG). What to look for:
# every QRS complex (negative on this lead) has one marker in each row, and no marker falls on a
# P or T wave.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5))
plot_detector_rows(ax, t, x, idx1, [f"{n} ({len(d)} peaks)" for n, d in zip(names, idx1)], colors, markers)
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (a.u.)")
ax.set_title("ecg_0001, baseline removed: the R peaks of three detectors")
ax.legend(loc="upper right", ncol=4)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# **Figure 2. They differ only in the timing, by a few milliseconds.** The three beats
# with the largest differences, one per column: the full beat (top) and the +/- 40 ms around the R
# peak found by the local search (bottom; shaded in the top row), with the peaks of the three
# detectors on the ECG. What to look for: the local search and the Pan-Tompkins detector both mark the extreme
# sample of the QRS
# (the Pan-Tompkins detector looks for it within its envelope bump); the matched filter marks the
# sample where the template fits best, up to 4 ms away from the extremum.
# %%
fig, axs = plt.subplots(2, 3, figsize=(14, 7.5), sharey="row")
off = np.abs(idx1[2] - idx1[0])
beats = np.sort(np.argsort(-off, kind="stable")[:3])  # the three beats with the largest offsets
for (a0, a), b in zip(axs.T, beats):
    c = idx1[0][b]
    wb = np.arange(c - int(mround(0.300 * fs)), c + int(mround(0.500 * fs)) + 1)  # the full beat
    a0.plot((t[wb] - t[c]) * 1000.0, x[wb], color="0.25", lw=1)
    a0.axvspan(-40, 40, color="tab:blue", alpha=0.1, lw=0)
    w = np.abs(np.arange(len(x)) - c) <= int(mround(0.040 * fs))
    a.plot((t[w] - t[c]) * 1000.0, x[w], color="0.25", lw=1, label="ECG")
    for d, name, color, marker, size in zip(idx1, names, colors, markers, (14, 10, 8)):
        a.plot((t[d[b]] - t[c]) * 1000.0, x[d[b]], marker, color=color, ms=size, mfc="none", mew=2, label=name)
    a0.set_title(f"beat at {t[c]:.3f} s (shaded: the zoom)")
    a.set_title("zoom on the QRS complex")
    for v in (a0, a):
        v.set_xlabel("time from the local-search peak (ms)")
        v.grid(True, alpha=0.4)
axs[0, 0].set_ylabel("amplitude (a.u.)")
axs[1, 0].set_ylabel("amplitude (a.u.)")
axs[1, 2].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9)
fig.tight_layout()

# %% [markdown]
# **Figure 3. The RR intervals of the three detectors.** What to look for: the three series overlap;
# the RR intervals of the matched filter differ by a few milliseconds, the offsets of Figure 2.
# %%
fig, ax = plt.subplots(figsize=(14, 4))
for d, name, color, marker in zip(idx1, names, colors, markers):
    ax.plot(t[d[1:]], np.diff(d) / fs * 1000.0, "-" + marker, color=color, ms=7, mfc="none", mew=1.5, label=name)
ax.set_xlabel("time (s)")
ax.set_ylabel("RR interval (ms)")
ax.set_title("ecg_0001: RR intervals of the three detectors")
ax.legend(loc="upper right", ncol=3)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## A 15 min Holter ECG (ecg_0005, lead 2)
# The same three detectors on lead 2 of ecg_0005, with the baseline removed as above. The
# parameters, each with its reason: an expected rate of 1.3 Hz for the local search (the heart rate
# of the record, about 79 bpm); the default settings of the modified Pan-Tompkins detector; for the
# matched filter, the QRS complex of the first annotated beat (+/- 50 ms, about the QRS width) as
# template (the largest sample of a long record is often an artifact, not a beat), the threshold
# 0.2 of the legacy example and a maximum heart rate of 2 Hz (120 bpm, peaks at least 500 ms
# apart). The detections are scored against the 30 annotated beats (601.4 to 622.5 s) within
# 150 ms (ANSI/AAMI EC57), and the beats where the detectors disagree are listed: the groups of
# detections (closer than 150 ms to each other) not found exactly once by each detector.
# %%
rec5 = load_sample("ecg_0005")
fs5 = rec5["fs"]  # 250 Hz
x5_raw = rec5["data"][1]  # lead 2, mV
x5 = x5_raw - lp_filter_zero_phase(x5_raw, 0.7 / fs5)  # baseline wander removal
t5 = np.arange(len(x5)) / fs5  # s
ref5 = rec5["ann_r"].ravel().astype(int) - 1  # expert R peaks (0-based)
tol5 = int(mround(0.150 * fs5))  # 150 ms, in samples
half5 = int(mround(0.050 * fs5))  # +/- 50 ms
template5 = x5[ref5[0] - half5:ref5[0] + half5 + 1]
idx5 = [np.flatnonzero(peak_det_local_search(x5, 1.3 / fs5)[0]),
        np.flatnonzero(peak_det_modified_pan_tompkins(x5, fs5)[0]),
        np.flatnonzero(peak_det_matched_filter(x5, fs5, template5, 0.2, 2.0)[0])]
counts_holter = np.array([len(d) for d in idx5])
for name, d in zip(names, idx5):
    se, ppv = se_ppv(d, ref5, tol5)
    print(f"ecg_0005, {name:>21s}: {len(d)} peaks in 15 min; annotated beats: Se {se:.1f} %, PPV {ppv:.1f} %")
n_groups, events = disagreements(idx5, tol5)
print(f"{n_groups} beats, {len(events)} where the detectors disagree:")
for s, found in events:
    print(f"  {t5[s]:7.2f} s: found by {', '.join(names[k] for k in found)}")

# %% [markdown]
# **Figure 4. The RR series show where each detector errs.** The RR intervals of each detector over
# the 15 min (one panel per detector), with the beats where the detectors disagree (dotted lines).
# What to look for: the RR series is smooth where a detector finds every beat; an extra peak splits
# an RR interval into two short ones (a downward spike), a missed beat merges two into a long one
# (an upward spike) and a peak on the wrong wave gives a long interval next to a short one. The
# Pan-Tompkins series has spikes at 29, 394 and 474 s, the local search and the matched filter at
# 474 s; the two small steps of the Pan-Tompkins series at 718.6 and 818.9 s are peaks placed 80 ms
# early, inside the 150 ms tolerance.
# %%
fig, ax = plt.subplots(3, 1, figsize=(14, 8), sharex=True, sharey=True)
for a, d, name, color in zip(ax, idx5, names, colors):
    a.plot(t5[d[1:]], np.diff(d) / fs5 * 1000.0, ".-", color=color, lw=0.8, ms=4, label=f"{name}, RR intervals")
    for k, (s, _) in enumerate(events):
        a.axvline(t5[s], color="k", ls=":", lw=1, label="detectors disagree" if k == 0 else None)
    a.set_ylabel("RR interval (ms)")
    a.legend(loc="upper right", ncol=2)
    a.grid(True, alpha=0.4)
ax[0].set_ylim(0, 1700)
ax[0].set_title("ecg_0005, lead 2: RR intervals of the three detectors")
ax[2].set_xlabel("time (s)")
ax[2].set_xlim(0, t5[-1])
fig.tight_layout()

# %% [markdown]
# **Figure 5. Why they disagree: three zoom-ins.** Lead 2 with the peaks of each detector (one row
# per detector, under the ECG). Left (27.5 to 30.5 s): a positive artifact spike at 28.96 s has the
# steep slopes of a QRS complex, so the energy envelope of the Pan-Tompkins detector exceeds its
# threshold there (an extra peak); the local search and the matched filter, which look for the
# negative QRS shape, ignore it. Middle (392 to 396 s): in a noisy stretch three beats are smaller
# than usual; their energy stays under the fixed threshold of the Pan-Tompkins detector (set by the
# largest beats of the record), so it misses them, while the other two keep one peak per beat.
# Right (472.5 to 475.5 s): the beats at 473.54 and 474.32 s come 772 ms after their predecessors,
# the normal RR interval; between them, at 473.84 s, a broad deflection (an artifact) is larger than
# the beat at 473.54 s. The local search keeps the larger extremum of its window, the artifact; so
# does the matched filter, which then also drops the beat at 474.32 s, 480 ms after the artifact and
# closer than its shortest beat period (500 ms, from its maximum rate of 2 Hz). The Pan-Tompkins
# detector finds both beats, and the artifact as well.
# %%
windows = ((27.5, 30.5), (392.0, 396.0), (472.5, 475.5))
fig, ax = plt.subplots(1, 3, figsize=(14, 5), sharey=True)
for a, (t1, t2) in zip(ax, windows):
    w = (t5 >= t1) & (t5 <= t2)
    plot_detector_rows(a, t5[w], x5[w], [d[w[d]] - np.flatnonzero(w)[0] for d in idx5], names, colors, markers)
    a.set_xlim(t1, t2)
    a.set_xlabel("time (s)")
    a.grid(True, alpha=0.4)
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("artifact spike")
ax[1].set_title("low-amplitude beats in noise")
ax[2].set_title("an artifact between two beats")
ax[0].legend(loc="upper left", fontsize=8, ncol=2)
lo, hi = np.min([a.get_ylim()[0] for a in ax]), np.max([a.get_ylim()[1] for a in ax])
ax[0].set_ylim(lo, hi)
fig.tight_layout()

# %% [markdown]
# ## T waves as large as the QRS complexes (ecg_0004, channel 2)
# The same settings on channel 2 of ecg_0004 (128 Hz), baseline removed: an expected rate of 1.3 Hz
# (the heart rate is about 74 bpm), the default Pan-Tompkins settings and, for the matched filter,
# the +/- 50 ms around the largest absolute sample as template and a maximum rate of 2 Hz.
# %%
rec4 = load_sample("ecg_0004")
fs4 = rec4["fs"]  # 128 Hz
x4_raw = rec4["data"][1]  # channel 2, units not documented
x4 = x4_raw - lp_filter_zero_phase(x4_raw, 0.7 / fs4)
t4 = np.arange(len(x4)) / fs4  # s
I4 = int(np.argmax(np.abs(x4)))
half4 = int(mround(0.050 * fs4))
idx4 = [np.flatnonzero(peak_det_local_search(x4, 1.3 / fs4)[0]),
        np.flatnonzero(peak_det_modified_pan_tompkins(x4, fs4)[0]),
        np.flatnonzero(peak_det_matched_filter(x4, fs4, x4[I4 - half4:I4 + half4 + 1], 0.2, 2.0)[0])]
counts_t_waves = np.array([len(d) for d in idx4])
for name, d in zip(names, idx4):
    print(f"ecg_0004, {name:>21s}: {len(d)} peaks in {t4[-1]:.1f} s")
extra4 = score_beats(idx4[1], idx4[0], int(mround(0.150 * fs4)))[1]  # no local-search peak within 150 ms
delay4 = (extra4 - idx4[0][np.searchsorted(idx4[0], extra4) - 1]) / fs4 * 1000.0  # ms after the previous R peak
print(f"ecg_0004: {len(extra4)} Pan-Tompkins peaks away from the R peaks, {np.mean(delay4):.0f} ms after them on average")

# %% [markdown]
# **Figure 6. A large T wave can pass for a beat.** Channel 2 of ecg_0004 with the peaks of each
# detector. What to look for: the T waves are almost as large as the (negative) QRS complexes and
# as steep, so the energy envelope of the Pan-Tompkins detector has a second bump after each beat;
# its T-wave rule (a bump less than 360 ms after a beat with less than half its slope is dropped)
# does not apply, since the slope of these T waves is more than half that of the QRS, and the
# detector marks the extremum of the ECG in each bump: the negative end of each T wave, about
# 300 ms after the R peak. The local search (one extremum per beat period) and the matched filter
# (the QRS shape) are not affected.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5))
plot_detector_rows(ax, t4, x4, idx4, [f"{n} ({len(d)} peaks)" for n, d in zip(names, idx4)], colors, markers)
ax.set_xlim(0, t4[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (a.u.)")
ax.set_title("ecg_0004, channel 2: large T waves")
ax.legend(loc="upper right", ncol=4)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Things to try
#
# * Add noise to `x` (e.g. `biosignal_noise_gen`) and compare the detectors again.
# * Lower the threshold `th` of the Pan-Tompkins detector on ecg_0005 (e.g. to 0.1) and look at the
#   beats at 393 to 395 s, and at the artifacts.
# * Raise the maximum rate of the matched filter to 2.5 Hz and look at the beat at 474.32 s.
# %%
plt.show()
