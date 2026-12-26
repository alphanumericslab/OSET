"""Multilead average beats: trimmed mean, selection of similar beats and the synchrony of a wave.

The average beat of a 12-lead ECG summarizes the record, but it is only as good as the beats that
go into it. This example builds the average beat of a PTB-XL record and checks it:

* `avg_beat_trimmed_multilead`: the trimmed mean of the beats at every sample (the extreme values
  are cut), a compromise between the mean (efficient) and the median (robust);
* `beat_select_similar`: the beats whose ST-T segment (all leads together) matches the median
  segment of the group, by correlation and relative RMS difference;
* `wave_synchrony_index`: how well a wave of the average beat (here the P and T waves) is
  time-locked to the beats it was averaged from: a real wave repeats in every beat (high
  correlation, energy ratio near one), while noise averaged into a wave-like bump does not.

The beats are found with the chain of the 12-lead tools: diagnostic prefilter
(`ecg_prefilter_diagnostic`), R-peaks (`peak_det_likelihood`, refined on all leads by
`peak_det_refine_multilead`), beat clusters (`beat_clustering_correlation`; cluster 0 in Python,
1 in MATLAB, holds the dominant beats), median beat (`avg_beat_multilead`) and its delineation
(`ecg_delineate_avg_beat`).

What to look for: the trimmed mean and the median beats are nearly identical on this regular
record, and both resist a beat corrupted by an artifact that pulls the plain mean away; all beats
but the last one (shifted by the edge transient of the high-pass filter at the end of the record)
are similar in their ST-T segment; the T wave, and to a lesser degree the small P wave, are
synchronous with the beats, while a window of the TP segment (no wave) is not. Try a smaller trim,
or a stricter min_corr in beat_select_similar.

Python twin of matlab/examples/ecg/example_ecg_multilead_beat_selection.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import (
    avg_beat_multilead,
    avg_beat_trimmed_multilead,
    beat_clustering_correlation,
    beat_select_similar,
    wave_synchrony_index,
)
from oset.ecg.delineation import ecg_delineate_avg_beat
from oset.ecg.denoising import ecg_prefilter_diagnostic
from oset.ecg.peak_detection import peak_det_likelihood, peak_det_refine_multilead

# %% [markdown]
# ## Data, R-peaks and the dominant beats
# Record ecg_0006 (PTB-XL, 12 leads, 10 s at 500 Hz, stored as integers of 1 uV, i.e. 1000 per
# mV). The prefilter (its defaults: 0.5 Hz zero-phase high-pass, automatic mains notch) removes
# the baseline; the R-peaks of `peak_det_likelihood` (its third output, the sample indexes) are
# refined on all leads. The R-peak indexes are 1-based in MATLAB and 0-based in Python.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]  # Hz
raw = rec["data"].astype(float)  # uV
x, _ = ecg_prefilter_diagnostic(raw, fs)
r, _ = peak_det_refine_multilead(x, fs, np.asarray(peak_det_likelihood(x, fs)[2], dtype=int))
labels, lags, corr = beat_clustering_correlation(x, fs, r)
pos = r + lags  # alignment samples of the beats
normal = labels == 0  # the dominant cluster
print(f"fs = {fs:g} Hz, {x.shape[0]} leads; {len(r)} beats, {int(np.sum(normal))} in the dominant cluster; "
      f"R-peaks {r}")

# %% [markdown]
# ## Median and trimmed-mean beats
# The beat window is 500 ms before and 700 ms after the R-peak (the P wave before, the T wave
# after, at a heart rate near 60 bpm); only the dominant beats whose window lies inside the record
# are averaged. The trimmed mean cuts 25 % of the values at each end (trim = 0.25: the
# interquartile mean).
#
# What to look for in the figure (lead V2): the individual beats (gray) and the two averages, which
# coincide: the trimmed mean of a record without outlying beats is nearly its median (a relative RMS
# difference of about 3 %).
# %%
pre, post = round(0.5 * fs), round(0.7 * fs)  # samples: 500 ms before and 700 ms after the R-peak
use = np.array([p for p in pos[normal] if p - pre >= 0 and p + post < x.shape[1]])
avg, n_beats = avg_beat_multilead(x, use, pre, post, "median")
trim = 0.25  # fraction cut at each end: the interquartile mean
avg_t, n_t = avg_beat_trimmed_multilead(x, use, pre, post, trim=trim)
diff_rms = np.sqrt(np.mean((avg_t - avg) ** 2)) / np.sqrt(np.mean(avg ** 2))
print(f"{len(use)} beats averaged; trimmed mean vs median beat: relative RMS difference {diff_rms:.4f}")
tb = (np.arange(pre + post + 1) - pre) / fs * 1000.0  # ms from the R-peak
lead = 7  # V2 (0-based lead 7: I, II, III, aVR, aVL, aVF, V1, V2, ...)

def beat_matrix(sig, positions):
    """The windows [-pre, post] of the given beats (rows), NaN outside the record."""
    out = np.full((len(positions), pre + post + 1), np.nan)
    for i, p in enumerate(positions):
        lo, hi = max(p - pre, 0), min(p + post, len(sig) - 1)
        out[i, lo - (p - pre):hi - (p - pre) + 1] = sig[lo:hi + 1]
    return out


beats_v2 = beat_matrix(x[lead], pos)
plt.figure(figsize=(14, 4.5))
plt.plot(tb, beats_v2[normal].T, color="0.8", lw=0.6)
plt.plot(tb, avg[lead], "b", lw=1.5, label="median beat")
plt.plot(tb, avg_t[lead], "k--", lw=1.5, label="trimmed mean (25 %)")
plt.plot([], [], color="0.8", label="individual beats")
plt.title("Lead V2: the median and trimmed-mean beats coincide")
plt.xlabel("time from the R-peak (ms)")
plt.ylabel("V2 (uV)")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0))
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## One corrupted beat: mean, median and trimmed mean
# The robust averages earn their keep when a beat is corrupted. Here a copy of the record gets an
# artifact on one beat (beat 5): a Gaussian bump of 1000 uV and 40 ms width (SD) at 150 ms after
# its R-peak, on every lead (as an electrode movement would add), and the three averages are
# compared with the median beat of the clean record. What to look for in the figure (lead V2; left,
# the whole beat with the zoom shaded; right, the zoom on the ST-T segment): the mean beat carries one ninth of
# the bump (about 110 uV), the median and the
# trimmed mean (which cuts the two extreme beats of nine at each end) do not move.
# %%
bad_beat = 4  # 0-based: beat 5
bump_uv, bump_ms, bump_at_ms = 1000.0, 40.0, 150.0  # uV, ms (SD), ms after the R-peak
xc = x.copy()
n = np.arange(x.shape[1])
xc += bump_uv * np.exp(-0.5 * ((n - pos[bad_beat] - bump_at_ms * fs / 1000) / (bump_ms * fs / 1000)) ** 2)
averages = {"mean": avg_beat_multilead(xc, use, pre, post, "mean")[0],
            "median": avg_beat_multilead(xc, use, pre, post, "median")[0],
            f"trimmed mean ({100 * trim:.0f} %)": avg_beat_trimmed_multilead(xc, use, pre, post, trim=trim)[0]}
for name, a in averages.items():
    err = np.sqrt(np.mean((a - avg) ** 2)) / np.sqrt(np.mean(avg ** 2))
    print(f"corrupted beat 5, {name}: relative RMS difference from the clean median beat {err:.3f}")
st_view = (30, 600)  # ms: the zoomed span, the ST-T segment
fig, ax = plt.subplots(1, 2, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1.3]})
for a_ in ax:
    a_.plot(tb, beat_matrix(xc[lead], [pos[bad_beat]])[0], color="r", lw=0.8, label="the corrupted beat")
    a_.plot(tb, avg[lead], color="0.6", lw=3, label="median beat of the clean record")
    for (name, a), st in zip(averages.items(), ("C0-", "k--", "C2:")):
        a_.plot(tb, a[lead], st, lw=1.5, label=name)
    a_.set_xlabel("time from the R-peak (ms)")
    a_.grid(True)
ax[0].axvspan(*st_view, color="tab:blue", alpha=0.1, lw=0)
ax[0].set_ylabel("V2 (uV)")
ax[0].set_title("The whole beat of V2 (shaded: the zoom)")
ax[1].set_xlim(st_view)
ax[1].set_ylim(-300, 1300)
ax[1].set_title("Zoom on the ST-T segment")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0))
fig.suptitle("One corrupted beat of nine: the mean moves by a ninth of the artifact, the median and the trimmed "
             "mean do not")
fig.tight_layout()

# %% [markdown]
# ## Delineation of the median beat and selection of similar beats
# `ecg_delineate_avg_beat` gives the wave boundaries of the median beat (its alignment sample is
# pre, the R-peak; the median RR interval in ms sets its search windows). `beat_select_similar`
# compares the ST-T segment, from the QRS offset to the T-wave offset (relative to the R-peak), of
# every beat with the median segment, with its defaults: a correlation of at least 0.9 and a
# relative RMS difference of at most 0.5.
#
# What to look for in the figure: (left) the beats of V2 with the delineated segments of the median
# beat shaded (P wave, and the ST-T segment compared by beat_select_similar), the rejected beat in red;
# (right) the ST-T correlation of each beat with the median segment, and the 0.9 threshold.
# %%
rr_ms = float(np.median(np.diff(r))) * 1000.0 / fs
g = ecg_delineate_avg_beat(avg, fs, pre, rr_ms)["global"]
print(f"median beat: QRS {(g['qrs_offset'] - g['qrs_onset']) / fs * 1000:.0f} ms, "
      f"QT {(g['t_offset'] - g['qrs_onset']) / fs * 1000:.0f} ms (median RR {rr_ms:.0f} ms)")
keep, c_st, rel_rms = beat_select_similar(x, pos, g["qrs_offset"] - pre, g["t_offset"] - pre)
print(f"ST-T similar beats: {int(np.sum(keep))} of {keep.size}; correlations {np.round(c_st, 3)}")
ms = lambda n: (n - pre) / fs * 1000.0  # sample of the median beat -> ms from the R-peak
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={"width_ratios": [2, 1]})
ax[0].axvspan(ms(g["p_onset"]), ms(g["p_offset"]), color="C2", alpha=0.15, label="P wave")
ax[0].axvspan(ms(g["qrs_offset"]), ms(g["t_offset"]), color="C1", alpha=0.15, label="ST-T segment")
ax[0].plot(tb, beats_v2[keep].T, color="0.6", lw=0.6)
ax[0].plot(tb, beats_v2[~keep].T, color="r", lw=1.2)
ax[0].plot(tb, avg[lead], "k", lw=1.5, label="median beat")
ax[0].plot([], [], color="0.6", label="selected beats")
ax[0].plot([], [], color="r", label="rejected beat")
ax[0].set_title("beat_select_similar on the ST-T segment (lead V2 shown)")
ax[0].set_xlabel("time from the R-peak (ms)")
ax[0].set_ylabel("V2 (uV)")
ax[0].legend(loc="lower left", fontsize=8)
ax[1].bar(np.arange(1, keep.size + 1), c_st, color=np.where(keep, "0.6", "r"))
ax[1].axhline(0.9, color="k", ls="--", lw=1, label="min_corr = 0.9")
ax[1].set_ylim(0.5, 1.0)
ax[1].set_title("ST-T correlation of each beat")
ax[1].set_xlabel("beat")
ax[1].set_ylabel("correlation")
ax[1].legend(loc="lower left", fontsize=8)
for a in ax:
    a.grid(True)
plt.tight_layout()

# %% [markdown]
# The rejected beat is the last one, and its whole window is shifted down (its level 80 to 60 ms
# before the R-peak, in the PR segment, printed below against that of the other beats, filtered and
# raw): by about 85 uV after the filter, of which about 30 uV is in the raw samples. Its T wave is
# complete (the record ends about 20 ms after its T end): most of the shift is the edge transient of
# the zero-phase high-pass prefilter at the end of the record. Taking the beat out of the average is
# the right decision, for a reason that is not in the beat itself.
# %%
lvl = lambda sig, p: float(np.mean(sig[p - round(0.08 * fs):p - round(0.06 * fs)]))  # uV, 80-60 ms before
last = len(pos) - 1
print(f"V2 level 80-60 ms before the R-peak: last beat {lvl(x[lead], pos[last]):.0f} uV filtered, "
      f"{lvl(raw[lead], pos[last]):.0f} uV raw; median of the other beats "
      f"{np.median([lvl(x[lead], p) for p in pos[:last]]):.0f} uV filtered, "
      f"{np.median([lvl(raw[lead], p) for p in pos[:last]]):.0f} uV raw")

# %% [markdown]
# ## Synchrony of the P and T waves with the beats
# For each wave, the segment between its onset and offset on the median beat is compared with the
# same segment of every dominant beat: the median correlation and the energy ratio (average over
# beats) are near one for a wave that repeats in every beat. As a negative control, the same
# indices on a window of the TP segment (500 to 600 ms after the R-peak, after the T wave and
# before the next P wave, about as long as the P wave), where nothing is time-locked to the beats:
# the beats' segments are noise and baseline residue, which the averaging cancels.
#
# What to look for in the figure (lead II, where the P wave is largest; left, the whole median beat
# with the two windows shaded; middle and right, the zooms on them): the P-wave segments of the beats
# (gray) follow the P wave of the median beat (the segment means removed, as in the index); in
# the TP window the beats scatter around a flat average. The low gray beat of the left panel is the last
# one, shifted by the filter transient described above.
# %%
ctrl_ms = (500.0, 600.0)  # ms after the R-peak: the TP segment
windows = {"P wave": (g["p_onset"], g["p_offset"]), "T wave": (g["t_onset"], g["t_offset"]),
           "TP window (control)": tuple(pre + round(v * fs / 1000) for v in ctrl_ms)}
sync = {}
for name, (w0, w1) in windows.items():
    sync[name] = wave_synchrony_index(x, pos[normal], avg, pre, w0, w1)
    print(f"{name}: median correlation {sync[name][0]:.3f}, energy ratio {sync[name][1]:.3f} "
          f"({sync[name][2]} beats)")
lead_ii = 1  # 0-based: lead II
beats_ii = beat_matrix(x[lead_ii], pos[normal])
fig, (ax_beat, *axs) = plt.subplots(1, 3, figsize=(16, 4.5), gridspec_kw={"width_ratios": [1.4, 1, 1]})
ax_beat.plot(tb, beats_ii.T, color="0.7", lw=0.6)
ax_beat.plot(tb, avg[lead_ii], "k", lw=1.5)
ax_beat.set_title("Lead II, the whole beat (shaded: the zooms)")
ax_beat.set_xlabel("time from the R-peak (ms)")
ax_beat.set_ylabel("lead II (uV)")
ax_beat.grid(True)
for a, name, col in zip(axs, ("P wave", "TP window (control)"), ("C2", "C1")):
    w0, w1 = windows[name]
    ax_beat.axvspan(tb[w0], tb[w1], color=col, alpha=0.2, lw=0, label=name)
    k = np.arange(w0, w1 + 1)
    seg = beats_ii[:, k][np.all(np.isfinite(beats_ii[:, k]), axis=1)]  # the beats with the segment in the record
    seg = seg - seg.mean(axis=1, keepdims=True)
    a.plot(tb[k], seg.T, color="0.7", lw=0.8)
    a.plot(tb[k], avg[lead_ii, k] - avg[lead_ii, k].mean(), "k", lw=2, label="median beat")
    a.plot([], [], color="0.7", label="beats")
    a.set_title(f"{name}: correlation {sync[name][0]:.2f}, energy ratio {sync[name][1]:.2f}", fontsize=10)
    a.set_xlabel("time from the R-peak (ms)")
    a.legend(loc="upper left", fontsize=8)
    a.grid(True)
    a.set_ylim(-100, 110)
ax_beat.legend(loc="upper right", fontsize=8)
axs[0].set_ylabel("lead II, segment mean removed (uV)")
fig.suptitle("A time-locked wave survives the averaging; the TP-segment noise does not")
fig.tight_layout()
plt.show()

# %% [markdown]
# The P wave is time-locked (correlation about 0.85) though smaller than the noise of single beats
# (energy ratio about 0.7), the T wave strongly; the TP control gives a low correlation and an energy
# ratio far below one: what an unlocked atrial activity (fibrillatory waves) would give in the P
# window.
