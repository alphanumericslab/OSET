"""Channel quality indexes of a multichannel fetal ECG recording, and the channel rankings they give.

A signal quality index (SQI) is a number per channel that rates how ECG-like (or how clean) the channel is.
With several channels, ranking them by an SQI selects the best ones for further processing. The indexes shown
here look at different properties of the signal:

- non-Gaussianity (`sqi_negentropy`): the ECG is spiky, noise is closer to Gaussian;
- zero crossings (`sqi_zero_crossing`): broadband noise crosses zero far more often than an ECG;
- power fluctuations (`sqi_power_fluctuation`) and power-envelope level crossings
  (`sqi_power_level_crossing`): a clean ECG has a regular local power, about two crossings per beat;
- pseudo-periodicity (`sqi_pseudo_periodicity`) and beat shape variability (`sqi_beat_shape_variability`):
  the beats of a clean ECG repeat at the heart rate with the same shape;
- saturation (`sqi_saturation_detector`): clipped channels have long runs at their extreme values;
- three QRS-like matched filters (`sqi_multi_matched_filter`): how well the fetal QRS complexes stand out of
  the background and repeat from beat to beat, in the abdominal channels.

The data are the DaISy recording (fetal_ecg_0001): 8 channels, 10 s at 250 Hz, channels 1-5 abdominal (the
fetal ECG is visible, under the stronger maternal ECG) and 6-8 thoracic (maternal ECG only).

A second part degrades one clean channel in known ways (white noise at several SNRs, baseline wander, a flat
stretch, spikes, clipping) and shows what moves each index, with a summary table of index x condition.

What to look for: the maternal indexes (pseudo-periodicity, beat shape) rank the thoracic channels 6-8 first;
among the abdominal channels, the fetal matched filters pick the one where the fetal QRS complexes
stand out best. On the degraded copies, no index sees every artefact, and some react to an artefact as if
the channel were cleaner (the negentropy to spikes, the zero crossings to wander and spikes). Try another
rough heart rate (e.g. the fetal 2.2 Hz in `sqi_pseudo_periodicity`) and see how the ranking changes.

Python twin of matlab/examples/sqi/example_sqi_indexes.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.peak_detection import peak_det_local_search
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng
from oset.sqi import (
    sqi_beat_shape_variability,
    sqi_multi_matched_filter,
    sqi_negentropy,
    sqi_power_fluctuation,
    sqi_power_level_crossing,
    sqi_pseudo_periodicity,
    sqi_saturation_detector,
    sqi_zero_crossing,
)

# Colours (RGB), the same in the MATLAB twin
C_MATERNAL = (1.000, 0.498, 0.055)  # maternal R-peaks
C_ABD = (0.122, 0.467, 0.706)       # abdominal channels, degraded copies
C_THOR = (0.498, 0.498, 0.498)      # thoracic channels, the clean channel
C_RED = (0.839, 0.153, 0.157)       # an index rising, matched-filter peaks

# %% [markdown]
# ## Data
# The DaISy recording (8 channels, 250 Hz; amplitude units not documented, the indexes do not depend on
# them). The baseline wander, estimated by a zero-phase lowpass filter with a 1 Hz cut-off (below the
# heart rates), is removed.
# %%
rec = load_sample("fetal_ecg_0001")
fs = rec["fs"]
x = rec["data"] - lp_filter_zero_phase(rec["data"], 1.0 / fs)
print(f"{x.shape[0]} channels, {x.shape[1]} samples, fs = {fs:g} Hz")

# %% [markdown]
# ## Indexes of the whole signal
# The window of the power indexes is 0.2 s (shorter than a beat, so that each QRS complex shows in the power
# envelope) and the crossing level of `sqi_power_level_crossing` is 30 % of the largest envelope value. The
# maternal heart rate, about 1.3 Hz (78 bpm), is the rough rate of the periodicity indexes. Each index
# returns the channel ranking, best first (channel numbers 1 to 8 in both languages).
# %%
w_power = round(0.2 * fs)  # power window: 0.2 s, shorter than a beat (samples)
level = 0.3                # crossing level of the power envelope, a fraction of its maximum
f_maternal = 1.3           # rough maternal heart rate (Hz)
NAMES = ["sqi_negentropy", "sqi_zero_crossing", "sqi_power_fluctuation", "sqi_power_level_crossing",
         "sqi_pseudo_periodicity", "sqi_beat_shape_variability", "sqi_saturation_detector"]


def all_indexes(y):
    """The seven indexes of the channels (rows) of y: a list of (index, rank) pairs, in the order of NAMES."""
    return [sqi_negentropy(y), sqi_zero_crossing(y), sqi_power_fluctuation(y, w_power)[:2],
            sqi_power_level_crossing(y, w_power, level)[:2],
            sqi_pseudo_periodicity(y, f_maternal, fs, "STACKED_BEATS"),
            sqi_beat_shape_variability(y, f_maternal, fs, "STACKED_BEAT_EIG"), sqi_saturation_detector(y)]


results = all_indexes(x)
for name, (index, rank) in zip(NAMES, results):
    print(f"{name:28s} ranking: {' '.join(str(int(r) + 1) for r in np.ravel(rank))}")
index_pp = np.ravel(results[4][0])
print("pseudo-periodicity index:", " ".join(f"{v:.3f}" for v in index_pp))

# %% [markdown]
# The figure shows the first 5 s of the eight channels, one row each, with the maternal R-peaks (orange,
# detected by `peak_det_local_search` on the thoracic channel 8 at 1.3 Hz) and the pseudo-periodicity index
# of each channel written on its row.
# %%
t = np.arange(x.shape[1]) / fs
shown = t < 5.0  # the first 5 s, so that the individual beats can be seen
m_idx = np.ravel(peak_det_local_search(x[7], f_maternal / fs, 1)[1]).astype(int)  # maternal R-peaks (0-based)
fig, ax = plt.subplots(x.shape[0], 1, figsize=(14, 18), sharex=True)
for i, a in enumerate(ax):
    a.plot(t[shown], x[i, shown], color=C_ABD if i < 5 else C_THOR, lw=0.9)
    lo, hi = x[i, shown].min(), x[i, shown].max()
    for k, j in enumerate(m_idx[t[m_idx] < 5.0]):
        a.plot([t[j], t[j]], [lo, hi], "-", color=C_MATERNAL, lw=1.2, alpha=0.7,
               label="maternal R-peaks" if k == 0 else None)
    a.set_ylabel(f"ch {i + 1}\n({'abd' if i < 5 else 'thor'})", rotation=0, ha="right", va="center")
    a.set_yticks([])
    a.text(1.005, 0.5, f"{index_pp[i]:.3f}", transform=a.transAxes, ha="left", va="center", fontsize=12,
           fontweight="bold")
    a.set_xlim(0, 5.0)
ax[0].legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=9)
ax[0].set_title("Pseudo-periodicity at the maternal rate (index on the right of each row)", loc="right")
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the channels (blue: abdominal; grey: thoracic) with the maternal R-peaks. What to look for: the
# thoracic channels 6-8, where the maternal ECG is clean and repeats at the orange lines, have the highest
# pseudo-periodicity (0.97 to 0.98); the abdominal channels mix the maternal and the faster, smaller fetal
# beats, and channels 1 and 4, where the fetal ECG and the noise are largest relative to the maternal
# beats, have the lowest.*
#
# ## What each index responds to
# To see what moves each index, one clean channel (the thoracic channel 8: maternal ECG only, rms about 124
# record units) is degraded in known ways, one copy per condition:
#
# - white noise (uniform, from the MATLAB-compatible generator seeded as rng(0)) at SNRs of 30, 20, 10, 5, 0
#   and -5 dB (noise power relative to the power of the clean channel);
# - baseline wander: a 0.3 Hz sinusoid (a breathing rate) as large as the largest R wave;
# - a flat lead: the channel set to zero from 4 to 7 s;
# - spikes: 20 one-sample spikes (two per second on average) three times as large as the largest R wave, at
#   random times;
# - clipping: the channel clipped at half its largest absolute value (an amplifier saturating).
#
# All the copies are rows of one matrix, so each index is computed on them in one call, with the settings of
# the first part.
# %%
clean = x[7]
n = clean.size
p_clean = np.var(clean)           # power of the clean channel (record units squared)
r_max = np.max(np.abs(clean))     # largest R wave (record units)
snrs = [30.0, 20.0, 10.0, 5.0, 0.0, -5.0]  # noise SNRs (dB)
wander_hz = 0.3                   # baseline wander frequency (Hz): a breathing rate
flat_from, flat_to = 4.0, 7.0     # flat lead (s)
n_spikes, spike_gain = 20, 3.0    # number of spikes; their height, in largest R waves
clip_at = 0.5                     # clipping level, a fraction of the largest absolute value
rng(0)
unit_noise = np.sqrt(12.0) * (rand(1, n).ravel() - 0.5)  # uniform noise of unit standard deviation
spike_at = np.floor(rand(1, n_spikes).ravel() * n).astype(int)  # 0-based spike samples
conditions = {"clean": clean}
for snr in snrs:
    conditions[f"noise {snr:g} dB"] = clean + np.sqrt(p_clean / 10 ** (snr / 10)) * unit_noise
conditions["baseline wander"] = clean + r_max * np.sin(2 * np.pi * wander_hz * t)
flat = clean.copy()
flat[(t >= flat_from) & (t < flat_to)] = 0.0
conditions["flat lead"] = flat
spiky = clean.copy()
spiky[spike_at] += spike_gain * r_max
conditions["spikes"] = spiky
conditions["clipping"] = np.clip(clean, -clip_at * r_max, clip_at * r_max)
cond_names = list(conditions)
degraded = np.vstack(list(conditions.values()))  # conditions x samples
table = np.vstack([np.ravel(index) for index, _ in all_indexes(degraded)])  # indexes x conditions
short = ["clean"] + [f"{s:g} dB" for s in snrs] + ["wander", "flat", "spikes", "clip"]  # column titles
print(f"{'condition':28s}" + "".join(f"{c:>9s}" for c in short))
for name, row in zip(NAMES, table):
    print(f"{name:28s}" + "".join(f"{v:9.3f}" for v in row))

# %% [markdown]
# The clean channel and five of the degraded copies, over 2 to 8 s (the flat stretch included), each drawn
# over the clean channel (grey):
# %%
panel = ["clean", "noise 10 dB", "noise 0 dB", "baseline wander", "flat lead", "spikes", "clipping"]
seg = (t >= 2.0) & (t < 8.0)
fig, ax = plt.subplots(4, 2, figsize=(14, 11), sharex=True)
for a, name in zip(ax.ravel(), panel):
    a.plot(t[seg], clean[seg], color=C_THOR, lw=0.8)
    a.plot(t[seg], conditions[name][seg], color=C_ABD, lw=0.9)
    a.set_title(name, fontsize=11)
ax[-1, 1].axis("off")
for a in ax[:, 0]:
    a.set_ylabel("record units")
for a in (ax[-1, 0], ax[-2, 1]):
    a.set_xlabel("time (s)")
    a.xaxis.set_tick_params(labelbottom=True)
fig.suptitle("The clean channel 8 (grey) and its degraded copies (blue)")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: what the indexes are given. What to look for: at 10 dB the beats are still clear, at 0 dB they are
# half buried; the wander moves the whole trace, the flat stretch removes four beats, the spikes are much
# taller than the R waves, and the clipping cuts the R waves.*
#
# The next figure follows each index as the noise grows, from the clean channel (left) to -5 dB (right):
# %%
x_snr = [40.0] + snrs  # where the clean channel is drawn on the SNR axis (dB)
fig, ax = plt.subplots(2, 4, figsize=(14, 7))
for a, name, row in zip(ax.ravel(), NAMES, table):
    a.plot(x_snr, row[:len(x_snr)], "o-", color=C_ABD, lw=1.5)
    a.set_xticks(x_snr)
    a.set_xticklabels(["clean"] + [f"{s:g}" for s in snrs], fontsize=8)
    a.set_xlim(43, -8)  # decreasing SNR from left to right
    a.set_title(name.replace("sqi_", ""), fontsize=10)
    a.set_xlabel("noise SNR (dB)")
ax[-1, -1].axis("off")
fig.suptitle("Each index against the noise level (left: clean; right: noise power three times the ECG's)")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the index of the noisy copies against their SNR. What to look for: the negentropy, the power
# fluctuation and the two periodicity indexes fall steadily as the noise grows and the zero crossings rise
# (noise crosses zero far more often than an ECG), so these five grade the noise level; the power-level
# crossings stay at their clean value down to 10 dB, then jump about (the envelope crosses its level many
# times, then never), so they detect strong noise but do not grade it; the saturation detector hardly moves,
# since noise is not saturation.*
#
# The table below gathers every index (row) for every condition (column): the colour is the change from the
# clean channel, scaled per index by its largest change over the conditions (red: the index rises; blue: it
# falls), the raw value is written in each cell.
# %%
summary = ["clean", "noise 20 dB", "noise 10 dB", "noise 0 dB", "baseline wander", "flat lead", "spikes", "clipping"]
cols = [cond_names.index(c) for c in summary]
tab = table[:, cols]
change = tab - tab[:, :1]
scale = np.max(np.abs(change), axis=1, keepdims=True)
change = np.divide(change, scale, out=np.zeros_like(change), where=scale > 0)
cmap = LinearSegmentedColormap.from_list("blue_white_red", [C_ABD, (1.0, 1.0, 1.0), C_RED], N=256)
fig, a = plt.subplots(figsize=(14, 6))
a.imshow(change, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
for i in range(tab.shape[0]):
    for j in range(tab.shape[1]):
        a.text(j, i, f"{tab[i, j]:.3f}", ha="center", va="center", fontsize=10,
               color="w" if abs(change[i, j]) > 0.6 else "k")
a.set_xticks(np.arange(len(summary)))
a.set_xticklabels([c.replace(" ", "\n", 1) for c in summary], fontsize=9)
a.set_yticks(np.arange(len(NAMES)))
a.set_yticklabels(NAMES)
a.set_title("Index x condition: change from the clean channel (red: rises, blue: falls), raw values in the cells")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: how each index reacts to each artefact. What to look for: no index sees everything, and some
# react the wrong way. The spikes raise the negentropy and lower the zero crossings, as a cleaner ECG would;
# the wander lowers the zero crossings to almost none, again as if the channel were cleaner, while the
# negentropy collapses. The periodicity indexes fall with noise, wander and spikes, but not for a flat
# stretch; the saturation detector flags the clipping clearly (3.16 % of the samples, against at most 0.2 %
# otherwise), and the beat shape variability and the negentropy fall with it. The two periodicity indexes take the same values here except
# for the flat lead and the clipping, which change the beat shapes but not their timing. To choose an index,
# read the row of the artefact you expect.*
#
# %% [markdown]
# ## Fetal QRS matched filters
# `sqi_multi_matched_filter` correlates every channel with three QRS-like templates (of fetal QRS width) and
# detects the peaks of their envelope at the rough fetal heart rate, 2.2 Hz (132 bpm). Score 1 is a
# spike-to-background ratio and score 2 the beat-to-beat regularity of the envelope. It is applied to the
# abdominal channels 1-5 only (the thoracic channels have no fetal ECG, and their strong maternal QRS
# complexes would win); it returns the peak train of the best channel. The figure zooms on the first 5 s of
# that channel: the peaks of the envelope, searched at the fetal rate, fall on the small fetal QRS complexes
# and on the much larger maternal ones. The scores rate how QRS-like and regular a channel is; a fetal R-peak
# detection needs the maternal ECG to be removed first (see `example_periodic_components`).
# %%
f_fetal = 2.2           # rough fetal heart rate (Hz)
abdominal = np.arange(5)  # channels 1-5
score1, score2, peaks1, peaks2, rank1, rank2 = sqi_multi_matched_filter(x[abdominal], f_fetal, fs)
print("score 1:", " ".join(f"{v:.2f}" for v in np.ravel(score1)))
print("fetal matched-filter ranking (score 1):", " ".join(str(int(r) + 1) for r in np.ravel(rank1)))
print("fetal matched-filter ranking (score 2):", " ".join(str(int(r) + 1) for r in np.ravel(rank2)))
best = int(np.ravel(rank1)[0])
idx = np.flatnonzero(np.ravel(peaks1))
print(f"best fetal channel: {best + 1}, {idx.size} matched-filter peaks, first at samples {' '.join(str(i + 1) for i in idx[:3])}"
      " (1-based)")
in_view = idx[t[idx] < 5.0]
fig, a = plt.subplots(figsize=(14, 4.5))
a.plot(t[shown], x[best, shown], color=C_ABD, lw=0.9, label=f"abdominal channel {best + 1}")
a.plot(t[in_view], x[best, in_view], "o", color=C_RED, label="matched-filter peaks (searched at 2.2 Hz)")
a.set_title(f"Best channel by score 1: channel {best + 1}; the peaks fall on fetal and maternal QRS complexes")
a.set_xlim(0, 5.0)
a.set_xlabel("time (s)")
a.set_ylabel("amplitude (record units)")
a.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the best abdominal channel by the matched filters, with the peaks they found. What to look for:
# the peaks fall at a fetal-like rate, on the small fetal QRS complexes and on the large maternal ones.*
