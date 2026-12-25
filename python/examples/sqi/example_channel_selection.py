"""Ranking of the channels of a multichannel ECG by a combination of signal quality indexes.

In multichannel recordings, some channels are noisier or less informative than others, and
signal quality indexes (SQIs) are used to rank them automatically. Each SQI measures one property
of a good ECG channel; a weighted combination of their ranks gives the final ranking
(`sqi_rank_channels`, which takes the list of SQI functions and their weights). This example
uses:

* saturation (`sqi_level_crossing`): the fraction of samples near the minimum or maximum of the
  channel (saturated channels are ranked last);
* fetal-band energy (`sqi_fetal_band_energy`): the percentage of the channel energy in the fetal ECG band (a fixed bandpass filter);
* power fluctuations (`sqi_power_fluctuation`) in short (0.2 s) and long (3 s) windows;
* negentropy (`sqi_negentropy`): non-Gaussianity, which is large for spiky ECG-like signals and
  small for Gaussian noise;
* zero crossings (`sqi_zero_crossing`): the rate of sign changes (high for noise).

What to look for: the score of every channel (the weighted mean of its ranks minus one: 0 for a
channel ranked first by every index) and the three selected channels; when three channels are
corrupted (muscle artifact, clipping, electrode motion), they leave the selection (the clipped and
the electrode-motion channels fall to the bottom of the ranking, the muscle-artifact channel to the
middle), and the beat SNR, an independent quality measure, agrees with the score (a negative rank
correlation: a lower score for a higher beat SNR). The selection is made once on
the 10-s record (no sliding window). Try changing the weights of the ranks. The gallery notebooks
`sqi/example_sqi_indexes`, `sqi/example_sqi_fetal_channels` and `sqi/example_sqi_signal_level`
show the individual indexes.

Python twin of matlab/examples/sqi/example_channel_selection.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import iirnotch
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.noise import biosignal_noise_gen
from oset.sqi import sqi_beat_snr, sqi_level_crossing, sqi_rank_channels

# %% [markdown]
# ## Data and preprocessing
# Ten seconds of a 15-lead ECG at 1 kHz: mean and baseline removal (lowpass at 0.7 Hz subtracted),
# lowpass filtering at 200 Hz, a 60 Hz notch filter and normalization to unit variance.
# %%
rec = load_sample("ecg_0011")
data = rec["data"][:, :10000]
fs = rec["fs"]

# preprocessing
L1, L2 = data.shape
x = data - data.mean(axis=1, keepdims=True)
x = x - lp_filter_zero_phase(x, 0.7 / fs)
x = lp_filter_zero_phase(x, 200 / fs)
Wo = 60 / (fs / 2)
b, a = iirnotch(Wo, Wo / 35)
x = lfilter(b, a, x, axis=1)
x = (x - x.mean(axis=1, keepdims=True)) / np.std(x, axis=1, ddof=1).reshape(-1, 1)

# %% [markdown]
# ## Signal quality indexes and ranking
# Six indexes per channel; the saturation index is computed on the raw data (before the
# preprocessing), the others on the preprocessed data. Each index ranks the channels (1: the best),
# in decreasing order of the index when a higher index is better, in increasing order when a lower
# index is better (power fluctuations in long windows, zero crossings). The saturation index is a
# pass/fail test: the channels with more than 30% of their samples close to their minimum or
# maximum get the worst rank. The score of a channel is the weighted mean of its ranks minus one
# (the fetal-band energy has the largest weight), and the channels are ranked by increasing score.
# %%
# saturation index of the raw data (percent of samples between 0.95 max and max, plus between min
# and 0.95 min)
ind0 = (sqi_level_crossing(data, 0.95 * data.max(axis=1), data.max(axis=1))[0]  # upwards saturation
        + sqi_level_crossing(data, data.min(axis=1), 0.95 * data.min(axis=1))[0])  # downwards saturation
# the SQI functions, their extra arguments (windows of 0.2 s and 3 s, in samples) and weights
sqis = [
    {"name": lambda _x: ind0, "weight": 1, "threshold": 30, "threshold_side": "above"},  # saturated: > 30%
    {"name": "sqi_fetal_band_energy", "args": [fs], "weight": 2, "better": "higher"},
    {"name": "sqi_power_fluctuation", "args": [0.2 * fs], "weight": 1, "better": "higher"},
    {"name": "sqi_power_fluctuation", "args": [3 * fs], "weight": 0.5, "better": "lower"},
    {"name": "sqi_negentropy", "weight": 0.5, "better": "higher"},
    {"name": "sqi_zero_crossing", "weight": 0.5, "better": "lower"},
]
I, score, details = sqi_rank_channels(x, sqis)
ind = details["index"]  # index of each channel (columns: the six SQIs)
rank = details["rank"]  # rank of each channel for each SQI (1: the best)

# %% [markdown]
# ## Results
# The three channels with the lowest score are taken as the selected channels (k = 3, a choice of
# the example: `sqi_rank_channels` returns the full ranking, and the caller sets the cut).
# %%
LEAD_NAMES = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6", "vx", "vy", "vz"]
k_sel = 3
t = np.arange(L2) / fs


def show_channels(x, I, score, title, marked=()):
    """All channels in a 3-s window, the k_sel selected ones coloured, with score and rank per row."""
    win = (t >= 2) & (t < 5)
    order = np.empty(L1, dtype=int)
    order[I] = np.arange(L1)  # rank of every channel (0-based)
    fig, axs = plt.subplots(5, 3, sharex=True, sharey=True, figsize=(14, 12))
    for ch in range(L1):
        ax = axs[ch % 5, ch // 5]  # channels 1-5, 6-10 and 11-15 in the three columns
        sel = order[ch] < k_sel
        ax.plot(t[win], x[ch, win], color="C3" if sel else "0.65", linewidth=1.2 if sel else 0.8)
        tag = " (corrupted)" if ch in marked else ""
        ax.set_title(f"{ch + 1} ({LEAD_NAMES[ch]}): score {score[ch]:.2f}, rank {order[ch] + 1}{tag}",
                     fontsize=10, color="C3" if sel else "k", loc="left")
        ax.grid(True)
    for ax in axs[:, 0]:
        ax.set_ylabel("Amplitude\n(unit variance)")
    for ax in axs[-1]:
        ax.set_xlabel("Time (s)")
    fig.suptitle(title)
    fig.tight_layout()
    plt.show()


# %% [markdown]
# **Figure 1.** The 15 preprocessed channels (unit variance, same scale) over 3 s, with the score and
# rank of each channel above its panel; the three selected channels in red.
# %%
show_channels(x, I, score, "Channel selection on the original record (red: the 3 selected channels)")
print("selected channels:", ", ".join(f"{c + 1} ({LEAD_NAMES[c]})" for c in I[:k_sel]))

# %% [markdown]
# ### A record with corrupted channels
# All the leads of this record are of good quality, so their ranking mostly orders good channels. To
# make the point, three channels are corrupted before the same preprocessing and ranking: lead II
# gets real muscle artifact (NSTDB, `biosignal_noise_gen` mode 2) at 0 dB SNR, lead V2 is clipped at
# its 20th and 80th percentiles (a saturated amplifier), and lead V6 gets real electrode motion
# (mode 3) at -5 dB SNR.
# %%
def rank_record(data):
    """Preprocessing, SQIs and ranking of a record, as above: (I, score, preprocessed data)."""
    x = data - data.mean(axis=1, keepdims=True)
    x = x - lp_filter_zero_phase(x, 0.7 / fs)
    x = lp_filter_zero_phase(x, 200 / fs)
    x = lfilter(b, a, x, axis=1)
    x = (x - x.mean(axis=1, keepdims=True)) / np.std(x, axis=1, ddof=1).reshape(-1, 1)
    sat = (sqi_level_crossing(data, 0.95 * data.max(axis=1), data.max(axis=1))[0]
           + sqi_level_crossing(data, data.min(axis=1), 0.95 * data.min(axis=1))[0])
    sq = [dict(sqis[0], name=lambda _x: sat)] + sqis[1:]
    I, score, _ = sqi_rank_channels(x, sq)
    return np.asarray(I).ravel(), np.asarray(score).ravel(), x


corrupted = [1, 7, 11]  # leads II, V2 and V6 (0-based; MATLAB 2, 8, 12)
data_c = data.copy()
p_ch = np.var(data[1])
data_c[1] = data[1] + np.ravel(biosignal_noise_gen(2, p_ch, 0, L2, fs, 0))  # muscle artifact, 0 dB
v = np.sort(data[7])
data_c[7] = np.clip(data[7], v[round(0.2 * L2) - 1], v[round(0.8 * L2) - 1])  # clipped at 20th/80th percentiles
data_c[11] = data[11] + np.ravel(biosignal_noise_gen(3, np.var(data[11]), -5, L2, fs, 0))  # electrode motion, -5 dB
I_c, score_c, x_c = rank_record(data_c)
print("selected channels (corrupted record):", ", ".join(f"{c + 1} ({LEAD_NAMES[c]})" for c in I_c[:k_sel]))
print("ranks of the corrupted channels:",
      ", ".join(f"{LEAD_NAMES[c]} {int(np.flatnonzero(I_c == c)[0]) + 1}" for c in corrupted))

# %% [markdown]
# **Figure 2.** The corrupted record (same layout as Figure 1).
# %%
show_channels(x_c, I_c, score_c, "Channel selection with three corrupted channels (red: the 3 selected)",
              marked=corrupted)

# %% [markdown]
# **Figure 3.** The score of every channel, original and corrupted record; the dashed lines are the
# top-3 cuts (the third lowest score of each record). The corrupted channels get the highest
# (worst) scores.
# %%
fig, ax = plt.subplots(figsize=(14, 5))
ch = np.arange(1, L1 + 1)
ax.bar(ch - 0.2, score, width=0.4, color="C0", label="Original record")
ax.bar(ch + 0.2, score_c, width=0.4, color="C1", label="Corrupted record")
ax.axhline(np.sort(score)[k_sel - 1], color="C0", linestyle="--", label="Top-3 cut, original")
ax.axhline(np.sort(score_c)[k_sel - 1], color="C1", linestyle="--", label="Top-3 cut, corrupted")
ax.set_xticks(ch, [f"{c}\n{LEAD_NAMES[c - 1]}" for c in ch])
ax.set_xlabel("Channel")
ax.set_ylabel("Score (weighted mean rank - 1)")
ax.set_title("Selection scores (lower is better)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True, axis="y")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Is the choice right? An independent check
# The beat SNR (`sqi_beat_snr`, dB: the power of the mean beat over the power of the beat-to-beat
# deviations) is not one of the ranking indexes. It is computed on every channel of the corrupted
# record at the R-peaks detected by `peak_det_likelihood` on all the channels of the original record
# (a multichannel consensus), and compared with the score by the Spearman rank correlation
# (negative when a lower, better score goes with a higher beat SNR).
# %%
peaks_ref = np.flatnonzero(np.ravel(peak_det_likelihood(x, fs)[0]))
snr_c, n_b = sqi_beat_snr(x_c, peaks_ref, fs)
snr_c = np.ravel(snr_c)
rk = lambda v: np.array([np.sum(v < u) + (np.sum(v == u) + 1) / 2 for u in v])  # average ranks (ties shared)
rho = np.corrcoef(rk(score_c), rk(snr_c))[0, 1]
print(f"beat SNR from {n_b} beats; Spearman correlation between the score and the beat SNR: {rho:.2f}")
print(f"beat SNR: selected channels {np.mean(snr_c[I_c[:k_sel]]):.1f} dB (mean), corrupted channels "
      f"{np.mean(snr_c[corrupted]):.1f} dB (mean)")

# %% [markdown]
# **Figure 4.** Two seconds of the best-ranked channel and of the corrupted channel with the worst
# rank, on the same scale (top), and the beat SNR of every channel of the corrupted record, the
# selected channels in red (bottom).
# %%
worst = corrupted[int(np.argmax([np.flatnonzero(I_c == c)[0] for c in corrupted]))]
win = (t >= 3) & (t < 5)
fig, axs = plt.subplots(2, 1, figsize=(14, 8))
axs[0].plot(t[win], x_c[I_c[0], win], "C3", label=f"Best ranked: {I_c[0] + 1} ({LEAD_NAMES[I_c[0]]})")
axs[0].plot(t[win], x_c[worst, win], "0.5",
            label=f"Rejected: {worst + 1} ({LEAD_NAMES[worst]}), rank {int(np.flatnonzero(I_c == worst)[0]) + 1}")
axs[0].set_xlabel("Time (s)")
axs[0].set_ylabel("Normalized amplitude\n(unit variance)")
axs[0].set_title("Selected vs rejected channel (same scale)")
axs[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
axs[0].grid(True)
sel = np.isin(np.arange(L1), I_c[:k_sel])
axs[1].bar(ch, snr_c, color=np.where(sel, "C3", "0.65"))
axs[1].set_xticks(ch, [f"{c}\n{LEAD_NAMES[c - 1]}" for c in ch])
axs[1].set_xlabel("Channel")
axs[1].set_ylabel("Beat SNR (dB)")
axs[1].set_title(f"Beat SNR of the corrupted record (red: selected; Spearman score-SNR {rho:.2f})")
axs[1].grid(True, axis="y")
fig.tight_layout()
plt.show()
