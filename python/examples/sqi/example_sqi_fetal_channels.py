"""Signal quality indexes of fetal ECG channels: which channels of a maternal-fetal recording carry the fetal ECG.

In a recording of the abdomen of a pregnant woman, every channel mixes the strong maternal ECG, the small fetal
ECG and noise. After the maternal ECG is cancelled, the channels are rated by how much fetal ECG they carry.
These indexes rate each channel from a different angle:

- `sqi_fetal_band_energy`: the percentage of the channel energy in the fetal ECG band (about 9 to 61 Hz);
- `sqi_power_deviation`: the standard deviation of the local power envelope of the normalized channel
  (large when the energy is concentrated in QRS complexes);
- `sqi_hr_deviation`: how far the rate of the dominant peaks is from the expected fetal heart rate (Hz);
- `sqi_matched_filter_rr_regularity`: the standard deviation of the RR intervals (samples) found by
  QRS matched filters (small for a regular fetal rhythm);
- `sqi_periodic_noise_detector`: the irregularity (s) of the autocorrelation peaks: a very small value
  flags a channel dominated by a strictly periodic interference (the ECG's RR intervals vary);
- `sqi_envelope_periodicity`: the energy of the envelope spectrum at the harmonics of the beat rate.

The rankings of the six indexes are combined by the vote of `sqi_rank_voting` into a consensus, and compared
with a reference: the fetal beat signal-to-noise ratio of each channel (`sqi_beat_snr`, dB), measured at the
fetal R-peaks.

The data are the DaISy recording (fetal_ecg_0001): 8 channels, 10 s at 250 Hz; channels 1-5 are abdominal
(named A1 to A5 below: maternal and fetal ECG) and channels 6-8 thoracic (T1 to T3: maternal ECG only).

What to look for: the abdominal channels rank above the thoracic ones by most indexes and by the reference;
the indexes disagree on the order within the abdominal channels, and the consensus of their rankings agrees
with the reference (rank correlation +0.79) without having to know beforehand which single index suits the
record. Try a wrong expected heart rate (e.g. the maternal 1.3 Hz) and see the HR
deviation and the rankings change.

Python twin of matlab/examples/sqi/example_sqi_fetal_channels.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import pica
from oset.ecg.peak_detection import peak_det_likelihood, peak_det_local_search
from oset.generic.filters import lp_filter_zero_phase
from oset.sqi import (
    sqi_beat_snr,
    sqi_envelope_periodicity,
    sqi_fetal_band_energy,
    sqi_hr_deviation,
    sqi_matched_filter_rr_regularity,
    sqi_periodic_noise_detector,
    sqi_power_deviation,
    sqi_rank_voting,
)

# Colours (RGB), the same in the MATLAB twin
C_MATERNAL = (1.000, 0.498, 0.055)  # maternal R-peaks
C_FETAL = (0.173, 0.627, 0.173)     # fetal R-peaks
C_ABD = (0.122, 0.467, 0.706)       # abdominal channels
C_THOR = (0.498, 0.498, 0.498)      # thoracic channels

# %% [markdown]
# ## Data, maternal and fetal R-peaks
# The baseline wander (zero-phase lowpass, 1 Hz cut-off, below the heart rates) is removed; the amplitude units
# of the record are not documented, the indexes do not depend on them. The maternal R-peaks are detected by
# `peak_det_likelihood` on the thoracic channel T3, where the maternal ECG is clean. The maternal ECG is then
# cancelled in all channels by periodic component analysis (`pica`, at the maternal R-peaks): its three most
# maternal components are removed. The fetal R-peaks are detected on the residual of A1 by
# `peak_det_local_search` at the rough fetal heart rate of 2.2 Hz (132 bpm).
# %%
rec = load_sample("fetal_ecg_0001")
fs = rec["fs"]
x = rec["data"] - lp_filter_zero_phase(rec["data"], 1.0 / fs)
n_ch, n = x.shape
t = np.arange(n) / fs
names = [f"A{i + 1}" for i in range(5)] + [f"T{i + 1}" for i in range(3)]
print(f"{n_ch} channels, {n} samples, fs = {fs:g} Hz")

m_idx = np.asarray(peak_det_likelihood(x[7], fs)[2], dtype=int)  # maternal R-peaks (0-based)
m_train = np.zeros(n)
m_train[m_idx] = 1.0
y_m, W_m, A_m = pica(x, m_train)
k_maternal = 3  # maternal components removed
x_res = x - A_m[:, :k_maternal] @ y_m[:k_maternal]
f_fetal = 2.2  # rough fetal heart rate (Hz)
f_src = x_res[0]
f_idx = np.ravel(peak_det_local_search(np.abs(f_src - np.median(f_src)), f_fetal / fs, 1)[1]).astype(int)
print(f"maternal beats: {m_idx.size}, {60 * fs / np.median(np.diff(m_idx)):.0f} bpm; "
      f"fetal beats: {f_idx.size}, {60 * fs / np.median(np.diff(f_idx)):.0f} bpm")

# %% [markdown]
# The figure shows the first 4 s of the eight channels (before the maternal cancellation), one row each, with
# the maternal (orange) and fetal (green, dashed) R-peaks on every row.
# %%
view = t < 4.0  # 4 s: five maternal and nine fetal beats
fig, ax = plt.subplots(n_ch, 1, figsize=(14, 18), sharex=True)
for i in range(n_ch):
    a = ax[i]
    a.plot(t[view], x[i, view], color=C_ABD if i < 5 else C_THOR, lw=0.9)
    lo, hi = x[i, view].min(), x[i, view].max()
    for k, j in enumerate(m_idx[t[m_idx] < 4.0]):
        a.plot([t[j], t[j]], [lo, hi], "-", color=C_MATERNAL, lw=1.2, alpha=0.7,
               label="maternal R-peaks" if k == 0 else None)
    for k, j in enumerate(f_idx[t[f_idx] < 4.0]):
        a.plot([t[j], t[j]], [lo, hi], "--", color=C_FETAL, lw=1.4, label="fetal R-peaks" if k == 0 else None)
    a.set_ylabel(names[i], rotation=0, ha="right", va="center", fontsize=11)
    a.set_yticks([])
    a.set_xlim(0, 4.0)
ax[0].legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=9)
ax[0].set_title("The eight channels with the maternal and fetal R-peaks (A = abdominal, T = thoracic)", loc="left")
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the recorded channels, each scaled to its own range. What to look for: the maternal QRS complexes
# dominate every channel; the small fetal QRS complexes, at the green lines, are visible on A1 to A3 between
# the maternal beats, hardly on A4 and A5, and not on the thoracic channels.*
#
# ## Indexes of the channels after the maternal cancellation
# The six indexes are computed on the eight residual channels, with settings set for the fetal ECG: the
# expected fetal heart rate is 2.2 Hz; the power envelope window is 0.1 s (shorter than a fetal beat); the
# peaks of `sqi_hr_deviation` must exceed 30 % of the channel maximum; the periodic interference searched by
# `sqi_periodic_noise_detector` is near 4 Hz (a typical rate of the square-wave artifacts of some
# amplifiers); `sqi_envelope_periodicity` uses a 30 ms envelope window (about a fetal QRS width) and +/- 2 DFT
# bins around each harmonic. Each index is oriented so that a larger "goodness" means more fetal-like: the
# band energy, the power deviation, the periodic noise index (a small value flags an interference) and the
# envelope periodicity are better when larger, the HR deviation and the RR irregularity when smaller. The
# rankings of the six indexes are combined by `sqi_rank_voting` (mean position over the rankings).
#
# The reference is the fetal beat SNR of each residual channel: the power of its average fetal beat over that
# of the beat-to-beat residuals, at the fetal R-peaks, with windows of 100 ms before and 200 ms after each
# R-peak (300 ms, shorter than the fetal RR interval of about 450 ms).
# %%
w_power = round(0.1 * fs)  # power envelope window (samples): 0.1 s
th_peak = 0.3              # peak threshold of sqi_hr_deviation, fraction of the channel maximum
f_periodic = 4.0           # rate of the periodic interference searched (Hz)
w_env = round(0.03 * fs)   # envelope window of sqi_envelope_periodicity (samples): 30 ms
guard = 2                  # half-width of the harmonic bands (DFT bins)

labels = ["fetal band energy (%)", "power deviation", "HR deviation (Hz)", "RR irregularity (samples)",
          "periodic noise index (s)", "envelope periodicity"]
larger_better = np.array([True, True, False, False, True, True])
values = np.vstack([
    np.ravel(sqi_fetal_band_energy(x_res, fs)),
    np.ravel(sqi_power_deviation(x_res, w_power)),
    np.ravel(sqi_hr_deviation(x_res, f_fetal, fs, th_peak)),
    np.ravel(sqi_matched_filter_rr_regularity(x_res, f_fetal, fs)[0]),
    np.ravel(sqi_periodic_noise_detector(x_res, fs, f_periodic)[0]),
    np.ravel(sqi_envelope_periodicity(x_res, f_fetal, fs, w_env, guard)),
]).astype(float)  # indexes x channels
goodness = np.where(larger_better[:, None], values, -values)
rankings = np.argsort(-goodness, axis=1, kind="stable")  # best first; ties keep the channel order
consensus, vote = sqi_rank_voting(rankings)
consensus, vote = np.ravel(consensus).astype(int), np.ravel(vote)
snr_db = np.ravel(sqi_beat_snr(x_res, f_idx, fs, pre_ms=100, post_ms=200)[0])
fmt = ["{:.1f}", "{:.3f}", "{:.3f}", "{:.1f}", "{:.3f}", "{:.2f}"]
print(f"{'channel':26s}" + "".join(f"{s:>7s}" for s in names))
for lab, v, f in zip(labels, values, fmt):
    print(f"{lab:26s}" + "".join(f"{f.format(a):>7s}" for a in v))
print(f"{'fetal beat SNR (dB)':26s}" + "".join(f"{a:7.1f}" for a in snr_db))
print("consensus ranking:", " ".join(names[c] for c in consensus),
      "; mean positions:", " ".join(f"{s:.2f}" for s in vote))
print("reference ranking (beat SNR):", " ".join(names[c] for c in np.argsort(-snr_db, kind="stable")))

# %% [markdown]
# The heatmap shows each index (column) per channel (row), the channels in the consensus order (best on top):
# each column is scaled to 0 (least fetal-like channel) to 1 (most fetal-like) after the orientation, and the
# raw value is written in each cell. The last column is the reference fetal beat SNR (dB), scaled the same way.
# %%


def unit_scale(v):
    """Scale to [0, 1] over the channels (0.5 when all are equal)."""
    span = v.max() - v.min()
    return np.full(v.shape, 0.5) if span == 0 else (v - v.min()) / span


heat = np.vstack([unit_scale(g) for g in goodness] + [unit_scale(snr_db)]).T[consensus]  # channels x columns
raw = np.vstack([values, snr_db]).T[consensus]
cmap = LinearSegmentedColormap.from_list("white_blue", [(1.0, 1.0, 1.0), C_ABD], N=256)
fig, a = plt.subplots(figsize=(14, 7))
a.imshow(heat, cmap=cmap, vmin=0, vmax=1, aspect="auto")
for i in range(n_ch):
    for j in range(raw.shape[1]):
        a.text(j, i, (fmt + ["{:.1f}"])[j].format(raw[i, j]), ha="center", va="center", fontsize=10,
               color="w" if heat[i, j] > 0.6 else "k")
a.plot([raw.shape[1] - 1.5] * 2, [-0.5, n_ch - 0.5], "k-", lw=2)  # separates the reference
a.set_xticks(np.arange(raw.shape[1]))
a.set_xticklabels([s.replace(" (", "\n(") for s in labels] + ["reference:\nbeat SNR (dB)"], fontsize=9)
a.set_yticks(np.arange(n_ch))
a.set_yticklabels([f"{names[c]} (vote {s:.2f})" for c, s in zip(consensus, vote)])
a.set_title("Six indexes per channel, channels in consensus order (best on top); colour: 1 = most fetal-like")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the indexes per channel, each column scaled to 0-1 (darker = more fetal-like), the raw values
# written in the cells; the vote is the mean position of the channel over the six rankings (1 = best). What
# to look for: the thoracic channels sink to the bottom on most columns, as on the reference; within the
# abdominal channels the columns disagree, because each index measures a different property: the band energy
# and the power deviation see where the energy lies, the HR deviation and the RR irregularity only whether the
# dominant peaks have a fetal rhythm, and the periodic noise index looks for an interference that is not in
# this record, so it barely separates the channels. A4 is the clearest disagreement: its fetal beat SNR is as
# good as A5's, but its dominant peaks do not have a regular fetal rhythm (large HR deviation and RR
# irregularity), so the vote puts it near the bottom.*
#
# ## The best and the worst channel
# About three fetal beats of the best and the worst residual channel by the consensus, on the same amplitude
# scale, with the fetal R-peaks (green circles).
# %%
best, worst = consensus[0], consensus[-1]
t0 = t[f_idx[2]] - 0.15  # from 0.15 s before the third fetal beat ...
zoom = (t >= t0) & (t < t0 + 1.2)  # ... for 1.2 s: about three fetal beats
lim = 1.1 * np.abs(x_res[[best, worst]][:, zoom]).max()
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), sharey=True)
for a, c in zip(ax, (best, worst)):
    a.plot(t[zoom], x_res[c, zoom], color=C_ABD if c < 5 else C_THOR, lw=1.2)
    in_zoom = f_idx[zoom[f_idx]]
    a.plot(t[in_zoom], x_res[c, in_zoom], "o", color=C_FETAL, ms=8, mfc="none", mew=1.5, label="fetal R-peaks")
    a.set_ylim(-lim, lim)
    a.set_xlabel("time (s)")
    a.set_title(f"{'Best' if c == best else 'Worst'}: {names[c]}, fetal beat SNR {snr_db[c]:.1f} dB")
ax[0].set_ylabel("after maternal cancellation (record units)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: about three fetal beats of the best and the worst channel by the consensus, on the same scale. What
# to look for: on the best channel each fetal R-peak is a clear QRS complex standing out of the residual
# noise; on the worst, nothing stands out at the fetal R-peaks.*
#
# ## The indexes against the reference
# Each panel draws one index against the fetal beat SNR, one dot per channel, with the Spearman rank
# correlation (rho) of its goodness with the SNR: rho = 1 when the index ranks the channels exactly as the
# reference does, -1 when it ranks them in the reverse order. The rank correlation is computed here (Pearson
# correlation of the ranks, ties given their mean rank), the same way in both languages.
# %%


def mean_ranks(v):
    """Ranks 1..n of v (smallest first), ties given their mean rank."""
    return np.array([np.sum(v < a) + (np.sum(v == a) + 1) / 2 for a in v])


def spearman(u, v):
    """Spearman rank correlation of u and v."""
    ru, rv = mean_ranks(u) - (u.size + 1) / 2, mean_ranks(v) - (v.size + 1) / 2
    return float(np.sum(ru * rv) / np.sqrt(np.sum(ru ** 2) * np.sum(rv ** 2)))


rho = [spearman(g, snr_db) for g in goodness]
vote_per_channel = np.zeros(n_ch)
vote_per_channel[consensus] = vote
rho_vote = spearman(-vote_per_channel, snr_db)  # a smaller mean position is better
print("Spearman rho with the fetal beat SNR:",
      "; ".join(f"{lab.split(' (')[0]} {r:+.2f}" for lab, r in zip(labels, rho)) + f"; consensus {rho_vote:+.2f}")
fig, ax = plt.subplots(2, 3, figsize=(14, 8), sharex=True)
for a, lab, v, r in zip(ax.ravel(), labels, values, rho):
    for c in range(n_ch):
        a.plot(snr_db[c], v[c], "o", color=C_ABD if c < 5 else C_THOR, ms=7)
        a.annotate(names[c], (snr_db[c], v[c]), textcoords="offset points", xytext=(5, 4 if c % 2 == 0 else -12),
                   fontsize=9)  # labels alternately above and below, so that close dots stay readable
    a.set_title(f"{lab}: rho = {r:+.2f}", fontsize=10)
for a in ax[1]:
    a.set_xlabel("fetal beat SNR (dB)")
fig.suptitle(f"Each index against the reference (blue: abdominal, grey: thoracic); consensus rho = {rho_vote:+.2f}")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: one dot per channel, the index against the fetal beat SNR; rho is the rank correlation of the
# index's goodness with the SNR. What to look for: the indexes that separate the thoracic channels (left) from
# the abdominal ones (right) have a large rho; the periodic noise index, which looks for something else, has
# the smallest (0: it ranks these channels at random). The consensus (rho +0.79) is not the best single index
# (the envelope periodicity, +0.90) but is close to it, and far safer than trusting an index that happens not
# to suit the record: here the periodic noise index pulls the vote down.*
