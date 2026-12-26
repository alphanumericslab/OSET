"""Ranking of the independent components of a fetal ECG recording by six signal quality indexes and by
their vote, segment by segment.

Fetal ECG extraction from abdominal recordings usually starts with a blind source separation
(here ICA with JADE), followed by the selection of the components that contain the fetal ECG. This
selection can be automated with signal quality indexes that rank the components by how ECG-like
they are:

* pseudo-periodicity and periodicity (`sqi_rank_pseudo_periodicity`, `sqi_rank_periodicity`): how
  regularly the beats repeat, using the R-peaks detected in each component;
* R-peak amplitude (`sqi_rank_rpeak_amplitude`);
* non-Gaussianity (`sqi_rank_non_gaussianity`);
* spectral energy in the ECG band (`sqi_rank_spectral_energy`);
* power variability (`sqi_rank_power_variability`).

The rankings of the six indexes are then combined by a vote (`sqi_rank_voting`). The procedure is
repeated in 10-s segments, because the components and their order change from segment to segment.

What to look for: the indexes do not always agree; the vote gives a consensus ranking. The
component numbers are those of the ICA of each segment (the order of the components may change
from segment to segment); the vote should rank the fetal ECG component first, as in the last
segment. The checks below show that the ranking is meaningful: the components of the last segment
in the order of the vote, the top- and bottom-ranked ones on the same scale, the beat SNR (an
independent quality measure) against the vote rank, the ranks across the 10 segments, and the rank
drop of the best component when noise is added to it. Try a different
average R-peak rate (`average_peak_det_rate`), which is used by the peak detector of the
periodicity indexes.

Python twin of matlab/examples/sqi/example_sqi_channel_ranking.m (the rankings are given as 1-based
channel numbers, as in MATLAB).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r
from oset.ecg import peak_det_local_search
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.noise import biosignal_noise_gen
from oset.sqi import (
    sqi_beat_snr,
    sqi_rank_non_gaussianity,
    sqi_rank_periodicity,
    sqi_rank_power_variability,
    sqi_rank_pseudo_periodicity,
    sqi_rank_rpeak_amplitude,
    sqi_rank_spectral_energy,
    sqi_rank_voting,
)

# %% [markdown]
# ## Data
# Four fetal ECG channels extracted from record ecgca771 of the PhysioNet Non-Invasive Fetal ECG
# Database (SNR 10 dB), 100 s at 1 kHz, processed in 10-s segments.
# %%
rec = load_sample("fetal_ecg_0024")
fECGdata, fs = rec["data"], rec["fs"]
CH = fECGdata.shape[0]
segLen = int(10 * fs)
noSegLen = fECGdata.shape[1] // segLen
average_peak_det_rate = 2.5  # average fetal R-peak rate (Hz)
winLen = 120  # window length of the power variability index

# %% [markdown]
# ## ICA and ranking of the components, segment by segment
# In each segment, JADE separates the channels; the components are centered and divided by their
# variance (as in the legacy example), their R-peaks are detected with `peak_det_local_search` (at
# an average rate of 2.5 Hz, the fetal heart rate), and the six indexes rank them. The rankings are
# component numbers (1-based), best first.
# %%
rankings = np.zeros((6, CH, noSegLen))
voted = np.zeros((noSegLen, CH))
comps = []  # the components of every segment, kept for the checks below
for seg in range(noSegLen):
    x = fECGdata[:, seg * segLen:(seg + 1) * segLen]
    JADEcomp = jade_r(x, CH) @ x
    JADEcomp = JADEcomp - JADEcomp.mean(axis=1, keepdims=True)
    JADEcomp = JADEcomp / np.var(JADEcomp, axis=1, ddof=1).reshape(-1, 1)
    peaks = [peak_det_local_search(c, average_peak_det_rate / fs, 0)[0] for c in JADEcomp]
    comps.append(JADEcomp)
    ind = [sqi_rank_pseudo_periodicity(JADEcomp, peaks)[1], sqi_rank_rpeak_amplitude(JADEcomp, peaks)[1],
           sqi_rank_non_gaussianity(JADEcomp)[1], sqi_rank_spectral_energy(JADEcomp, fs)[1],
           sqi_rank_power_variability(JADEcomp, winLen)[1], sqi_rank_periodicity(JADEcomp, peaks)[1]]
    rankings[:, :, seg] = np.vstack([np.ravel(i) for i in ind]) + 1  # 1-based channel numbers
    voted[seg] = np.ravel(sqi_rank_voting(rankings[:, :, seg] - 1)[0]) + 1
    print(f"Segment {seg + 1}: SQI rankings\n{rankings[:, :, seg].astype(int)}\nVoted ranking: {voted[seg].astype(int)}")

# %% [markdown]
# ## Results
# The printed rankings (the six indexes and the vote) are the same in MATLAB and Python.
# %%
# the rankings compared across languages by the example parity check, without the spectral energy index (it
# was left out when it depended on a filter design that differed between the languages; since v5.1.0 it is
# computed from the DFT and agrees too, and it enters the parity check through the vote)
rankings_no_spectral = rankings[[0, 1, 2, 4, 5]]
t = np.arange(segLen) / fs
vote_rank = np.zeros((noSegLen, CH), dtype=int)  # vote rank (1: best) of every component of every segment
for seg in range(noSegLen):
    vote_rank[seg, voted[seg].astype(int) - 1] = np.arange(1, CH + 1)

# %% [markdown]
# ### An independent quality measure: the beat SNR
# The beat SNR (`sqi_beat_snr`, dB) of every component, from its R-peaks detected with
# `peak_det_likelihood` (a different detector from the `peak_det_local_search` of the ranking) and
# beats from 100 ms before to 200 ms after the R-peak (the fetal RR interval is about 400 ms). It
# is not one of the ranking indexes.
# %%
beat_snr = np.zeros((noSegLen, CH))
for seg in range(noSegLen):
    for c in range(CH):
        pk = np.flatnonzero(np.ravel(peak_det_likelihood(comps[seg][c], fs)[0]))
        beat_snr[seg, c] = np.ravel(sqi_beat_snr(comps[seg][c], pk, fs, pre_ms=100, post_ms=200)[0])[0]
rk = lambda v: np.array([np.sum(v < u) + (np.sum(v == u) + 1) / 2 for u in v])  # average ranks (ties shared)
rho = np.corrcoef(rk(vote_rank.ravel()), rk(-beat_snr.ravel()))[0, 1]  # Spearman correlation
print(f"Spearman correlation between the vote rank and the beat SNR rank (1: highest SNR), all segments: "
      f"{rho:.2f}")
print("beat SNR of the vote-first component per segment (dB):", " ".join(
    f"{beat_snr[s_, int(voted[s_, 0]) - 1]:.1f}" for s_ in range(noSegLen)))

# %% [markdown]
# **Figure 1.** The components of the last segment in the order of the vote (best at the top), over
# 3 s, with their vote rank and beat SNR; the quality falls down the page.
# %%
seg = noSegLen - 1
win = (t >= 2) & (t < 5)
fig, axs = plt.subplots(CH, 1, sharex=True, figsize=(14, 2.4 * CH))
for row, c in enumerate(voted[seg].astype(int) - 1):
    axs[row].plot(t[win], comps[seg][c, win], color="C3" if row == 0 else "C0")
    axs[row].set_ylabel(f"component {c + 1}\n(a.u.)")
    axs[row].set_title(f"vote rank {row + 1}: component {c + 1}, beat SNR {beat_snr[seg, c]:.1f} dB", loc="left",
                       fontsize=10)
    axs[row].grid(True)
axs[-1].set_xlabel("Time (s)")
fig.suptitle(f"Independent components of segment {seg + 1}, best ranked at the top")
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 2.** The top- and the bottom-ranked components of the last segment over the same three
# fetal beats, on the same y-scale.
# %%
top, bot = int(voted[seg, 0]) - 1, int(voted[seg, -1]) - 1
pk_top = np.flatnonzero(np.ravel(peak_det_likelihood(comps[seg][top], fs)[0]))
z0 = pk_top[np.argmax(t[pk_top] >= 2)]
zs = np.arange(z0 - round(0.1 * fs), min(z0 + round(1.2 * fs), segLen))
fig, axs = plt.subplots(2, 1, sharex=True, sharey=True, figsize=(14, 5.5))
for ax, c, name in ((axs[0], top, "top ranked"), (axs[1], bot, "bottom ranked")):
    ax.plot(t[zs], comps[seg][c, zs], color="C3" if c == top else "0.4")
    ax.set_title(f"{name}: component {c + 1} (beat SNR {beat_snr[seg, c]:.1f} dB)", loc="left", fontsize=10)
    ax.set_ylabel("Amplitude (a.u.)")
    ax.grid(True)
axs[-1].set_xlabel("Time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 3.** The beat SNR of every component against its vote rank, all segments (left), and the
# vote rank of every component in every segment, annotated with its beat SNR (right). The ICA
# components are re-estimated in every segment, so their numbers and order change from segment to
# segment; what stays stable is that the vote-first component has the highest beat SNR.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={"width_ratios": [1, 1.3]}, layout="constrained")
jit = (np.arange(noSegLen)[:, None] - noSegLen / 2) * 0.015
axs[0].plot((vote_rank + jit).ravel(), beat_snr.ravel(), "o", color="C0")
axs[0].set_xticks(range(1, CH + 1))
axs[0].set_xlabel("Vote rank (1: best)")
axs[0].set_ylabel("Beat SNR (dB)")
axs[0].set_title(f"Beat SNR against vote rank (Spearman {rho:.2f})")
axs[0].grid(True)
im = axs[1].imshow(vote_rank.T, cmap="viridis_r", aspect="auto", vmin=1, vmax=CH)
for s_ in range(noSegLen):
    for c in range(CH):
        axs[1].text(s_, c, f"{beat_snr[s_, c]:.0f}", ha="center", va="center", fontsize=8,
                     color="k" if vote_rank[s_, c] <= 2 else "w")
axs[1].set_xticks(range(noSegLen), [str(k + 1) for k in range(noSegLen)])
axs[1].set_yticks(range(CH), [str(k + 1) for k in range(CH)])
axs[1].set_xlabel("Segment")
axs[1].set_ylabel("ICA component")
axs[1].set_title("Vote rank per segment (numbers: beat SNR, dB)")
fig.colorbar(im, ax=axs[1], label="Vote rank")
plt.show()

# %% [markdown]
# ### Noise injected into the best component
# Real muscle artifact (NSTDB, `biosignal_noise_gen` mode 2) at 0 dB SNR is added to the top-ranked
# component of the last segment, and the six indexes and the vote are computed again.
# %%
comp_n = comps[seg].copy()
comp_n[top] = comp_n[top] + np.ravel(biosignal_noise_gen(2, np.var(comp_n[top]), 0, segLen, fs, 0))
peaks_n = [peak_det_local_search(c, average_peak_det_rate / fs, 0)[0] for c in comp_n]
ind_n = [sqi_rank_pseudo_periodicity(comp_n, peaks_n)[1], sqi_rank_rpeak_amplitude(comp_n, peaks_n)[1],
         sqi_rank_non_gaussianity(comp_n)[1], sqi_rank_spectral_energy(comp_n, fs)[1],
         sqi_rank_power_variability(comp_n, winLen)[1], sqi_rank_periodicity(comp_n, peaks_n)[1]]
rank_n = np.vstack([np.ravel(i) for i in ind_n]) + 1
voted_n = np.ravel(sqi_rank_voting(rank_n - 1)[0]) + 1
new_rank = int(np.flatnonzero(voted_n == top + 1)[0]) + 1
print(f"component {top + 1}: vote rank 1 before, {new_rank} after the noise; voted ranking {voted_n.astype(int)}")

# %% [markdown]
# **Figure 4.** The top-ranked component before and after the noise (same scale), with its vote rank.
# %%
fig, axs = plt.subplots(2, 1, sharex=True, sharey=True, figsize=(14, 5.5))
axs[0].plot(t[win], comps[seg][top, win], "C3")
axs[0].set_title(f"Component {top + 1}, clean: vote rank 1", loc="left", fontsize=10)
axs[1].plot(t[win], comp_n[top, win], "0.4")
axs[1].set_title(f"Component {top + 1} with muscle artifact at 0 dB: vote rank {new_rank}", loc="left", fontsize=10)
for ax in axs:
    ax.set_ylabel("Amplitude (a.u.)")
    ax.grid(True)
axs[-1].set_xlabel("Time (s)")
fig.tight_layout()
plt.show()
