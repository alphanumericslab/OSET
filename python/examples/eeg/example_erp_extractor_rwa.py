r"""Event-related potentials of target and non-target trials by robust weighted averaging.

Event-related potentials (ERPs) are the small, stimulus-locked responses of the brain (a few
microvolts), buried in the ongoing EEG (tens of microvolts). They are estimated by synchronous
averaging: the EEG is cut into trials that start at each stimulus, and the trials are averaged, so
that the activity that is not locked to the stimuli averages out. The plain mean gives the same
weight to every trial and is optimal only when all trials are equally noisy. In practice a few
trials carry movement, blink or electrode artifacts, and one such trial can dominate the mean.
`erp_extractor_rwa` returns several estimates of each channel's ERP:

* the mean and the median of the trials;
* the robust weighted average (RWA) of Leski (2002): each trial $x_k(t)$ gets the weight
  $w_k \propto 1/\sigma_k^2$, where $\sigma_k^2$ is the variance over time of its residual around
  the mean of the trials, so the noisy trials count less;
* the robust weighted median (RWMD): the same weighting with the residuals taken around the median
  of the trials, which an outlying trial cannot pull.

This example applies them to a P300 recording (an oddball experiment: rare target stimuli among
frequent non-target ones). The P300 is a positive wave about 250 to 500 ms after a target
stimulus, absent (or much smaller) after the non-targets.

What to look for: one trial of very large amplitude ruins the mean of the target trials, while
the RWA and the RWMD, which give it a negligible weight, show the ERPs; the target-minus-non-target
difference in the P300 window is positive on some channels and negative on others (its sign depends
on the electrode position relative to the reference, which are not documented for this record). Try the first 110 s only (fewer
trials, no large artifact), or a lower `f_lowpass`.

Python twin of matlab/examples/eeg/example_erp_extractor_rwa.m.

Reference: J. M. Leski, "Robust weighted averaging," IEEE Transactions on Biomedical Engineering,
49(8):796-804, 2002, doi:10.1109/TBME.2002.800757.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _erp_data import FS, erp_sample

from oset._compat import prctile, var
from oset.eeg.erp import erp_extractor_rwa
from oset.generic.filters import lp_filter_zero_phase_2nd, notch_filter_iir
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and preprocessing
# The whole P300 recording (16 EEG channels, 512 Hz, 262 s) with the sample indexes of the 80 target
# and 400 non-target stimuli. The amplitude units of the record are not documented: its background
# EEG is of the order of $30 \cdot 10^{-6}$ and its ERPs of a few $10^{-6}$ (the magnitudes of an
# EEG stored in volts), so the amplitudes are plotted in $10^{-6}$ record units.
#
# Two filters prepare the data, both zero phase so that the ERP latencies are not shifted:
#
# * a notch at the power-line frequency `f_line` (50 Hz in Europe, Asia, Africa and Oceania, 60 Hz
#   in the Americas); this record has a 50 Hz line and nothing at 60 Hz;
# * a lowpass at `f_lowpass` = 30 Hz (a fourth-order zero-phase Butterworth,
#   `lp_filter_zero_phase_2nd`): the ERP components have their energy below about 20 Hz, and
#   the cut removes the muscle activity and what remains of the line.
#
# The baseline (drift) is removed by `erp_extractor_rwa` (a 0.1 Hz highpass, the usual ERP highpass,
# which keeps the slow P300 wave).
# %%
fs = FS
x, target_indexes, nontarget_indexes = erp_sample()
f_line = 50.0     # power-line frequency (Hz): 50 Hz (Europe, Asia, Africa, Oceania) or 60 Hz (Americas)
q_notch = 30.0    # quality factor of the notch: -3 dB bandwidth f_line / q_notch = 1.7 Hz
f_lowpass = 30.0  # ERP lowpass cutoff (Hz)
x = x - x.mean(axis=1, keepdims=True)
x = notch_filter_iir(x, fs, f_line, q_notch)
x = lp_filter_zero_phase_2nd(x, f_lowpass / fs)
scale = 1e6  # amplitudes plotted in 1e-6 record units

# %% [markdown]
# ## The input of the extractor
# Four seconds of one channel with the stimulus times: the stimuli come every 0.2 to 0.9 s, so the
# trials overlap and the response to one stimulus runs into the next trials. Only the averaging over
# many trials separates the response to the targets from that to the non-targets.
# %%
t = np.arange(x.shape[1]) / fs
ch_view = 0                # channel of the excerpt
t0, t1 = 20.0, 24.0        # excerpt (s)
I = (t >= t0) & (t < t1)
fig, ax = plt.subplots(figsize=(14, 3.5), layout="constrained")
ax.plot(t[I], scale * (x[ch_view, I] - x[ch_view, I].mean()), "k", linewidth=0.8, label=f"EEG channel {ch_view + 1}")
for idx, c, lbl in ((target_indexes, "r", "target stimulus"), (nontarget_indexes, "b", "non-target stimulus")):
    s = t[idx][(t[idx] >= t0) & (t[idx] < t1)]
    for k, ts in enumerate(s):
        ax.axvline(ts, color=c, linewidth=1.5, label=lbl if k == 0 else None)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Amplitude ($10^{-6}$ record units)")
ax.set_title(f"Preprocessed EEG, excerpt mean removed (notch {f_line:g} Hz, lowpass {f_lowpass:g} Hz) and the stimuli")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)

# %% [markdown]
# ## ERP extraction
# Each trial runs from 200 ms before to 800 ms after its stimulus (the trigger indexes are moved
# 200 ms earlier), and the mean of its 200 ms pre-stimulus part is subtracted (offset alignment on
# the first `pre / erp_wlen` = 20% of the window): the usual pre-stimulus baseline correction. The
# P300 amplitude of a channel is the mean of its RWA difference wave (target minus non-target) over
# 250-500 ms; the channel of largest positive P300 is used below.
# %%
pre = int(mround(0.2 * fs))       # pre-stimulus part of the trials (samples)
erp_wlen = int(mround(1.0 * fs))  # trial length: -200 ms to +800 ms
params = {"verbose": False, "plot_results": False, "baseline_filter": "SINGLE-ORDER-IIR", "hp_cuttoff": 0.1,
          "enhancer_filter": False, "enhancer_nsca": False,
          "erp_vertical_offset_alignment": "ZERO-MEAN-FRACTION", "erp_vertical_offset_fraction": pre / erp_wlen}
rwa_t, mean_t, rwmd_t, median_t, var_t, stacked_t = erp_extractor_rwa(x, fs, target_indexes - pre, erp_wlen, params)
rwa_n, mean_n, rwmd_n, median_n, var_n, stacked_n = erp_extractor_rwa(x, fs, nontarget_indexes - pre, erp_wlen, params)
tt = 1000 * (np.arange(erp_wlen) - pre) / fs  # time relative to the stimulus (ms)
p300_win = (250.0, 500.0)                      # P300 window (ms)
J = (tt >= p300_win[0]) & (tt <= p300_win[1])
p300 = (rwa_t - rwa_n)[:, J].mean(axis=1)      # P300 amplitude per channel (RWA, target - non-target)
order = np.argsort(-p300, kind="stable")       # from the largest positive to the largest negative P300
ch = int(order[0])                             # the channel of largest positive P300
print(f"{stacked_t.shape[1]} target and {stacked_n.shape[1]} non-target trials; P300 from "
      f"{p300.min() * scale:.1f} (channel {order[-1] + 1}) to {p300.max() * scale:.1f} (channel {ch + 1}) 1e-6 record units")

# %% [markdown]
# ## Single trials and their averages
# The RWA weight of trial $k$ is $w_k = (1/\sigma_k^2) / \sum_j (1/\sigma_j^2)$, with $\sigma_k^2$ the
# variance of the trial's residual around the mean of the trials (computed here from the stacked
# trials, as `robust_weighted_average` does). The image shows the target trials of the channel of
# largest P300, sorted by weight (largest weight at the top; colour scale clipped at the 95th
# percentile of the amplitudes, so that the artifact trial saturates), and below it the three averages.
# %%
X = stacked_t[ch]                                 # trials x samples
s2 = var(X - X.mean(axis=0), axis=1)              # residual variance of each trial
w = (1 / s2) / np.sum(1 / s2)                     # RWA weights (sum to 1)
peak = np.abs(X).max(axis=1)                      # peak amplitude of each trial
k_art = int(np.argmax(peak))                      # trial of largest amplitude
print(f"trial {k_art + 1} (stimulus at {t[target_indexes[k_art]]:.1f} s): peak {peak[k_art] * scale:.0f}, "
      f"median trial peak {np.median(peak) * scale:.0f} (1e-6 record units); "
      f"RWA weight {w[k_art]:.1e} (uniform weight 1/K = {1 / len(w):.1e})")
srt = np.argsort(-w, kind="stable")
clim = prctile(np.abs(X).ravel(), 95) * scale
fig, ax = plt.subplots(2, 1, figsize=(14, 8), sharex=True, gridspec_kw={"height_ratios": [1.4, 1]},
                       layout="constrained")
im = ax[0].imshow(scale * X[srt], aspect="auto", cmap="RdBu_r", vmin=-clim, vmax=clim,
                  extent=[tt[0], tt[-1], len(w) + 0.5, 0.5])
fig.colorbar(im, ax=ax[0], label="$10^{-6}$ record units")
ax[0].set_ylabel("Trial (sorted by RWA weight)")
ax[0].set_title(f"Target trials of channel {ch + 1}")
ylim = 4 * np.abs(scale * rwa_t[ch]).max()
for v, style, lbl in ((mean_t, "k:", "mean"), (rwmd_t, "g", "RWMD"), (rwa_t, "r--", "RWA")):
    ax[1].plot(tt, scale * v[ch], style, linewidth=2, label=lbl)
ax[1].axvspan(*p300_win, color="0.9", zorder=0, label="P300 window")
ax[1].set_ylim(-ylim, ylim)
ax[1].set_xlabel("Time after the stimulus (ms)")
ax[1].set_ylabel("$10^{-6}$ record units")
ax[1].set_title("Averages of the target trials (the mean follows the artifact trial)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].grid(True)

# %% [markdown]
# ## Which trials are down-weighted
# The weight of each target trial against its peak amplitude: the weights fall as the inverse of the
# trial power, so the trials with artifacts get weights far below the uniform weight $1/K$ of the
# mean.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.loglog(scale * peak, w, "ko", markerfacecolor="none", label="target trials")
ax.axhline(1 / len(w), color="b", linestyle="--", label="uniform weight 1/K (mean)")
ax.loglog(scale * peak[k_art], w[k_art], "r*", markersize=14, label=f"trial {k_art + 1}")
ax.set_xlabel("Peak amplitude of the trial ($10^{-6}$ record units)")
ax.set_ylabel("RWA weight")
ax.set_title(f"RWA weights of the target trials, channel {ch + 1}")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True, which="both")

# %% [markdown]
# ## Target and non-target ERPs
# The RWA and the RWMD of the targets (red) and of the non-targets (blue) on the two channels of
# largest positive and the two of largest negative P300 (the electrode positions of the record are
# not documented). The two robust estimates are close (they part where a few trials differ from the
# others); in the shaded P300 window the target ERP rises above the non-target ERP on the first two
# channels and falls below it on the last two.
# %%
fig, ax = plt.subplots(2, 2, figsize=(14, 7), sharex=True, sharey=True, layout="constrained")
for a, c in zip(ax.ravel(), np.r_[order[:2], order[-2:]]):
    a.axvspan(*p300_win, color="0.9", zorder=0)
    a.plot(tt, scale * rwa_t[c], "r", linewidth=2, label="target, RWA")
    a.plot(tt, scale * rwmd_t[c], "r--", linewidth=1.2, label="target, RWMD")
    a.plot(tt, scale * rwa_n[c], "b", linewidth=2, label="non-target, RWA")
    a.plot(tt, scale * rwmd_n[c], "b--", linewidth=1.2, label="non-target, RWMD")
    a.set_title(f"Channel {c + 1}")
    a.grid(True)
for a in ax[1]:
    a.set_xlabel("Time after the stimulus (ms)")
for a in ax[:, 0]:
    a.set_ylabel("$10^{-6}$ record units")
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside right upper")
fig.suptitle("Robust ERPs of the target and non-target stimuli (shaded: P300 window)")

# %% [markdown]
# ## P300 amplitude per channel
# The mean of the RWA difference wave (target minus non-target) over the P300 window, per channel:
# how the response to the targets is distributed over the electrodes.
# %%
fig, ax = plt.subplots(figsize=(14, 3.8), layout="constrained")
ax.bar(np.arange(1, len(p300) + 1), scale * p300, color="0.4")
ax.set_xticks(np.arange(1, len(p300) + 1))
ax.set_xlabel("Channel")
ax.set_ylabel("$10^{-6}$ record units")
ax.set_title(f"P300 amplitude: RWA target minus non-target, mean over {p300_win[0]:g}-{p300_win[1]:g} ms")
ax.grid(True, axis="y")
plt.show()
