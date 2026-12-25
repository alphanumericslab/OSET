r"""EOG cancellation followed by ERP extraction (robust weighted averaging), before vs after.

Eye blinks and movements produce the electro-oculogram (EOG), a large, slow artifact of the frontal
EEG channels that can mask event-related potentials (ERPs). This example chains two OSET methods:

1. EOG cancellation by iterative nonstationary component analysis (`eog_canceller_nsca`, Sameni
   and Gouy-Pailler, 2014): the periods of high EOG power are detected on a reference channel; a
   generalized eigenvalue decomposition finds the linear combinations of the channels whose energy
   is concentrated in these periods (the ocular subspace); these components are denoised by
   wavelet shrinkage and the EEG is reconstructed;
2. ERP extraction by robust weighted averaging (`erp_extractor_rwa`, Leski, 2002): the trials are
   averaged with weights inversely proportional to their residual variance, which reduces the
   influence of the noisy trials.

The ERPs of the target and non-target stimuli of a P300 experiment are compared before and after
the EOG cancellation.

What to look for: the blinks are removed from the frontal channels while the faster EEG activity is
kept; the cancellation also removes slow activity shared with the ocular subspace, on all
channels, which changes the slow trends of the ERPs. Try `f_line` = 60 for a recording made in the
Americas, or the 'top-few-gevd' reference adaptation of `example_eog_removal`.

Python twin of matlab/examples/eeg/example_eog_cancel_erp_ext_rwa.m.

References:
R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm for removing
electroencephalogram ocular artifacts," Journal of Neuroscience Methods, 225:97-105, 2014,
doi:10.1016/j.jneumeth.2014.01.024.
R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace decomposition,"
IEEE Transactions on Signal Processing, 58(4):2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
J. M. Leski, "Robust weighted averaging," IEEE Transactions on Biomedical Engineering,
49(8):796-804, 2002, doi:10.1109/TBME.2002.800757.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _erp_data import FS, erp_sample

from oset._compat import pwelch
from oset.eeg.artifacts import eog_canceller_nsca
from oset.eeg.erp import erp_extractor_rwa
from oset.generic.filters import lp_filter_zero_phase, lp_filter_zero_phase_2nd, notch_filter_iir
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and preprocessing
# The first 110 s of a P300 recording (16 EEG channels, 512 Hz) with the target and non-target
# stimuli (the large electrode artifact at 137 s of the record is left out: it would dominate the
# EOG detection). The record has no EOG channel: the first EEG channel, the one with the largest
# blinks, serves as the EOG reference. The amplitude units of the record are not documented (its
# background EEG is of the order of $30 \cdot 10^{-6}$, the magnitude of an EEG stored in volts); the
# amplitudes are plotted in $10^{-6}$ record units.
#
# Three zero-phase filters (no latency shift) prepare the data:
#
# * a highpass at 0.1 Hz (the lowpass baseline at `f_highpass` subtracted): the electrode drifts
#   would otherwise dominate the covariance matrices of the EOG cancellation;
# * a notch at the power-line frequency `f_line` (50 Hz in Europe, Asia, Africa and Oceania, 60 Hz
#   in the Americas); this record has a 50 Hz line, 8 to 30 dB above the neighbouring frequencies
#   in every channel, and nothing at 60 Hz;
# * a lowpass at `f_lowpass` = 30 Hz (a fourth-order zero-phase Butterworth,
#   `lp_filter_zero_phase_2nd`): the ERP components have their energy below about 20 Hz, and
#   the cut removes the muscle activity and what remains of the line.
# %%
fs = FS
x_raw, target_indexes, nontarget_indexes = erp_sample(110)
f_highpass = 0.1  # highpass cutoff (Hz)
f_line = 50.0     # power-line frequency (Hz): 50 Hz (Europe, Asia, Africa, Oceania) or 60 Hz (Americas)
q_notch = 30.0    # quality factor of the notch: -3 dB bandwidth f_line / q_notch = 1.7 Hz
f_lowpass = 30.0  # ERP lowpass cutoff (Hz)
x_raw = x_raw - x_raw.mean(axis=1, keepdims=True)
x = x_raw - lp_filter_zero_phase(x_raw, f_highpass / fs)
x = notch_filter_iir(x, fs, f_line, q_notch)
x = lp_filter_zero_phase_2nd(x, f_lowpass / fs)
eog = x[0]   # first EEG channel as EOG reference
scale = 1e6  # amplitudes plotted in 1e-6 record units

# %% [markdown]
# ## Spectrum before and after the preprocessing
# Welch power spectral density of the first channel (2-s Hamming windows, 50% overlap): the 50 Hz
# line is removed and the spectrum falls above the 30 Hz lowpass; the EEG band (below 30 Hz) is
# unchanged, apart from the drift below 0.1 Hz.
# %%
wlen = int(mround(2.0 * fs))
P0, f = pwelch(x_raw[0], wlen, wlen // 2, wlen, fs)
P1, _ = pwelch(x[0], wlen, wlen // 2, wlen, fs)
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(f, 10 * np.log10(P0), color="0.5", label="raw (mean removed)")
ax.plot(f, 10 * np.log10(P1), "k", label="preprocessed")
ax.axvline(f_line, color="r", linestyle="--", label=f"power line ({f_line:g} Hz)")
ax.axvline(f_lowpass, color="b", linestyle=":", label=f"lowpass cutoff ({f_lowpass:g} Hz)")
ax.set_xlim(0, 100)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (dB re 1 record unit$^2$/Hz)")
ax.set_title("Channel 1 spectrum before and after the preprocessing")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)

# %% [markdown]
# ## EOG cancellation
# Three NSCA iterations. The EOG power envelope is the moving RMS of the reference over $w$ = 0.3 s
# (the duration of a blink); the active (EOG) epochs are where it exceeds its 75th percentile; the
# number of ocular components of each iteration is estimated from the eigenvalues of the EEG in
# the active epochs ('opt'), and these components are shrunk by wavelet denoising (Stein's unbiased
# risk estimate, soft thresholding, 5 levels of a symlet-5 decomposition). The reference is kept
# across iterations ('no'). `Delta`, the fraction of the EEG energy in the active epochs, decreases
# as the EOG is removed.
# %%
w_env = 0.3      # EOG power envelope window (s)
num_itr = 3      # number of iterations
th_prctile = 75  # active epochs: envelope above its 75th percentile
shrinkage = {"TPTR": "heursure", "SORH": "s", "SCAL": "mln", "NUM": 5, "WNAME": "sym5"}
x_post, Delta, delta = eog_canceller_nsca(x, eog, fs, w_env, num_itr, "envelope-prctile", th_prctile, "opt",
                                          "wden", shrinkage, "no", 0)
ratio = x_post[[0, 1, 15]].var(axis=1) / x[[0, 1, 15]].var(axis=1)
print("Delta per iteration: [" + " ".join(f"{v:.3f}" for v in Delta) + "]")
print("variance after / before, channels 1, 2 and 16: [" + " ".join(f"{v:.3f}" for v in ratio) + "]")

# %% [markdown]
# ## A blink before and after the cancellation
# Three seconds around the largest blink of the reference, on the two frontal channels and on the
# last channel: the blink is removed from channels 1 and 2 and the faster EEG activity is kept; on
# channel 16 the slow waves that the ocular components also carry are reduced.
# %%
t = np.arange(x.shape[1]) / fs
k_blink = int(np.argmax(eog))
I = (t >= t[k_blink] - 1.5) & (t < t[k_blink] + 1.5)
fig, ax = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True, layout="constrained")
for a, c in zip(ax, (0, 1, 15)):
    a.plot(t[I], scale * x[c, I], color="0.6", linewidth=1.5, label="before")
    a.plot(t[I], scale * x_post[c, I], "k", linewidth=1, label="after EOG cancellation")
    a.set_ylabel(f"Ch. {c + 1} ($10^{{-6}}$ r.u.)")
    a.grid(True)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[0].set_title(f"The largest blink of the reference ({t[k_blink]:.1f} s)")
ax[-1].set_xlabel("Time (s)")

# %% [markdown]
# ## ERPs before and after the cancellation
# Trials from 200 ms before to 800 ms after each stimulus, offset-aligned on their 200 ms
# pre-stimulus part (the data are already highpass filtered, hence no baseline filter here). The RWA
# of the targets (red) and non-targets (blue), before (thin) and after (thick) the EOG
# cancellation, on the two frontal channels and two other channels; shaded: the P300 window. The
# ERPs of all channels change, mainly in their slow trends (e.g. the late drift of channel 8): the slow
# activity of the ocular subspace is removed with the blinks. Whether it is ocular or cerebral cannot
# be decided from this record alone, which is a reason to inspect what a cancellation removes.
# %%
pre = int(mround(0.2 * fs))       # pre-stimulus part of the trials (samples)
erp_wlen = int(mround(1.0 * fs))  # trial length: -200 ms to +800 ms
params = {"verbose": False, "plot_results": False, "baseline_filter": "NONE",
          "erp_vertical_offset_alignment": "ZERO-MEAN-FRACTION", "erp_vertical_offset_fraction": pre / erp_wlen}
res = {(tag, kind): erp_extractor_rwa(sig, fs, idx - pre, erp_wlen, params)
       for tag, sig in (("raw", x), ("eog_rem", x_post))
       for kind, idx in (("target", target_indexes), ("nontarget", nontarget_indexes))}
tt = 1000 * (np.arange(erp_wlen) - pre) / fs  # time relative to the stimulus (ms)
p300_win = (250.0, 500.0)                      # P300 window (ms)
fig, ax = plt.subplots(2, 2, figsize=(14, 7), sharex=True, layout="constrained")
for a, c in zip(ax.ravel(), (0, 1, 7, 15)):
    a.axvspan(*p300_win, color="0.9", zorder=0)
    for kind, col in (("target", "r"), ("nontarget", "b")):
        a.plot(tt, scale * res[("raw", kind)][0][c], col, linewidth=0.8, alpha=0.6, label=f"{kind}, before")
        a.plot(tt, scale * res[("eog_rem", kind)][0][c], col, linewidth=2, label=f"{kind}, after")
    a.set_title(f"Channel {c + 1}")
    a.grid(True)
for a in ax[1]:
    a.set_xlabel("Time after the stimulus (ms)")
for a in ax[:, 0]:
    a.set_ylabel("RWA ($10^{-6}$ record units)")
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside right upper")
fig.suptitle("RWA ERPs before (thin) and after (thick) the EOG cancellation")

# %% [markdown]
# ## Mean, RWMD and RWA after the cancellation
# The three estimators side by side on channel 2 (31 target and 159 non-target trials). The first
# 110 s hold no large artifact, so the trials are about equally noisy and the three estimators nearly
# coincide: the robust averages matter when a few trials are much noisier than the others (see
# `example_erp_extractor_rwa`, where one artifact trial ruins the mean).
# %%
ch = 1
fig, ax = plt.subplots(1, 3, figsize=(14, 4), sharey=True, layout="constrained")
for a, (k, name) in zip(ax, ((1, "mean"), (2, "RWMD"), (0, "RWA"))):
    a.axvspan(*p300_win, color="0.9", zorder=0)
    a.plot(tt, scale * res[("eog_rem", "target")][k][ch], "r", linewidth=2, label="target")
    a.plot(tt, scale * res[("eog_rem", "nontarget")][k][ch], "b", linewidth=2, label="non-target")
    a.set_title(f"{name}, channel {ch + 1}")
    a.set_xlabel("Time after the stimulus (ms)")
    a.grid(True)
ax[0].set_ylabel("$10^{-6}$ record units")
fig.legend(*ax[0].get_legend_handles_labels(), loc="outside right upper")

# %% [markdown]
# ## Running integral of the grand-average ERP
# The cumulative sum over time (times the sampling period: a running integral, in $10^{-6}$ record
# units x ms) of the ERP averaged over all trials and channels, after the EOG cancellation. Where
# the ERP is near zero the curve is flat; a sustained deflection gives a slope. The target and
# non-target curves separate after about 250 ms: the integral accumulates the P300 difference and
# shows it more clearly than the noisy averages.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
for kind, col, lbl in (("target", "r", "targets"), ("nontarget", "b", "non-targets")):
    stacked = res[("eog_rem", kind)][5]
    ax.plot(tt, scale * np.cumsum(stacked.mean(axis=(0, 1))) * 1000 / fs, color=col, label=lbl)
ax.axvspan(*p300_win, color="0.9", zorder=0)
ax.set_xlabel("Time after the stimulus (ms)")
ax.set_ylabel("$10^{-6}$ record units x ms")
ax.set_title("Running integral of the grand-average ERP (all channels and trials)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
plt.show()
