r"""Basic ERP analysis of a P300 recording: epochs, artefact rejection, averages, difference wave,
P300 peak measures, convergence with the number of trials, and the band power (ERD/ERS) around
the stimulus.

An event-related potential (ERP) is the part of the EEG that is time-locked to a stimulus. It is
much weaker than the ongoing EEG, so it is estimated by averaging many epochs (trials) cut around
the stimuli: the activity that is phase-locked to the stimulus adds up, the rest averages out, and
the residual noise decreases as $1/\sqrt{K}$ for $K$ trials. This example goes through the basic
pipeline on a P300 recording, where target stimuli (rare, attended) are mixed with non-target
stimuli (frequent):

1. preprocessing: a powerline notch and a 0.1-35 Hz band-pass;
2. epoching from -200 to 800 ms around each stimulus, with baseline correction on the
   pre-stimulus 200 ms;
3. rejection of the epochs with an abnormally large peak-to-peak amplitude;
4. the target and non-target averages with their standard error of the mean (SEM), and the
   target minus non-target difference wave, where the P300 (a positive wave about 250-500 ms
   after a target) stands out;
5. the P300 peak amplitude and latency of every channel;
6. the single trials as an image, and the convergence of the average with the number of trials;
7. the band power around the stimulus, which also keeps the activity that is not phase-locked
   (event-related desynchronization and synchronization, ERD/ERS): `trigger_avg_erp` for one band,
   `trigger_avg_tf_erp` for a time-frequency map, and `erp_quantification` for the ERD/ERS areas.

The robust averages of `erp_extractor_rwa` (eeg/example_erp_extractor_rwa) and the spatial filters
of nonstationary component analysis (eeg/example_erp_nsca) improve on the plain average used here.

What to look for: the difference wave is positive in the P300 window on most channels; the SEM
bands show where target and non-target differ beyond the trial-to-trial variability; a single
trial is dominated by the ongoing EEG, and the average of half of the target trials is already well
correlated with the average of all of them. Try a 60 Hz notch on a
recording made in the Americas, a stricter rejection factor, or another channel.

The amplitudes are in the units of the record (eeg_0004: not documented); the 16 channels are
numbered 1 to 16 (the montage is not documented).

References: T. W. Picton et al., "Guidelines for using human event-related potentials to study
cognition: recording standards and publication criteria," Psychophysiology, vol. 37, no. 2,
pp. 127-152, 2000. G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG
synchronization and desynchronization: basic principles," Clinical Neurophysiology, vol. 110,
no. 11, pp. 1842-1857, 1999, doi:10.1016/s1388-2457(99)00141-8. E. Seraj and K. Mahalingam,
"Essential Motor Cortex Signal Processing: an ERP and functional connectivity MATLAB toolbox -
User Guide, Version 1.0," arXiv:1907.02862, 2019.

Python twin of matlab/examples/eeg/example_erp_analysis.m (sample record eeg_0004, 512 Hz).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch, rand
from oset.eeg.erp import erp_quantification, trigger_avg_erp, trigger_avg_tf_erp
from oset.generic.filters import butterworth_filter_zero_phase, notch_filter_iir
from oset.generic.quantization import mround
from oset.generic.random import rng

rng(0)  # the random trial subsets of the convergence section (the same draws as MATLAB)

# %% [markdown]
# ## Data and preprocessing
# 16 EEG channels at 512 Hz and the stimulus channel (33285: target, 33286: non-target). The
# powerline line is removed by a zero-phase IIR notch at `f0` (50 Hz for this European recording; 60
# Hz in the Americas), and the EEG is band-pass filtered between 0.1 Hz (removes the slow drifts but
# keeps the slow P300) and 35 Hz (the ERP band; it also attenuates the muscle activity). The spectra
# of channel 1 before and after show the effect: the 50 Hz line and the power above 35 Hz are
# removed, the ERP band is unchanged.
# %%
rec = load_sample("eeg_0004")
fs = rec["fs"]
raw = rec["data"][:16]
stim = rec["data"][16]
f0 = 50.0            # powerline frequency (Hz): 50 Hz in Europe/Asia, 60 Hz in the Americas
notch_q = 30.0       # notch quality factor: -3 dB width f0 / q = 1.7 Hz
band = [0.1, 35.0]   # ERP band (Hz)
x = notch_filter_iir(raw, fs, f0, q=notch_q, axis=1)
x = butterworth_filter_zero_phase(x, fs, band, btype="bandpass", order=2, axis=1)

nfft = int(2 * fs)   # 2-s Welch segments: 0.5-Hz resolution
fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), layout="constrained")
for sig, lbl in ((raw, "raw"), (x, "notch + 0.1-35 Hz band-pass")):
    P, f = pwelch(sig[0] - sig[0].mean(), nfft, nfft // 2, nfft, fs)
    ax.semilogy(f, P, label=lbl)
ax.axvline(f0, color="r", linestyle=":", label=f"powerline ({f0:g} Hz)")
ax.set_xlim(0, 100)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (record units$^2$/Hz)")
ax.set_title("Channel 1: the notch removes the powerline line, the band-pass the power above 35 Hz")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)

# %% [markdown]
# ## Epochs and baseline correction
# Epochs from -200 to 800 ms around each stimulus; the mean of the 200 ms before the stimulus is
# subtracted from each epoch and channel (baseline correction). In this recording the stimuli come
# every 180 to 830 ms, so the epochs of consecutive stimuli overlap: the pre-stimulus baseline
# contains the end of the response to the previous stimulus, on average the same for the target and
# the non-target epochs.
# %%
pre, post = int(mround(0.2 * fs)), int(mround(0.8 * fs))   # samples before / after the stimulus
t_ms = np.arange(-pre, post) / fs * 1000                     # time re stimulus (ms)


def epochs(code):
    s = np.flatnonzero(stim == code)
    s = s[(s - pre >= 0) & (s + post <= x.shape[1])]
    E = np.stack([x[:, k - pre:k + post] for k in s], axis=2)   # channels x time x epochs
    return E - E[:, :pre].mean(axis=1, keepdims=True)


E_t, E_n = epochs(33285), epochs(33286)

# %% [markdown]
# ## Artefact rejection
# An epoch is rejected when its largest peak-to-peak amplitude over the channels exceeds
# `reject_factor` times the median of this measure over all the epochs: a relative threshold, which
# needs no assumption on the amplitude units. The factor 3 rejects the epochs with blinks or
# movements, which are several times larger than the EEG, and keeps the others.
# %%
reject_factor = 3.0
p2p_t = np.max(E_t.max(axis=1) - E_t.min(axis=1), axis=0)
p2p_n = np.max(E_n.max(axis=1) - E_n.min(axis=1), axis=0)
th = reject_factor * np.median(np.concatenate([p2p_t, p2p_n]))
E_t, E_n = E_t[:, :, p2p_t <= th], E_n[:, :, p2p_n <= th]
n_kept = np.array([E_t.shape[2], E_n.shape[2]])
print(f"targets: {n_kept[0]} of {len(p2p_t)} epochs kept; non-targets: {n_kept[1]} of {len(p2p_n)} kept")

# %% [markdown]
# ## Averages, SEM and the difference wave
# The average of the kept epochs and its standard error, $\mathrm{SEM} = s / \sqrt{K}$ (s: the
# standard deviation over the K epochs). The four channels with the largest mean target minus
# non-target difference in the P300 window (250-500 ms, shaded) are shown, then the difference waves
# of all the channels.
# %%
erp_target, erp_nontarget = E_t.mean(axis=2), E_n.mean(axis=2)
sem_t = E_t.std(axis=2, ddof=1) / np.sqrt(E_t.shape[2])
sem_n = E_n.std(axis=2, ddof=1) / np.sqrt(E_n.shape[2])
diff_wave = erp_target - erp_nontarget
p300_win = [250, 500]   # ms
win = (t_ms >= p300_win[0]) & (t_ms <= p300_win[1])
best = np.argsort(-diff_wave[:, win].mean(axis=1), kind="stable")[:4]   # 0-based channels

fig, ax = plt.subplots(2, 2, figsize=(14, 7), sharex=True, layout="constrained")
for a, ch in zip(ax.ravel(), best):
    for m, s, c, lbl in ((erp_target, sem_t, "r", "target"), (erp_nontarget, sem_n, "b", "non-target")):
        a.fill_between(t_ms, m[ch] - s[ch], m[ch] + s[ch], color=c, alpha=0.2, linewidth=0)
        a.plot(t_ms, m[ch], c, label=f"{lbl} (mean +/- SEM)")
    a.axvspan(*p300_win, color="0.88", zorder=0)
    a.axvline(0, color="k", linewidth=0.8)
    a.set_title(f"Channel {ch + 1}")
    a.set_ylabel("Amplitude (record units)")
    a.grid(True)
for a in ax[1]:
    a.set_xlabel("Time re stimulus (ms)")
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside right upper")
fig.suptitle("Target vs non-target averages: in the P300 window (shaded) they differ beyond the SEM")

fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), layout="constrained")
for ch in range(16):
    if ch in best:
        ax.plot(t_ms, diff_wave[ch], linewidth=1.8, label=f"channel {ch + 1}")
    else:
        ax.plot(t_ms, diff_wave[ch], color="0.65", linewidth=0.8)
ax.axvspan(*p300_win, color="0.88", zorder=0)
ax.axvline(0, color="k", linewidth=0.8)
ax.set_xlabel("Time re stimulus (ms)")
ax.set_ylabel("Target - non-target (record units)")
ax.set_title("Difference waves: all channels (gray) and the four channels above")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)

# %% [markdown]
# ## P300 peak amplitude and latency
# The P300 of each channel: the maximum of the difference wave in the 250-500 ms window and its
# latency.
# %%
iw = np.flatnonzero(win)
k = np.argmax(diff_wave[:, iw], axis=1)
p300_amp = diff_wave[np.arange(16), iw[k]]
p300_lat = t_ms[iw[k]]
print("channel   P300 amplitude (record units)   latency (ms)")
for ch in range(16):
    print(f"{ch + 1:7d}   {p300_amp[ch]:29.3e}   {p300_lat[ch]:12.0f}")

# %% [markdown]
# ## Single trials and convergence
# The target epochs of the channel with the largest P300 as an image (one row per epoch, color
# range +/- 3 standard deviations of the epochs): a single epoch is dominated by the ongoing EEG
# and the P300 is hardly visible in it, which is why the epochs are averaged. Then the correlation
# of the average of K randomly chosen target epochs with the average of all of them, versus K (20
# random subsets per K): it rises steadily with K (about 0.7 for 20 epochs and 0.8 for 40 here), the
# $1/\sqrt{K}$ decrease of the residual EEG.
# %%
ch0 = best[0]
fig, ax = plt.subplots(1, 1, figsize=(14, 5), layout="constrained")
lim = 3 * np.std(E_t[ch0], ddof=1)   # robust color range (a few epochs have large peaks)
# every 4th sample (128 Hz, above twice the 35-Hz band edge): a lighter image, the same content
im = ax.imshow(E_t[ch0][::4].T, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, origin="lower",
               interpolation="nearest", extent=[t_ms[0], t_ms[-1], 0.5, E_t.shape[2] + 0.5])
ax.axvline(0, color="k", linewidth=0.8)
ax.set_xlabel("Time re stimulus (ms)")
ax.set_ylabel("Target epoch")
ax.set_title(f"Channel {ch0 + 1}: single target epochs are dominated by the ongoing EEG")
fig.colorbar(im, ax=ax, label="Amplitude (record units)")

K_all = E_t.shape[2]
K_list = np.array([1, 2, 5, 10, 20, 40, K_all])
n_rep = 20
conv = np.zeros((n_rep, len(K_list)))
ref = erp_target[ch0]
for r in range(n_rep):
    order = np.argsort(rand(1, K_all).ravel(), kind="stable")   # a random permutation of the epochs
    for j, K in enumerate(K_list):
        conv[r, j] = np.corrcoef(E_t[ch0][:, order[:K]].mean(axis=1), ref)[0, 1]
conv_median = np.median(conv, axis=0)
fig, ax = plt.subplots(1, 1, figsize=(10, 4.5), layout="constrained")
ax.semilogx(np.tile(K_list, (n_rep, 1)).ravel(), conv.ravel(), ".", color="0.6", label="random subsets")
ax.semilogx(K_list, conv_median, "ko-", label="median of 20 subsets")
ax.set_xlabel("Number of averaged target epochs K")
ax.set_ylabel("Correlation with the all-epoch average")
ax.set_xticks(K_list)
ax.set_xticklabels([str(v) for v in K_list])
ax.set_title(f"Channel {ch0 + 1}: the average converges as the number of trials grows")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
print("K =", K_list, "\nmedian correlation =", np.round(conv_median, 3))

# %% [markdown]
# ## Band power around the stimulus (ERD/ERS)
# The power of a rhythm around the stimulus keeps the activity that is not phase-locked, which the
# plain average cancels. Twenty 6-s trials of channel 8 (preprocessed above), starting 3 to 3.5 s before a
# target stimulus, are aligned on the stimulus by `trigger_avg_erp`, filtered in the alpha (8-12 Hz)
# and beta (12-32 Hz) bands, squared and averaged; `trigger_avg_tf_erp` gives the time-frequency map
# of the same trials (analytic Morlet wavelets, 1-40 Hz, 10 per octave), shown in dB relative to its
# mean over the second before the stimulus (an ERSP map). In this visual P300 task there is no
# clear alpha or beta desynchronization: the band power fluctuates by a few tens of percent, and the
# power increase below about 8 Hz after the stimulus is the evoked response itself.
# %%
targets = np.flatnonzero(stim == 33285)[5:25]
pre_s = int(mround(3 * fs)) + np.mod(np.arange(20) * 37, int(mround(0.5 * fs)))  # 3 to 3.5 s before
trials = [x[7, s - p:s - p + int(6 * fs)] for s, p in zip(targets, pre_s)]  # 6-s trials of channel 8
onset = pre_s / fs
erp_beta, _, trig_sec, tvec = trigger_avg_erp(trials, fs, "beta", onset, 2, None)[:4]
erp_alpha = trigger_avg_erp(trials, fs, "alpha", onset, 2, None)[0]
erp_tf, _, trig_tf, t_tf, f_tf = trigger_avg_tf_erp(trials, fs, onset, 2, "CWT", None, None, None, None, None,
                                                    [1, 40], 10)[:5]
t_tf = np.ravel(t_tf) - trig_tf
ref_tf = (t_tf >= -1) & (t_tf < 0)
ersp = 10 * np.log10(erp_tf / erp_tf[:, ref_tf].mean(axis=1, keepdims=True))

fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), layout="constrained")
tb = np.ravel(tvec) - trig_sec
kb = (tb >= -2.5) & (tb <= 1.5)  # away from the trial ends (filter edges)
ax[0].plot(tb[kb], np.ravel(erp_beta)[kb], label="beta (12-32 Hz)")
ax[0].plot(tb[kb], np.ravel(erp_alpha)[kb], label="alpha (8-12 Hz)")
ax[0].axvline(0, color="k", linestyle=":")
ax[0].set_xlabel("Time re stimulus (s)")
ax[0].set_ylabel("Band power (record units$^2$)")
ax[0].set_title("trigger_avg_erp: band power, 20 target trials, channel 8")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[0].grid(True)
keep = (t_tf >= -2.5) & (t_tf <= 1.5)
im = ax[1].pcolormesh(t_tf[keep], np.ravel(f_tf), ersp[:, keep], shading="auto", cmap="RdBu_r", vmin=-6, vmax=6)
ax[1].axvline(0, color="k", linestyle=":")
ax[1].set_yscale("log")
ax[1].set_xlabel("Time re stimulus (s)")
ax[1].set_ylabel("Frequency (Hz)")
ax[1].set_title("trigger_avg_tf_erp (CWT): power re the second before the stimulus")
fig.colorbar(im, ax=ax[1], label="Power change (dB)")

# %% [markdown]
# ## ERD/ERS areas
# `erp_quantification` detects the ERD (power below the reference band, mean +/- 3 SD over -1.3 to
# -0.3 s) and the ERS (above it) after the event and returns their areas. In a P300 speller the
# stimuli follow each other every few hundred milliseconds, so the band power above has no clean
# reference period; the areas are illustrated on a synthetic motor band-power curve (5 s at 512 Hz,
# event at 2 s, a power dip at 2.4 s and a rebound at 3.4 s).
# %%
te = np.arange(5 * 512) / 512
erp_motor = (10 + 0.2 * np.sin(2 * np.pi * 3 * te) - 4 * np.exp(-((te - 2.4) / 0.15) ** 2)
             + 5 * np.exp(-((te - 3.4) / 0.2) ** 2))
erd, ers, quant = erp_quantification(erp_motor, 512, 2)
erd_area, ers_area = erd[0], ers[0]
print("erd_area =", erd_area, "\ners_area =", ers_area)
fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), layout="constrained")
ax.plot(te - 2, np.ravel(quant), linewidth=1.5, label="band power")
ax.axvspan(-1.3, -0.3, color="0.88", label="reference period")
ax.axhline(100, color="k", linewidth=0.8)
ax.set_xlabel("Time re event (s)")
ax.set_ylabel("Band power (% of the reference mean)")
ax.set_title(f"Synthetic motor band power: ERD (dip) area {erd_area:.2f}, ERS (rebound) area {ers_area:.2f}")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
plt.show()
