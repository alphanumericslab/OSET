"""Trials synchronized on a stimulus, their time-frequency maps, and the instantaneous phase of the alpha rhythm.

An event-related analysis starts by cutting the trials so that the events (stimuli or movement onsets) fall
at the same time: `trigger_synch` keeps, in every trial, the same number of samples before and after its
event and stacks them (one row per trial). The averaged time-frequency power of the synchronized trials,
`trigger_avg_tf_erp`, shows which rhythms change after the event; three maps are available: the short-time
Fourier transform (STFT), the analytic Morlet continuous wavelet transform (CWT) and narrow-band channels of
1 Hz from 1 to 40 Hz (NBCH). Finally, `phase_est` estimates the instantaneous phase, frequency and envelope of
a rhythm (here the alpha band around 10 Hz) from the analytic signal of the band, averaged over a few
randomly perturbed band-pass filters for robustness.

The data are twenty 6-s trials of channel 8 of a P300 recording (eeg_0004, 512 Hz, units not documented),
starting 3 to 3.5 s before a target stimulus, as in `example_erp_analysis`.

What to look for: the event at the same time in all the synchronized trials; the averaged event-related
potential (ERP) of the target stimuli against that of non-target stimuli, with the positive P300 wave
after the targets; the change of the alpha-band
power after the stimulus in the three maps; the alpha envelope and the instantaneous frequency close to
10 Hz where the alpha rhythm is strong. `phase_est` draws randn (a dither) and rand (the filter perturbations); MATLAB's randn has no NumPy
equivalent, so the twins agree closely (within about 1 %), not sample by sample. Try a 2-s STFT window for a
finer frequency resolution, or the beta band (13-30 Hz) in `phase_est`.

Python twin of matlab/examples/eeg/example_erp_time_frequency.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.eeg.erp import trigger_avg_tf_erp, trigger_synch
from oset.eeg.phase import phase_est
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng

# %% [markdown]
# ## Trials around target stimuli
# Twenty 6-s trials of channel 8, starting 3 to 3.5 s before a target stimulus (code 33285 of the stimulation
# channel 17); the start offsets are spread deterministically (steps of 37 samples, modulo 0.5 s), and
# `onset` holds the stimulus time in each trial (s).
# %%
rec = load_sample("eeg_0004")
fs = rec["fs"]
n_trials, trial_s = 20, 6.0  # number of trials, trial length (s)
targets = np.flatnonzero(rec["data"][16] == 33285)[5:5 + n_trials]
pre = round(3 * fs) + np.mod(np.arange(n_trials) * 37, round(0.5 * fs))  # samples before each stimulus
trials = [rec["data"][7, s - p:s - p + round(trial_s * fs)] for s, p in zip(targets, pre)]
onset = pre / fs
print(f"{len(trials)} trials of {len(trials[0])} samples, fs = {fs:g} Hz; onsets from {onset.min():.3f} "
      f"to {onset.max():.3f} s")

# %% [markdown]
# ## Synchronized trials
# `trigger_synch` keeps 2 s after each stimulus and, before it, as many samples as the earliest onset: every
# stimulus then falls at `trigger_time_sec` on the common time axis.
# %%
after_s = 2.0  # seconds kept after the stimulus
ens, synch, trig_sec, tvec = trigger_synch(trials, fs, onset, after_s, None)[:4]
print(f"ensemble: {ens.shape[0]} trials x {ens.shape[1]} samples; stimulus at {trig_sec:.4f} s")
print(f"stimulus at sample {round(trig_sec * fs)} (1-based) of every synchronized trial; trial standard "
      f"deviation {np.std(ens, ddof=1):.4g} (units of the recording)")

# %% [markdown]
# What to look for: the trials as images (one row per trial, mean removed, colour clipped at 3 standard
# deviations), before and after `trigger_synch`. Before (left), the stimuli (white dots) are at different times
# in each trial; after (right), they are all on the dashed line.
# %%
trials_arr = np.array(trials)
clip = 3 * np.std(trials_arr)
t_trial = np.arange(trials_arr.shape[1]) / fs
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6), layout="constrained")
im = ax[0].imshow(trials_arr - trials_arr.mean(axis=1, keepdims=True), aspect="auto", cmap="RdBu_r",
                  vmin=-clip, vmax=clip, extent=(0, t_trial[-1], n_trials + 0.5, 0.5))
ax[0].plot(onset, np.arange(1, n_trials + 1), "wo", ms=5, mec="k")
ax[0].set_xlabel("time from the start of the trial (s)")
ax[0].set_title("(a) Cut trials: the stimulus moves from trial to trial")
ax[1].imshow(ens - ens.mean(axis=1, keepdims=True), aspect="auto", cmap="RdBu_r", vmin=-clip, vmax=clip,
             extent=(np.ravel(tvec)[0] - trig_sec, np.ravel(tvec)[-1] - trig_sec, n_trials + 0.5, 0.5))
ax[1].axvline(0.0, color="k", ls="--")
ax[1].set_xlabel("time from the stimulus (s)")
ax[1].set_title("(b) After trigger_synch: the stimuli are aligned")
for a in ax:
    a.set_ylabel("trial")
    a.set_yticks([1, 5, 10, 15, 20])
fig.colorbar(im, ax=ax, label="EEG, channel 8 (a.u.)")
fig.suptitle("trigger_synch aligns the trials on their stimulus")
plt.show()

# %% [markdown]
# Single trials are dominated by the background EEG: the response to the stimulus is not visible trial by
# trial, which is why the trials are averaged.

# %% [markdown]
# ## The averaged event-related potential
# Twenty trials are too few for a reliable ERP in this recording, so the ERP uses all the target stimuli
# and, for comparison, every fifth non-target stimulus (code 33286), a similar number. Every channel is
# band-pass filtered for the ERP (a zero-phase lowpass at `f_hp` = 0.5 Hz subtracted, against the slow
# drifts, then a zero-phase lowpass at `f_lp` = 10 Hz). Epochs from 0.2 s before to 0.8 s after each stimulus
# are cut and corrected by their mean over the 0.2 s before the stimulus; epochs whose peak-to-peak amplitude
# exceeds `reject` = 3 times the median peak-to-peak amplitude of their class (artefacts) are rejected. The
# mean over the epochs is the ERP, and its standard error (SEM) is the standard deviation over the epochs
# divided by the square root of their number. The P300 latency is the time, within 0.25-0.6 s, where the
# difference between the target and the non-target ERPs is largest relative to its standard error.
# %%
f_hp, f_lp, reject = 0.5, 10.0, 3.0  # Hz, Hz, multiple of the median peak-to-peak amplitude
eeg_f = rec["data"][:16] - lp_filter_zero_phase(rec["data"][:16], f_hp / fs)
eeg_f = lp_filter_zero_phase(eeg_f, f_lp / fs)
n_pre, n_post = round(0.2 * fs), round(0.8 * fs)
t_ep = np.arange(-n_pre, n_post) / fs
stim_t = np.flatnonzero(rec["data"][16] == 33285)
stim_n = np.flatnonzero(rec["data"][16] == 33286)[::5]


def epochs(ch, stims):
    # baseline-corrected epochs of channel ch (0-based) around the stimulus samples stims, artefacts rejected
    ep = np.array([eeg_f[ch, s - n_pre:s + n_post] for s in stims if n_pre <= s < eeg_f.shape[1] - n_post])
    ep = ep - ep[:, :n_pre].mean(axis=1, keepdims=True)
    ptp = ep.max(axis=1) - ep.min(axis=1)
    return ep[ptp < reject * np.median(ptp)]


p3_win = (t_ep >= 0.25) & (t_ep <= 0.6)
erp = {}
for ch in (2, 7):  # channels 3 and 8
    e_t, e_n = epochs(ch, stim_t), epochs(ch, stim_n)
    m_t, m_n = e_t.mean(axis=0), e_n.mean(axis=0)
    sem_t = e_t.std(axis=0, ddof=1) / np.sqrt(e_t.shape[0])
    sem_n = e_n.std(axis=0, ddof=1) / np.sqrt(e_n.shape[0])
    z_diff = (m_t - m_n) / np.sqrt(sem_t ** 2 + sem_n ** 2)
    k = np.argmax(z_diff[p3_win])
    erp[ch] = (m_t, sem_t, m_n, sem_n, t_ep[p3_win][k], e_t.shape[0], e_n.shape[0])
    print(f"channel {ch + 1}: {e_t.shape[0]} target and {e_n.shape[0]} non-target epochs kept; largest "
          f"difference at {1000 * t_ep[p3_win][k]:.0f} ms, {z_diff[p3_win][k]:.1f} standard errors")

# %% [markdown]
# What to look for: the target ERP (red) and the non-target ERP (blue), each with a band of +/- 1 SEM, on
# channel 3 (left) and channel 8 (right, the channel of the rest of the example). On channel 3 the target ERP
# has a broad positive wave a few hundred milliseconds after the stimulus that the non-target ERP lacks: the
# P300 (dotted line at its latency), several standard errors above the non-target ERP. On channel 8 the two
# ERPs stay within a few SEMs of each other: the P300 is not equally visible on every channel.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), sharey=True, layout="constrained")
for a, ch in zip(ax, (2, 7)):
    m_t, sem_t, m_n, sem_n, lat, n_t, n_n = erp[ch]
    a.fill_between(t_ep, m_t - sem_t, m_t + sem_t, color="tab:red", alpha=0.25)
    a.plot(t_ep, m_t, color="tab:red", lw=1.5, label=f"targets ({n_t} epochs)")
    a.fill_between(t_ep, m_n - sem_n, m_n + sem_n, color="tab:blue", alpha=0.25)
    a.plot(t_ep, m_n, color="tab:blue", lw=1.5, label=f"non-targets ({n_n} epochs)")
    a.axvline(0.0, color="k", ls="--", lw=1)
    a.axvline(lat, color="k", ls=":", lw=1.2, label=f"largest difference, {1000 * lat:.0f} ms")
    a.axhline(0.0, color="0.5", lw=0.8)
    a.set_xlabel("time from the stimulus (s)")
    a.set_title(f"Channel {ch + 1}")
    a.legend(loc="upper left", fontsize=9)
    a.grid(True)
ax[0].set_ylabel("ERP (a.u.), mean +/- SEM")
fig.suptitle("Averaged ERPs: the P300 after the target stimuli stands out on channel 3, not on channel 8")
plt.show()

# %% [markdown]
# Averaging reveals what single trials hide, provided the trials are aligned on the stimulus; the number of
# trials sets the SEM, hence which differences can be trusted.

# %% [markdown]
# ## Averaged time-frequency maps
# The STFT uses its default 0.5-s Hamming window; the CWT 1 to 40 Hz with 10 voices per octave (the
# defaults); the NBCH map 1-Hz bands from 1 to 40 Hz. For each map, the ratio of the mean alpha-band (8-13 Hz)
# power in the second after the stimulus to that in the second before it is printed: below 1 is a decrease
# of the alpha power after the stimulus (a desynchronization). The figure shows, left, the CWT map from 1 to
# 40 Hz as an event-related change: at each frequency, the power in dB relative to its mean over the second
# before the stimulus (10 log10 of the ratio; blue: a decrease, red: an increase), which removes the 1/f
# shape of the EEG spectrum; and, right, the alpha-band (8-13 Hz) power of the three maps relative to the
# same baseline, from 1.5 s before to 1 s after the stimulus (away from the edges of the trials, where the
# moving averages of NBCH are distorted). This visual P300 task gives only a small alpha change (ratios of
# 0.92 to 1.00, within about 1 dB): the maps of a motor task, with its strong desynchronization, look very
# different. With 20 trials the CWT map is noisy; more trials smooth it.
# %%
maps = {}
ratios = {}
for method in ("STFT", "CWT", "NBCH"):
    tf, _, trig_tf, t_tf, f_tf = trigger_avg_tf_erp(trials, fs, onset, after_s, method, None)
    tf, t_tf, f_tf = np.asarray(tf), np.ravel(t_tf), np.ravel(f_tf)
    maps[method] = (tf, t_tf, f_tf)
    alpha = (f_tf >= 8.0) & (f_tf <= 13.0)
    before = (t_tf >= trig_sec - 1.0) & (t_tf < trig_sec)
    after = (t_tf > trig_sec) & (t_tf <= trig_sec + 1.0)
    ratio = np.mean(tf[np.ix_(alpha, after)]) / np.mean(tf[np.ix_(alpha, before)])
    ratios[method] = ratio
    print(f"{method}: {tf.shape[0]} frequencies x {tf.shape[1]} times; alpha power after / before the "
          f"stimulus: {ratio:.3f}")
change_db = 3.0  # colour range of the event-related change (dB)
shown = (-1.5, 1.0)  # time range of the alpha-band curves, from the stimulus (s)
fig, ax = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
tf, t_tf, f_tf = maps["CWT"]
band = (f_tf >= 1.0) & (f_tf <= 40.0)
before = (t_tf >= trig_sec - 1.0) & (t_tf < trig_sec)
rel = 10 * np.log10(tf[band] / np.mean(tf[band][:, before], axis=1, keepdims=True))
m = ax[0].pcolormesh(t_tf - trig_sec, f_tf[band], rel, shading="auto", cmap="RdBu_r", vmin=-change_db,
                     vmax=change_db)
ax[0].axvline(0.0, color="k", ls="--")
ax[0].set_title("CWT power relative to the second before the stimulus")
ax[0].set_xlabel("time from the stimulus (s)")
ax[0].set_ylabel("frequency (Hz)")
fig.colorbar(m, ax=ax[0], label="change from the baseline (dB)")
for method in ("STFT", "CWT", "NBCH"):
    tf, t_tf, f_tf = maps[method]
    alpha = (f_tf >= 8.0) & (f_tf <= 13.0)
    before = (t_tf >= trig_sec - 1.0) & (t_tf < trig_sec)
    p_alpha = np.mean(tf[alpha], axis=0)
    keep = (t_tf - trig_sec >= shown[0]) & (t_tf - trig_sec <= shown[1])
    ax[1].plot(t_tf[keep] - trig_sec, 10 * np.log10(p_alpha[keep] / np.mean(p_alpha[before])),
               label=f"{method} (after / before {ratios[method]:.3f})")
ax[1].axvline(0.0, color="k", ls="--")
ax[1].axhline(0.0, color="0.5", lw=0.8)
ax[1].set_title("Alpha-band (8-13 Hz) power: within about 1 dB of the baseline")
ax[1].set_xlabel("time from the stimulus (s)")
ax[1].set_ylabel("change from the baseline (dB)")
ax[1].set_ylim(-change_db, change_db)
ax[1].legend(loc="upper left")
fig.suptitle("The visual P300 task changes the alpha power by less than about 1 dB")
plt.show()

# %% [markdown]
# ## Instantaneous phase of the alpha rhythm
# `phase_est` on the first trial, band 10 Hz +/- 2 Hz (a 4-Hz bandwidth covering the alpha rhythm), averaged
# over 5 perturbed filters (a few are enough for this illustration; the default is 100). The random state is
# seeded as MATLAB's rng(0). The figure zooms on 2 s around the stimulus of the trial (from 2 to 4 s): the
# EEG, its alpha-band signal (the real part of the analytic signal) with its envelope, and the instantaneous
# frequency, which stays close to 10 Hz, with ripples where the alpha envelope dips.
# %%
rng(0)
f_alpha, bw_alpha, n_pert = 10.0, 4.0, 5  # centre (Hz), bandwidth (Hz), number of perturbations
phase, freq, amp, z = phase_est(trials[0], fs, f_alpha, bw_alpha, n_pert)
phase, freq, amp = np.ravel(phase), np.ravel(freq), np.ravel(amp)
print(f"median instantaneous frequency: {np.median(freq):.2f} Hz; mean alpha envelope: {np.mean(amp):.4g}")
print(f"phase advance over the trial: {(phase[-1] - phase[0]) / (2 * np.pi):.1f} cycles")

t = np.arange(len(trials[0])) / fs
window = (t >= 2.0) & (t <= 4.0)  # 2 s around the stimulus, so that the alpha cycles can be seen
eeg0 = trials[0] - np.mean(trials[0])
fig, ax = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True, layout="constrained")
ax[0].plot(t[window], eeg0[window], lw=0.6, color="0.4")
ax[0].set_ylabel("EEG (a.u.)")
ax[0].set_title("Trial 1, channel 8 (mean removed): a slow drift and faster oscillations")
ax[1].plot(t[window], np.real(np.ravel(z))[window], lw=1.0, color="tab:blue", label="alpha band (8-12 Hz)")
ax[1].plot(t[window], amp[window], lw=1.5, color="tab:red", label="alpha envelope")
ax[1].set_ylabel("alpha (a.u.)")
ax[1].set_title("phase_est: the alpha-band signal and its envelope")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax[2].plot(t[window], freq[window], color="tab:purple", label="instantaneous frequency")
ax[2].axhline(f_alpha, color="k", ls=":", label="10 Hz")
ax[2].set_ylim(0, 20)
ax[2].set_ylabel("frequency (Hz)")
ax[2].set_xlabel("time (s)")
ax[2].set_title("Instantaneous frequency: close to 10 Hz, with ripples where the envelope dips")
ax[2].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
for a in ax:
    a.axvline(onset[0], color="k", ls="--")
    a.grid(True)
plt.show()
