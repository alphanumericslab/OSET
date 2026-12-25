"""Synthetic EEG from piecewise-stationary AR models of a real EEG (one AR model per window).

Synthetic EEG is useful to test algorithms with a known ground truth. A simple and realistic
model of the background EEG is a piecewise-stationary autoregressive (AR) process: the EEG is
divided into windows short enough to be considered stationary, an AR model is fitted to each
window, and white noise is filtered by the AR models to synthesize a new signal with the same
time-varying spectrum (`eeg_gen_ar`).

What to look for: the synthetic EEG is a different realization (the waveforms do not match), but
its power spectral density (Welch estimate) follows that of the real EEG: in this record, a
smoothly decreasing spectrum dominated by the delta and theta bands, with no distinct alpha peak.
The default power mode 'stationary-power' gives every window the power of the whole real EEG, so
the synthetic EEG does not reproduce the high-amplitude stretch of the real one around 9-12 s;
'track-power' follows the power of the real EEG window by window. A lower AR order (4) smooths the
spectrum. The units of the record are not documented (a.u.).

Python twin of matlab/examples/eeg/example_eeg_gen_ar.m (sample record eeg_0001, 250 Hz).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import spectrogram

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch
from oset.eeg import eeg_gen_ar

# %% [markdown]
# ## Data and model parameters
# 32 s of a single-channel EEG at 250 Hz; one AR model of order 20 per 4-s window. Two variants are
# also generated: the same model with the power tracked window by window ('track-power'), and a
# model of order 4.
# %%
rec = load_sample("eeg_0001")
fs = rec["fs"]
duration, win, AR_ord = 32, 4, 20  # total duration (s), stationary window (s), AR model order
sig = rec["data"][0, :int(duration * fs)]
eeg_synth = eeg_gen_ar(sig, fs, duration, win, AR_ord)
eeg_track = eeg_gen_ar(sig, fs, duration, win, AR_ord, "track-power")
AR_low = 4  # a low AR order, for comparison
eeg_low = eeg_gen_ar(sig, fs, duration, win, AR_low)
t = np.arange(len(sig)) / fs

# %% [markdown]
# ## Real and synthetic EEG in time
# What to look for: (a) the whole 32 s (dotted lines: the 4-s windows of the AR models): the real
# EEG has a high-amplitude stretch around 9-12 s, which the synthetic EEG ('stationary-power') does
# not have; (b) a 2-s zoom: the waveforms differ, as expected from a new realization of the same
# random process, but their rhythm and roughness are alike.
# %%
fig = plt.figure(figsize=(14, 7.6), layout="constrained")
gs = fig.add_gridspec(3, 1)
ax0 = fig.add_subplot(gs[0])
ax1 = fig.add_subplot(gs[1], sharex=ax0, sharey=ax0)
for a, s, lbl, col in ((ax0, sig, "real EEG", "k"), (ax1, eeg_synth, "synthetic EEG (AR 20, stationary-power)", "C0")):
    a.plot(t, s, color=col, lw=0.6)
    for w in np.arange(win, duration, win):
        a.axvline(w, color="0.5", ls=":", lw=0.8)
    a.set_ylabel("EEG (a.u.)")
    a.set_title(lbl, fontsize=10)
    a.grid(True)
ax0.set_title("(a) real EEG, 32 s", fontsize=10)
ax1.set_title("(a) synthetic EEG (AR order 20, stationary-power), 32 s", fontsize=10)
ax1.set_xlabel("time (s)")
z = (t >= 20) & (t < 22)
ax2 = fig.add_subplot(gs[2])
ax2.plot(t[z], sig[z], "k", lw=1, label="real EEG")
ax2.plot(t[z], eeg_synth[z], "C0", lw=1, label="synthetic EEG")
ax2.set_xlabel("time (s)")
ax2.set_ylabel("EEG (a.u.)")
ax2.set_title("(b) 2-s zoom (20-22 s)", fontsize=10)
ax2.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax2.grid(True)
fig.suptitle("A new realization with the same statistics, not a copy of the waveform")
plt.show()

# %% [markdown]
# ## Power spectral densities
# Welch estimates (512-sample Hamming windows, 2.05 s, 50 % overlap), 0-40 Hz, in dB of a.u.$^2$/Hz.
#
# What to look for: the synthetic EEG of order 20 follows the real spectrum closely; the order-4
# model keeps its overall slope but smooths its details.
# %%
plt.figure(figsize=(14, 4.6))
for x, lbl, col, lw in ((sig, "real EEG", "k", 2.0), (eeg_synth, f"synthetic, AR order {AR_ord}", "C0", 1.2),
                        (eeg_low, f"synthetic, AR order {AR_low}", "C1", 1.2)):
    p, f = pwelch(x, 512, 256, 512, fs)
    plt.plot(f, 10 * np.log10(p), color=col, lw=lw, label=lbl)
plt.xlim(0, 40)
plt.xlabel("frequency (Hz)")
plt.ylabel("PSD (dB re 1 a.u.$^2$/Hz)")
plt.title("The AR models reproduce the spectrum of the real EEG (no distinct alpha peak in this record)")
plt.legend(loc="upper right")
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# Most of the power is below 8 Hz (delta and theta); there is no alpha peak to reproduce here, and
# the spectrum of the order-4 model is the smoother of the two.

# %% [markdown]
# ## Spectrograms
# Short-time spectra (2-s Hann windows, 50 % overlap), 0-30 Hz, in dB of a.u.$^2$/Hz, on a shared
# colour scale.
#
# What to look for: the real EEG has a burst of low-frequency power around 9 s (the large slow
# wave); the synthetic EEG (stationary-power) has no such burst, since each AR model is driven to
# the overall power of the record.
# %%
nper = round(2 * fs)
fig, axs = plt.subplots(1, 2, figsize=(14, 4.4), sharey=True, layout="constrained")
specs = []
for x in (sig, eeg_synth):
    f_s, t_s, S = spectrogram(x, fs, window="hann", nperseg=nper, noverlap=nper // 2)
    specs.append(10 * np.log10(S))
vmax = max(np.max(s[f_s <= 40]) for s in specs)
for ax, S, ttl in zip(axs, specs, ("real EEG", "synthetic EEG (AR 20, stationary-power)")):
    im = ax.pcolormesh(t_s, f_s, S, vmin=vmax - 40, vmax=vmax, shading="auto", cmap="viridis")
    ax.set_ylim(0, 30)
    ax.set_xlabel("time (s)")
    ax.set_title(ttl)
axs[0].set_ylabel("frequency (Hz)")
fig.colorbar(im, ax=axs, label="PSD (dB re 1 a.u.$^2$/Hz)")
fig.suptitle("Spectrograms: the real EEG changes over time, the stationary-power synthetic EEG barely")
plt.show()

# %% [markdown]
# ## Following the power of the real EEG
# The RMS envelope (moving RMS over 1 s) of the real EEG and of the two synthetic EEGs of order 20.
#
# What to look for: with 'stationary-power' the envelope of the synthetic EEG stays at the overall
# level; with 'track-power' it follows the real envelope window by window, including the
# high-amplitude stretch around 9-12 s.
# %%
def moving_rms(x, n):
    """Centred moving RMS over n samples."""
    return np.sqrt(np.convolve(x ** 2, np.ones(n) / n, mode="same"))


n_rms = round(fs)
plt.figure(figsize=(14, 4.2))
plt.plot(t, moving_rms(sig, n_rms), "k", lw=2, label="real EEG")
plt.plot(t, moving_rms(eeg_synth, n_rms), "C0", lw=1.2, label="synthetic, stationary-power")
plt.plot(t, moving_rms(eeg_track, n_rms), "C3", lw=1.2, label="synthetic, track-power")
for w in np.arange(win, duration, win):
    plt.axvline(w, color="0.5", ls=":", lw=0.8)
plt.xlabel("time (s)")
plt.ylabel("moving RMS over 1 s (a.u.)")
plt.title("'track-power' follows the power of the real EEG window by window")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# In the 8-12 s window the stationary-power synthetic EEG is even quieter than elsewhere: the AR
# model of that window is shaped by the slow, large wave of the real EEG, so most of its power lies
# at frequencies so low that a single 4-s realization reaches only part of it. With 'track-power'
# the power of that window is raised to the real one, but spread over the whole window, not at the
# moment of the real wave.
#
# Choose 'track-power' when the synthetic EEG must reproduce the slow power changes of the record
# (artefacts, state changes), and 'stationary-power' for a stationary background.
