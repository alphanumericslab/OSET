r"""The noise models of biosignal_noise_gen added to an ECG: white, colored, real muscle artifact,
electrode motion and baseline wander (MIT-BIH Noise Stress Test Database) and their mixture.

`biosignal_noise_gen` generates the noise types commonly used to test ECG processing methods, scaled
to a given SNR with respect to a signal power (Sameni et al., 2007):

* 0: white Gaussian noise;
* 1: colored Gaussian noise with a $1/f^\beta$ spectrum;
* 2, 3, 4: real muscle artifact, electrode movement and baseline wander records of the MIT-BIH Noise
  Stress Test Database (NSTDB; Moody et al., 1984), starting at a given sample;
* 5: a weighted mixture of the three real noises.

What to look for: all six noises have the same power (5 dB below the ECG), yet they corrupt the ECG
very differently, because they put that power in different frequency bands.

References: G. B. Moody, W. E. Muldrow and R. G. Mark (1984), A noise stress test for arrhythmia
detectors, Computers in Cardiology, 11, 381-384 (database: https://physionet.org/content/nstdb/1.0.0/).
R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi (2007), Multichannel ECG and noise
modeling: application to maternal and fetal ECG signals, EURASIP Journal on Advances in Signal
Processing, 2007, 043407, doi:10.1155/2007/43407.

Python twin of matlab/examples/modeling/example_noise_generators.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.noise import biosignal_noise_gen

# %% [markdown]
# ## ECG and noise parameters
# Lead II of the sample record ecg_0011 (PTB Diagnostic ECG Database, 1 kHz, in mV), the first 20 s,
# with its baseline removed (zero-phase lowpass at 0.7 Hz subtracted). Each noise is scaled so that
# its power is 5 dB below the power of this ECG; the noises are therefore in mV too.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
N = int(20 * fs)  # 20 s
ecg = rec["data"][rec["channel_names"].index("ii"), :N]
data = ecg - lp_filter_zero_phase(ecg, 0.7 / fs)  # baseline wander removal
t = np.arange(N) / fs
SNR = 5  # dB
SignalPower = np.mean(data ** 2)  # mV^2
beta = 1.5            # noise color (for the colored noise)
w = [1, 1, 1]         # weights of the baseline wander, electrode movement and muscle artifact noises

# %% [markdown]
# ## The six noise types
# %%
noise0 = np.ravel(biosignal_noise_gen(0, SignalPower, SNR, N, 1))
noise1 = np.ravel(biosignal_noise_gen(1, SignalPower, SNR, N, fs, beta, 10))
noise2 = np.ravel(biosignal_noise_gen(2, SignalPower, SNR, N, fs, 0))  # start sample: 0-based (MATLAB 1)
noise3 = np.ravel(biosignal_noise_gen(3, SignalPower, SNR, N, fs, 99))  # MATLAB start sample 100
noise4 = np.ravel(biosignal_noise_gen(4, SignalPower, SNR, N, fs, 99))
noise5 = np.ravel(biosignal_noise_gen(5, SignalPower, SNR, N, fs, w, 999))  # MATLAB start sample 1000
noises = (noise0, noise1, noise2, noise3, noise4, noise5)
names = ["White Gaussian noise", f"Colored Gaussian noise (1/f^{beta})", "Real muscle artifact (MA)",
         "Real electrode movement (EM)", "Real baseline wander (BW)", "Mixture of BW, EM and MA"]
print("noise power / ECG power (dB):", ", ".join(f"{10 * np.log10(np.mean(n ** 2) / SignalPower):.1f}" for n in noises))

# %% [markdown]
# ## The noisy ECGs
# A 3 s window (10-13 s) of the clean ECG and of the ECG plus each noise, on the same amplitude
# scale.
#
# What to look for: in this 3 s excerpt at 5 dB SNR, compare the high-frequency fluctuations between
# beats and the visibility of the P, QRS and T waves. White noise adds fluctuations at all
# frequencies, which obscure the P waves; the muscle artifact and the mixture add bursts of fast
# oscillations that can be mistaken for small waves; the baseline wander, the electrode movement and
# the colored noise mainly shift the trace slowly, and the P, QRS and T waves remain visible in this
# short window.
# %%
win = (t >= 10) & (t <= 13)
colors = ["C0", "C1", "C2", "C3", "C4", "C5"]
fig, ax = plt.subplots(7, 1, figsize=(14, 15.4), sharex=True, sharey=True, layout="constrained")
ax[0].plot(t[win], data[win], "k", lw=1)
ax[0].set_title("Clean ECG (lead II)")
for a, n, name, c in zip(ax[1:], noises, names, colors):
    a.plot(t[win], data[win] + n[win], c, lw=0.8)
    a.set_title(f"ECG + {name}, SNR {SNR} dB")
for a in ax:
    a.set_ylabel("amplitude (mV)")
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle(f"The same SNR ({SNR} dB) has very different effects on the ECG", fontsize=14)
plt.show()

# %% [markdown]
# All six noisy ECGs carry exactly the same noise power (printed above), and the QRS complexes stay
# visible in every case, but the P and T waves are blurred by some noises and untouched by others: an
# SNR alone does not say how hard a noisy ECG is to process.
#
# ## The noises alone
# The six noises over the same 3 s, without the ECG, on the same scale as above.
#
# What to look for: the waveforms that the eye could not separate from the ECG above: fast
# fluctuations (white), bursts of oscillations on a slow drift (muscle artifact, mixture), slow
# drifts (baseline wander, electrode movement, colored noise).
# %%
fig, ax = plt.subplots(6, 1, figsize=(14, 13.2), sharex=True, sharey=True, layout="constrained")
for a, n, name, c in zip(ax, noises, names, colors):
    a.plot(t[win], n[win], c, lw=0.8)
    a.set_title(name)
    a.set_ylabel("amplitude (mV)")
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle(f"The six noises at the same power ({SNR} dB below the ECG)", fontsize=14)
plt.show()

# %% [markdown]
# The real NSTDB noises are deterministic segments of the 30 s records (the same start sample gives
# the same noise); the white and colored noises are random (seeded here).
#
# ## Noise spectra
# Welch PSDs (4 s Hamming windows, 50% overlap) of the six noises and of the clean ECG, on log-log
# axes, with a $1/f^{1.5}$ reference slope (dotted) through the colored noise.
#
# What to look for: the white noise is flat, the colored noise follows the $1/f^\beta$ slope, the
# baseline wander falls steeply above 1 Hz, and the muscle artifact keeps a plateau over 10-200 Hz,
# overlapping the QRS band of the ECG.
# %%
L = int(4 * fs)
fig, ax = plt.subplots(figsize=(14, 6), layout="constrained")
for n, name, c in zip(noises, names, colors):
    p, f = pwelch(n, L, L // 2, L, fs)
    ax.loglog(f[1:], p[1:], c, lw=1.2, label=name)
    if n is noise1:
        k = np.argmin(np.abs(f - 10))
        ax.loglog(f[1:], p[k] * (f[1:] / f[k]) ** -beta, "k:", lw=1.5, label=f"reference slope 1/f^{beta}")
p, f = pwelch(data, L, L // 2, L, fs)
ax.loglog(f[1:], p[1:], "k", lw=2, label="clean ECG")
ax.set_xlim(0.25, fs / 2)
ax.set_ylim(1e-10, 1)
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("PSD (mV$^2$/Hz)")
ax.grid(True, which="both", alpha=0.3)
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
ax.set_title("Equal noise powers, very different spectra")
plt.show()

# %% [markdown]
# All the noises have the same total power, but the white noise spreads it evenly up to 500 Hz, far
# above the ECG, while the real NSTDB noises and the colored noise put most of it below 1 Hz. The real
# noises vanish above 180 Hz: the NSTDB records are sampled at 360 Hz (resampled to 1 kHz here).
#
# ## Where the noise power goes
# The share of the power of each noise below 0.7 Hz (removed by the usual baseline filter), in the
# 0.7-40 Hz band of the ECG waves, and above 40 Hz (removed by the usual lowpass filter), from the
# PSDs above.
#
# What to look for: the share of each noise that falls in the band of the ECG, which a filter cannot
# remove without distorting the ECG.
# %%
bands = [(0, 0.7, "below 0.7 Hz"), (0.7, 40, "0.7-40 Hz (ECG band)"), (40, fs / 2, "above 40 Hz")]
share = np.zeros((len(noises), len(bands)))
for i, n in enumerate(noises):
    p, f = pwelch(n, L, L // 2, L, fs)
    for j, (f1, f2, _) in enumerate(bands):
        share[i, j] = p[(f >= f1) & (f < f2) if j < len(bands) - 1 else (f >= f1)].sum() / p.sum()
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
left = np.zeros(len(noises))
for j, (_, _, lbl) in enumerate(bands):
    ax.barh(range(len(noises)), 100 * share[:, j], left=left, color=["0.75", "C3", "C0"][j], label=lbl)
    left += 100 * share[:, j]
ax.set_yticks(range(len(noises)), names)
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xlabel("share of the noise power (%)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
ax.set_title("Share of the noise power in the band of the ECG waves", pad=30)
plt.show()
for nm, s in zip(names, share):
    print(f"{nm:34s} " + "  ".join(f"{100 * v:5.1f}%" for v in s))

# %% [markdown]
# The noise that looks worst in the first figure, white noise, has only 8% of its power in the band of
# the ECG waves: a 40 Hz lowpass filter removes most of it. Baseline wander is almost entirely below
# 0.7 Hz and is removed by a baseline filter. The real muscle artifact has the largest share in the
# ECG band (26%; this NSTDB record also has a strong slow component, the 71% below 0.7 Hz), which no
# linear filter can remove without distorting the ECG: this is why the noise type matters as much as
# the SNR when a method is benchmarked.
