"""Colored (1/f^beta) noise, and a two-state Markov model of the beat-to-beat R-peak amplitude fluctuations of an ECG.

colored_noise_gen generates Gaussian noise with a 1/f^beta power spectrum (white, pink and brown
noise), whose spectral exponent is measured back. amp_seq_to_stm counts the high/low transitions of
the R-peak amplitudes of an ECG (a first-order two-state Markov chain), and
markov_model_next_state_gen draws a synthetic sequence of states from the estimated transition
probabilities.

Many biosignal backgrounds (EEG activity, baseline drifts, electrode noise) have a power spectrum
that decays as 1/f^beta: white noise (beta = 0) has the same power at every frequency, pink noise
(beta = 1) the same power in every octave, and brown noise (beta = 2) is a random walk. Beat-to-beat
fluctuations, on the other hand, are sequences of discrete events: whether each R peak is higher or
lower than the previous one can be modeled by a two-state Markov chain, whose transition matrix
tells alternating patterns (large off-diagonal probabilities, as in T-wave alternans) from slow
modulations (large diagonal probabilities, as with respiration), and from which synthetic
sequences can be drawn.

What to look for: the measured spectral exponents close to 0, 1 and 2 (within about 0.1 for one
realization), and the transition
probabilities of the R-peak amplitudes. Try a longer record, or the T-wave amplitudes.

Notes on MATLAB/Python: colored_noise_gen draws Gaussian numbers (randn), whose stream differs
between MATLAB and NumPy: the noises differ between the two languages (statistically, not sample
by sample, equivalent), and the measured exponents may differ in their last digit. The Markov draws use
rand and are identical.

Python twin of matlab/examples/generic/example_noise_markov_generators.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal.windows import hann

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.machine_learning import amp_seq_to_stm, markov_model_next_state_gen
from oset.generic.noise import colored_noise_gen
from oset.generic.random import rng

# %% [markdown]
# ## Colored noise
# colored_noise_gen(sd, Len, fs, beta) returns Len samples of zero mean and standard deviation sd.
# For each beta, the power spectral density is estimated by Welch's method (2048-sample Hann windows,
# 2.05 s, with 50 % overlap: 15 averaged segments, a resolution of about 0.5 Hz), and the exponent is
# measured back as minus the slope of the log PSD against the log frequency (least squares between 1
# and 100 Hz, with fs = 1 kHz). The Hann window is used because its leakage falls fast enough not to
# fill the steep spectrum of beta = 2.
#
# What to look for: left, 2 s of each noise (the larger beta, the slower the fluctuations); right,
# their Welch PSDs with the fitted lines (dashed): straight lines of slope -beta on log-log axes. The
# averaging of the Welch estimate makes the lines visible, which the raw periodogram (a spread of about
# 10 dB around them) hides.
# %%
rng(0)
fs = 1000.0  # Hz
n_samples = 2 ** 14  # samples (16.4 s)
sd = 1.0  # a.u.
band = (1.0, 100.0)  # Hz: the band of the slope fit
t_n = np.arange(n_samples) / fs  # s
n_win = 2048  # samples: Welch window (2.05 s)
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for beta in (0, 1, 2):
    n = np.ravel(colored_noise_gen(sd, n_samples, fs, beta))
    p, f = pwelch(n, hann(n_win, sym=False), n_win // 2, n_win, fs)  # a.u.^2/Hz
    k = (f >= band[0]) & (f <= band[1])
    c = np.polyfit(np.log10(f[k]), np.log10(p[k]), 1)
    print(f"beta = {beta}: measured exponent {-c[0]:.1f}, SD {np.std(n, ddof=1):.2f} a.u.")
    color = f"C{beta}"
    ax[0].plot(t_n, n - 5 * beta, color=color)
    ax[1].loglog(f[1:], p[1:], color=color, alpha=0.6, label=f"beta = {beta}")
    ax[1].loglog(f[k], 10 ** np.polyval(c, np.log10(f[k])), "--", color=color, lw=2, label="fit")
ax[0].set_xlim(0, 2); ax[0].grid(True); ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("a.u. (offset by 5 per beta)")
ax[0].set_title("Colored noise, beta = 0, 1, 2 (top to bottom):\nslower fluctuations as beta grows", fontsize=10)
ax[1].grid(True, which="both"); ax[1].set_xlabel("frequency (Hz)"); ax[1].set_ylabel("PSD (a.u.^2/Hz)")
ax[1].legend(loc="lower left", fontsize=8)
ax[1].set_title("Welch PSDs: straight lines of slope -beta\non log-log axes (fits dashed)", fontsize=10)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## R-peak amplitudes and their transition matrix
# The R peaks of lead II of the PTB record ecg_0011 (60 s, fs = 1 kHz, in mV) are detected by
# peak_det_likelihood after the baseline (a zero-phase lowpass at 1 Hz) is removed. amp_seq_to_stm
# counts the transitions between the 'low' (amplitude decreasing) and 'high' (increasing) states of
# the R-peak amplitudes; normalizing its rows gives the transition probabilities.
# %%
rec = load_sample("ecg_0011")
fs_ecg = rec["fs"]  # Hz
ecg = rec["data"][1]  # mV: lead II
ecg = ecg - lp_filter_zero_phase(ecg, 1 / fs_ecg)
r_peaks = np.asarray(peak_det_likelihood(ecg, fs_ecg)[2], dtype=int)
amps = ecg[r_peaks]  # mV
print(f"{len(amps)} beats, R-peak amplitude {np.mean(amps):.3f} +- {np.std(amps, ddof=1):.3f} mV")
counts = np.asarray(amp_seq_to_stm(amps), dtype=float)
stm = counts / counts.sum(axis=1, keepdims=True)
print("transition counts (low->low, low->high, high->low, high->high):", " ".join(str(int(v)) for v in counts.ravel()))
print("transition probabilities:", " ".join(f"{v:.2f}" for v in stm.ravel()))

# %% [markdown]
# ## Synthetic state sequence
# markov_model_next_state_gen draws the next state from the row of the current state (inverse
# transform sampling of a uniform random number, rand after rng(0)). 40 states are drawn from the
# 'low' state; they are printed as 0 (low) and 1 (high), the states 1 and 2 of MATLAB (0 and 1 of
# Python). The figure shows the R-peak amplitudes with their state (up: 'high', down: 'low') and
# the state sequences of the data and of the simulation: the amplitudes rise and fall with a regular
# period of about 4 beats (most likely the respiratory modulation of the QRS amplitude), which a first-order Markov
# chain, with no memory beyond one beat, reproduces only in its rate of changes.
# %%
rng(0)
n_states = 40
state = 0  # Python state 0: 'low'
states = []
for _ in range(n_states):
    state = int(np.ravel(markov_model_next_state_gen(stm, state))[0])
    states.append(state)
states = np.array(states)
print("simulated states:", "".join(str(s) for s in states))
print(f"fraction of changes: {np.mean(np.diff(states) != 0):.2f} (the data: "
      f"{(counts[0, 1] + counts[1, 0]) / counts.sum():.2f})")
data_states = (np.diff(amps) >= 0).astype(float)  # 1: high (the next amplitude is not lower), 0: low
beats = np.arange(1, len(amps) + 1)
up = np.append(data_states, np.nan) == 1
down = np.append(data_states, np.nan) == 0
fig, ax = plt.subplots(2, 1, figsize=(14, 7))
ax[0].plot(beats, amps, "k-", label="amplitude")
ax[0].plot(beats[up], amps[up], "b^", label="high (next one higher)")
ax[0].plot(beats[down], amps[down], "rv", label="low (next one lower)")
ax[0].grid(True); ax[0].set_xlabel("beat"); ax[0].set_ylabel("R-peak amplitude (mV)")
ax[0].legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
ax[0].set_title("R-peak amplitudes of lead II and their high/low states")
ax[1].step(np.arange(len(data_states)), data_states + 1.5, "k", where="post", label="data")
ax[1].step(np.arange(n_states), states, "m", where="post", label="simulated (Markov model)")
ax[1].set_yticks([0, 1, 1.5, 2.5], ["low", "high", "low", "high"]); ax[1].set_ylim(-0.3, 2.8); ax[1].grid(True)
ax[1].set_xlabel("step"); ax[1].legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
ax[1].set_title("State sequences: the Markov model reproduces the rate of changes, not the regular rhythm of the data")
fig.tight_layout()
plt.show()
