r"""Local correlation of a non-stationary signal from its instantaneous correlation: synthetic ground truth and eye blinks in the EEG.

The instantaneous correlation $r(n, \tau) = x(n - \tau/2)\, x(n + \tau/2)$
(`instantaneous_correlation`, the kernel of the Wigner-Ville distribution) is the product of two
samples $\tau$ apart, centered on the time $n$. Averaged over the whole record it gives the usual
(global) autocorrelation function; averaged over a short sliding window of $W$ seconds it gives a
local autocorrelation that follows how the correlation structure of a non-stationary signal changes
over time. Normalized by the local power of the two samples,
$$\rho(n, \tau) = \frac{\langle r(n, \tau) \rangle_W}{\sqrt{\langle x^2 \rangle_W(n - \tau/2)\,
\langle x^2 \rangle_W(n + \tau/2)}},$$
it is a local correlation coefficient between $-1$ and $1$ ($\langle \cdot \rangle_W$: moving
average over $W$). A single product is far too noisy to be read on its own; the window $W$ sets the
trade-off between the time resolution (lag behind changes) and the noise of the estimate. What the
local correlation adds over the global one is the time course: a signal whose correlation changes
sign has a small global correlation, which describes none of its segments.

This example estimates a known time-varying correlation of a synthetic signal with three window
lengths, shows the bias/variance trade-off of the window, and tracks the eye blinks in a frontal
EEG channel. The same tool, averaged over beats instead of time, is used for the fetal ECG in
fetal-ecg/example_fetal_inst_correlation.

Python twin of matlab/examples/generic/example_instantaneous_correlation.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng
from oset.generic.time_frequency import instantaneous_correlation


def moving_average(v, L):
    """Centred moving average over L samples (L odd)."""
    return np.convolve(v, np.ones(L) / L, mode="same")


def local_correlation(x, tau, W, fs):
    """Local correlation coefficient rho(n, tau) over a window of W seconds (tau even, samples)."""
    k = tau // 2
    r = instantaneous_correlation(x, [0, tau])
    L = round(W * fs) | 1                      # odd window length (samples)
    p = moving_average(r[:, 0], L)             # local power <x^2>_W
    p_minus = np.concatenate([np.full(k, p[0]), p[:-k]])  # local power at n - tau/2
    p_plus = np.concatenate([p[k:], np.full(k, p[-1])])   # local power at n + tau/2
    return moving_average(r[:, 1], L) / np.sqrt(p_minus * p_plus)


# %% [markdown]
# ## A synthetic signal with a known, changing correlation
# The signal follows $x(n) = a(n)\,x(n - 2) + w(n)$ with uniform white noise $w$ (fs = 100 Hz, 60 s),
# so that its correlation at the lag $\tau$ = 2 samples is $a(n)$ wherever $a$ changes slowly:
# $a$ = 0.8 for 0-20 s, $-0.6$ for 20-40 s, then a slow cosine $0.8 \cos(2\pi (t - 40)/20)$.
# %%
rng(1)
fs = 100.0                                   # sampling frequency (Hz)
n = int(60 * fs)
t = np.arange(n) / fs
a = np.where(t < 20, 0.8, np.where(t < 40, -0.6, 0.8 * np.cos(2 * np.pi * (t - 40) / 20)))
w = rand(1, n).ravel() - 0.5
x = np.zeros(n)
for k in range(n):
    x[k] = w[k] + (a[k] * x[k - 2] if k >= 2 else 0.0)
tau = 2                                      # lag (samples)
r = instantaneous_correlation(x, [0, tau])
rho_global = np.sum(r[:, 1]) / np.sum(r[:, 0])
print(f"Global correlation at lag {tau} samples: {rho_global:.3f}")

# %% [markdown]
# ### Figure 1: the signal and its true correlation
# What to look for: the signal looks like noise in all three parts; its correlation at lag 2 changes
# from 0.8 to $-0.6$ and then oscillates, while the global correlation over the 60 s is only 0.23.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 6), layout="constrained")
ax[0].plot(t, x, linewidth=0.5)
ax[0].set_ylabel("x (arbitrary units)")
ax[1].plot(t, a, "k", linewidth=1.5, label="true correlation a(n)")
ax[1].axhline(rho_global, color="C3", linestyle="--", label=f"global correlation ({rho_global:.2f})")
ax[1].set_ylabel("Correlation at lag 2")
ax[1].set_xlabel("Time (s)")
ax[1].set_ylim(-1, 1)
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for v in ax:
    v.grid(True)
fig.suptitle("Figure 1. Synthetic signal (top) and its true correlation at a lag of 2 samples (bottom)")

# %% [markdown]
# ### Figure 2: the raw instantaneous correlation is too noisy to read
# What to look for: over 5 s of the positively correlated part, the single products
# $r(n, 2)$ jump between large positive and negative values; their mean is positive, but only an
# average over many samples reveals it.
# %%
seg = (t >= 5) & (t < 10)
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t[seg], r[seg, 1], linewidth=0.6, label="r(n, 2) = x(n - 1) x(n + 1)")
ax.axhline(np.mean(r[seg, 1]), color="C3", linestyle="--", label=f"mean over the 5 s ({np.mean(r[seg, 1]):.3f})")
ax.set_xlabel("Time (s)")
ax.set_ylabel("r (squared units of x)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
ax.set_title("Figure 2. Raw instantaneous correlation at a lag of 2 samples (5 s of the part with a = 0.8)")

# %% [markdown]
# ### Figure 3: local correlation for three window lengths
# What to look for: a 0.5-s window follows the steps at 20 and 40 s and the cosine at once but is
# noisy; a 2-s window is smoother and lags by about a second at the steps; an 8-s window lags by
# several seconds and flattens the cosine (RMS errors 0.13, 0.14 and 0.28). All three describe the
# signal much better than its global correlation (dashed).
# %%
windows = (0.5, 2.0, 8.0)                    # window lengths W (s)
edge = (t >= 8) & (t < t[-1] - 8)            # samples away from the record edges
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(14, 8), layout="constrained")
for v, W in zip(ax, windows):
    rho = local_correlation(x, tau, W, fs)
    e = np.sqrt(np.mean((rho - a)[edge] ** 2))
    print(f"W = {W:g} s: RMS error {e:.3f}")
    v.plot(t, rho, color="C0", linewidth=1, label=f"estimate, W = {W:g} s (RMS error {e:.2f})")
    v.plot(t, a, "k", linewidth=1.5, label="true a(n)")
    v.axhline(rho_global, color="C3", linestyle="--", label="global correlation")
    v.set_ylim(-1.1, 1.1)
    v.set_ylabel("Correlation")
    v.grid(True)
    v.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 3. Local correlation at a lag of 2 samples for three window lengths")

# %% [markdown]
# ### Figure 4: the window trade-off
# What to look for: the RMS error (8 s from the edges excluded) falls as the window grows (less
# noise), reaches its minimum at about 1 s, then rises (lag behind the changes); the best window is
# set by how fast the correlation changes, not by the signal alone.
# %%
w_sweep = np.array([0.25, 0.5, 1, 2, 4, 8, 16])
e_sweep = np.array([np.sqrt(np.mean((local_correlation(x, tau, W, fs) - a)[edge] ** 2)) for W in w_sweep])
print("RMS error per window (s):", dict(zip(w_sweep.tolist(), np.round(e_sweep, 3).tolist())))
fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
ax.semilogx(w_sweep, e_sweep, "o-")
ax.set_xlabel("Window length W (s)")
ax.set_ylabel("RMS error of the local correlation")
ax.grid(True, which="both")
ax.set_title("Figure 4. Error of the local correlation versus the window length")

# %% [markdown]
# ## Real data: eye blinks in the EEG
# A 31-channel EEG with an EOG channel (fs = 250 Hz, 40 s, amplitude units not documented). The
# blinks are the EOG peaks above 100 units (local maxima at least 0.5 s apart). Row 1 is the
# EEG channel most correlated with the EOG (0.97, a frontal channel); row 21 is a channel far from the
# eyes (correlation 0.32). Both are highpass filtered at 0.3 Hz. The local correlation uses a short
# lag, $\tau$ = 4 samples (16 ms), much shorter than a blink (about 0.2 s), so that the smooth blink
# wave gives a correlation near 1, and a 0.2-s window, the duration of a blink.
# %%
rec = load_sample("eeg_0003")
fs_eeg = rec["fs"]
eeg = rec["data"]
t_eeg = np.arange(eeg.shape[1]) / fs_eeg
eog = eeg[-1] - lp_filter_zero_phase(eeg[-1], 0.3 / fs_eeg)
half = round(0.25 * fs_eeg)
blinks = [i for i in range(half, len(eog) - half)
          if eog[i] > 100 and eog[i] == np.max(eog[i - half:i + half + 1])]
blinks = np.array(blinks)
near = np.zeros(len(eog), dtype=bool)        # within 0.1 s of a blink
for b in blinks:
    near[max(b - 25, 0):b + 26] = True
print(f"{len(blinks)} blinks at", np.round(t_eeg[blinks], 2).tolist(), "s")
rho_eeg = {}
for ch in (0, 20):
    v = eeg[ch] - lp_filter_zero_phase(eeg[ch], 0.3 / fs_eeg)
    rho_eeg[ch] = local_correlation(v, 4, 0.2, fs_eeg)
    print(f"row {ch + 1}: mean local correlation {np.mean(rho_eeg[ch][near]):.2f} near the blinks (0.1 s), "
          f"{np.mean(rho_eeg[ch][~near]):.2f} elsewhere")

# %% [markdown]
# ### Figure 5: the local correlation marks the blinks
# What to look for: at every blink (dotted lines) the local correlation of the frontal channel jumps
# to above 0.9 (mean 0.94 within 0.1 s of the blinks, 0.46 elsewhere), as the smooth blink wave
# dominates the EEG; the channel far from the eyes stays low (0.15 near the blinks). A detector or an artifact flag can be built on this time course, which the global
# correlation of the channel cannot provide.
# %%
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(14, 8), layout="constrained")
ax[0].plot(t_eeg, eog, linewidth=0.7)
ax[0].set_ylabel("EOG (units of the record)")
for v, ch in zip(ax[1:], (0, 20)):
    v.plot(t_eeg, rho_eeg[ch], linewidth=1)
    v.set_ylabel(f"Local correlation, row {ch + 1}")
    v.set_ylim(-1, 1)
for v in ax:
    for b in blinks:
        v.axvline(t_eeg[b], color="0.5", linestyle=":", linewidth=1)
    v.grid(True)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 5. EOG with the blinks (dotted) and the local correlation (lag 16 ms, W = 0.2 s) "
             "of a frontal (row 1) and a distant (row 21) EEG channel")
plt.show()
