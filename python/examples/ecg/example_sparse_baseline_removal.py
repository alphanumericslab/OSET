r"""Baseline wander removal under a sparsity assumption: the wander as a few low-frequency sinusoids.

**The problem.** Baseline wander (respiration, electrode motion, skin impedance changes) adds a slow
drift, mostly below 0.5 Hz, to the ECG. Removing it with a filter that also attenuates the ECG's
own slow content shifts the ST segment, a key diagnostic level, and distorts the T wave.

**The assumption and the method** (a 2006 OSET experiment by Reza Sameni, unpublished; its original
header reads "baseline wander removal based on sparsity assumption of the BW in the frequency
domain"). Over a record of $N$ samples, the wander is modeled as a sum of a few complex sinusoids
$\sum_k A_k e^{j\omega_k n}$ at the DFT frequencies $k f_s/N$, $k = 1, \dots, \lceil f_{max} N/f_s
\rceil$, and their negative-frequency twins (so that the baseline is real). The amplitudes $A_k$ are
the least-squares fit of the differences between all pairs of samples,
$\sum_{m,n} |(x(m) - x(n)) - \sum_k A_k (e^{j\omega_k m} - e^{j\omega_k n})|^2$, so a constant
offset cancels out of the fit; the normal equations are solved in closed form. With frequencies on
the DFT grid, the estimate equals keeping the same DFT bins of the signal (checked below): an ideal
(brick-wall) lowpass of the record, which removes everything below $f_{max}$ and nothing above.

**The parameter.** $f_{max}$ = 0.5 Hz: above the respiratory rates (about 0.1 to 0.4 Hz) that cause
most of the wander and below the heart rate (above 0.5 Hz, i.e. 30 beats per minute), so that the
ECG's spectral lines are left untouched. The record length $T = N/f_s$ sets the frequency spacing,
$1/T$ (0.1 Hz for 10 s).

**What to look for.** (1) On an abdominal recording, the estimated baseline follows the drift and
the corrected ECG is flat. (2) On a synthetic ECG with a known ST elevation and a synthetic wander,
the sparse estimate keeps the ST level within a few µV on average, where a two-stage median filter
and a lowpass baseline of the same 0.5 Hz cut-off shift it by tens of µV; the price is an edge error in
the first and last second, where wander that is not periodic over the record leaks.

Python twin of matlab/examples/ecg/example_sparse_baseline_removal.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.modeling import ecg_gen_from_phase
from oset.generic.filters import baseline_sliding_window_twice, lp_filter_zero_phase


# %% [markdown]
# ## The sparse baseline estimator
# The pair sums of the normal equations, in closed form over all $N^2$ pairs $(m, n)$, with the
# cosines $C$ and sines $S$ of the frequencies; with $A = \alpha + j\beta$ they read
# $E\alpha + F\beta = a$ and $E\beta - F\alpha = -b$, solved with pseudo-inverses. The baseline is
# the real part of $\sum_k A_k e^{j\omega_k n}$ (its imaginary part is at round-off level).
# %%
def sparse_baseline(x, fs, fmax):
    """Baseline (real) and complex amplitudes A of the DFT-grid sinusoids up to fmax (Hz)."""
    N = len(x)
    K = np.arange(1, int(np.ceil(N * fmax / fs)) + 1)
    w = 2 * np.pi * np.concatenate([K, N - K]) / N
    m = np.arange(N)
    C, S = np.cos(np.outer(w, m)), np.sin(np.outer(w, m))
    sC, sS = C.sum(axis=1), S.sum(axis=1)
    E = 2 * N * C @ C.T - 2 * np.outer(sC, sC) + 2 * N * S @ S.T - 2 * np.outer(sS, sS)
    F = 2 * N * S @ C.T - 2 * np.outer(sS, sC) - 2 * N * C @ S.T + 2 * np.outer(sC, sS)
    a = 2 * N * C @ x - 2 * sC * x.sum()
    b = 2 * N * S @ x - 2 * sS * x.sum()
    pE, pF = np.linalg.pinv(E), np.linalg.pinv(F)
    G = np.linalg.pinv(pE @ F + pF @ E)
    A = G @ (pF @ a + pE @ b) + 1j * (G @ (pE @ a - pF @ b))
    return np.real(np.sum(A[:, None] * np.exp(1j * np.outer(w, m)), axis=0)), A, K


# %% [markdown]
# ## Part 1: an abdominal recording
# Channel 4 of the DaISy recording, an abdominal lead (channels 1-5 are abdominal, per the record's
# description): 10 s at 250 Hz; the record does not state the amplitude units. The legacy script
# used the same channel with $f_s$ = 500 Hz; the record's $f_s$ is used here.
# %%
rec = load_sample("fetal_ecg_0001")
data = rec["data"][3]
fs = rec["fs"]
N = len(data)
t = np.arange(N) / fs
fmax = 0.5  # Hz: above the respiratory rates, below the heart rate (see the introduction)
baseline, A, K = sparse_baseline(data, fs, fmax)
alpha, beta = A.real, A.imag

# The same DFT bins of the signal, kept and transformed back
DATA = np.fft.fft(data)
B = np.zeros(N, dtype=complex)
idx = np.concatenate([K, N - K])
B[idx] = DATA[idx]
baseline_dft = np.real(np.fft.ifft(B))
print(f"{len(K)} frequencies, {K[0] * fs / N:.1f} to {K[-1] * fs / N:.1f} Hz; relative difference to the "
      f"DFT-bin baseline: {np.linalg.norm(baseline - baseline_dft) / np.linalg.norm(baseline_dft):.0e}")

# %% [markdown]
# **Figure: the estimated baseline and the corrected ECG.** Top: the recording and the sparse
# baseline (five sinusoids, 0.1 to 0.5 Hz), which follows the slow drift and ignores the beats.
# Bottom: the corrected ECG, whose isoelectric segments are now level. The baseline has no DC
# term, so the corrected ECG keeps the mean of the recording.
# %%
fig, axs = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True, sharey=True)
axs[0].plot(t, data, color="0.4", linewidth=0.8, label="abdominal channel 4")
axs[0].plot(t, baseline, "r", linewidth=2, label=f"sparse baseline (up to {fmax} Hz)")
axs[0].set_title("Recording and estimated baseline")
axs[1].plot(t, data - baseline, "k", linewidth=0.8, label="corrected")
axs[1].set_title("Corrected ECG (recording minus baseline)")
axs[1].set_xlabel("time (s)")
for ax in axs:
    ax.set_ylabel("amplitude (units not documented)")
    ax.legend(loc="lower right")
    ax.grid(True)
plt.show()

# %% [markdown]
# **Figure: zoom on the strongest drift (2.5 to 5 s).** The baseline passes through the
# isoelectric segments between the maternal beats, and the correction removes the drift without
# changing the shape of the beats (the fetal beats are the small deflections between them).
# %%
z = (t >= 2.5) & (t <= 5)
plt.figure(figsize=(14, 4.5))
plt.plot(t[z], data[z], color="0.4", label="recording")
plt.plot(t[z], baseline[z], "r", linewidth=2, label="sparse baseline")
plt.plot(t[z], data[z] - baseline[z], "k", label="corrected")
plt.xlabel("time (s)")
plt.ylabel("amplitude (units not documented)")
plt.title("Recording, baseline and corrected ECG, 2.5 to 5 s")
plt.legend(loc="lower right")
plt.grid(True)
plt.show()

# %% [markdown]
# ## Part 2: a synthetic test with a known answer
# A synthetic ECG (`ecg_gen_from_phase`, one Gaussian kernel per wave, at 69 beats per minute and
# 500 Hz, in mV) with an ST elevation of about 0.1 mV, plus a synthetic wander of three sinusoids at
# 0.11, 0.21 and 0.31 Hz (amplitudes 0.7, 0.2 and 0.3 mV; the wander of the legacy script). These
# frequencies are off the 0.1 Hz grid of the 10 s record, so the test does not favor the sparse model.
# Three baselines with the same 0.5 Hz scale are compared:
#
# - the sparse estimate;
# - a two-stage median filter of 200 and 600 ms (de Chazal et al., 2004: the first removes the QRS
#   complexes and P waves, the second the T waves);
# - a zero-phase lowpass filter at 0.5 Hz (`lp_filter_zero_phase`).
#
# The ST level of a beat is the mean from 80 to 120 ms after the R-peak minus the mean of the PR
# segment, 80 to 60 ms before it (the isoelectric reference).
# %%
fs2 = 500.0  # Hz
f_hr = 1.15  # heart rate (Hz), 69 beats per minute
t2 = np.arange(int(10 * fs2)) / fs2
phase = np.mod(2 * np.pi * f_hr * (t2 - 0.3) + np.pi, 2 * np.pi) - np.pi  # 0 at the R-peaks, the first at 0.3 s
gmm = {"alpha": [0.15, -0.1, 1.2, -0.25, 0.1, 0.35],  # P, Q, R, S, ST elevation, T (mV)
       "b": [0.15, 0.07, 0.07, 0.07, 0.3, 0.35],  # widths (rad)
       "theta": [-1.2, -0.25, 0, 0.25, 0.7, 1.6]}  # centers (rad; 1 rad = 138 ms at 69 beats per minute)
ecg = ecg_gen_from_phase(gmm, phase)
wander = (0.7 * np.sin(2 * np.pi * 0.11 * t2) + 0.3 * np.cos(2 * np.pi * 0.31 * t2 + np.pi / 3)
          + 0.2 * np.cos(2 * np.pi * 0.21 * t2))
y = ecg + wander
rpk = np.flatnonzero((phase[:-1] < 0) & (phase[1:] >= 0)) + 1  # R-peak samples
corrected = {
    "sparse (0.5 Hz)": y - sparse_baseline(y, fs2, fmax)[0],
    "two-stage median (200, 600 ms)": y - baseline_sliding_window_twice(y, round(0.2 * fs2),
                                                                         round(0.6 * fs2), "md")[0],
    "lowpass baseline (0.5 Hz)": y - lp_filter_zero_phase(y, fmax / fs2),
}


def st_level(x, rpk, fs):
    """ST level of every beat: mean 80-120 ms after the R-peak minus the mean 80-60 ms before it."""
    st = [np.mean(x[r + int(0.08 * fs): r + int(0.12 * fs) + 1]) for r in rpk]
    pr = [np.mean(x[r - int(0.08 * fs): r - int(0.06 * fs) + 1]) for r in rpk]
    return np.array(st) - np.array(pr)


beats = rpk[(rpk > 0.1 * fs2) & (rpk < len(y) - 0.15 * fs2)]  # beats with both windows inside the record
inner = (t2 >= 1) & (t2 <= t2[-1] - 1)  # the record without its first and last second
st_true = st_level(ecg, beats, fs2)
print(f"True ST level: {1000 * np.mean(st_true):.0f} µV")
for name, c in corrected.items():
    e = (c - np.mean(c)) - (ecg - np.mean(ecg))  # error of the corrected ECG (offsets removed)
    d = 1000 * (st_level(c, beats, fs2) - st_true)
    print(f"{name:31s}: RMS error {1000 * np.sqrt(np.mean(e ** 2)):5.1f} µV (without the first and last "
          f"second {1000 * np.sqrt(np.mean(e[inner] ** 2)):5.1f} µV); ST level error {np.mean(d):6.1f} µV "
          f"(largest {np.max(np.abs(d)):5.1f} µV)")

# %% [markdown]
# **Figure: the synthetic ECG with and without wander, and the error of each corrected ECG.** The
# sparse estimate (blue) is the most accurate away from the record ends; the median filter (orange)
# leaves a beat-locked error and the lowpass baseline (green) a slow error that follows the ECG's
# own low-frequency content. At the two ends, the sparse error grows: the off-grid wander is not
# periodic over the record.
# %%
fig, axs = plt.subplots(2, 1, figsize=(14, 7), sharex=True)
axs[0].plot(t2, y, color="0.5", label="ECG + wander")
axs[0].plot(t2, ecg, "k", label="synthetic ECG (truth)")
axs[0].set_ylabel("amplitude (mV)")
axs[0].set_title("Synthetic ECG and synthetic baseline wander")
for name, c in corrected.items():
    axs[1].plot(t2, 1000 * ((c - np.mean(c)) - (ecg - np.mean(ecg))), label=name)
axs[1].set_ylabel("error (µV)")
axs[1].set_xlabel("time (s)")
axs[1].set_title("Error of the corrected ECG (offsets removed)")
for ax in axs:
    ax.legend(loc="lower right")
    ax.grid(True)
plt.show()

# %% [markdown]
# **Figure: one beat after the three corrections (left) and the ST level error of every beat
# (right).** On the beat, the sparse correction (blue) overlays the truth, while the median filter
# and the lowpass baseline lower the ST segment and reshape the T wave. Over all the beats, the
# median filter and the lowpass baseline read a systematic ST depression of tens of µV (up to
# about 150 µV for the median filter: 0.1 mV is a common clinical threshold of ST deviation); the
# sparse error is a few µV except on the beats at the record ends.
# %%
r = beats[len(beats) // 2]
w = np.arange(-int(0.25 * fs2), int(0.5 * fs2) + 1)
pr = np.arange(r - int(0.08 * fs2), r - int(0.06 * fs2) + 1)
fig, axs = plt.subplots(1, 2, figsize=(14, 5))
axs[0].axvspan(80, 120, color="0.9", label="ST window")
axs[0].plot(1000 * w / fs2, ecg[r + w] - np.mean(ecg[pr]), "k", linewidth=3, label="truth")
for name, c in corrected.items():
    axs[0].plot(1000 * w / fs2, c[r + w] - np.mean(c[pr]), label=name)
axs[0].set_ylim(-0.4, 0.6)
axs[0].set_xlabel("time from the R-peak (ms)")
axs[0].set_ylabel("amplitude, PR segment at 0 (mV)")
axs[0].set_title("A beat after baseline removal (R-peak cut off by the axis)")
axs[0].legend(loc="lower right")
for name, c in corrected.items():
    axs[1].plot(t2[beats], 1000 * (st_level(c, beats, fs2) - st_true), "o-", label=name)
axs[1].axhline(0, color="k")
axs[1].set_xlabel("time of the R-peak (s)")
axs[1].set_ylabel("ST level error (µV)")
axs[1].set_title("ST level error of every beat")
axs[1].legend(loc="lower right")
for ax in axs:
    ax.grid(True)
plt.show()

# %% [markdown]
# ## Things to try
# Another $f_{max}$ (0.3 or 0.7 Hz), a longer record (finer frequency grid), wander frequencies on
# the 0.1 Hz grid (the edge error then vanishes), or a thoracic channel (6 to 8) of the recording.
