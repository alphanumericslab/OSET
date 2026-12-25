"""Single-channel synthetic ECG with beat-to-beat variations, its beats stacked in the phase domain.

Real ECG beats differ slightly from each other. `ecg_gen_stochastic` generates a single-channel
synthetic ECG whose Gaussian kernel parameters (amplitudes, widths and centers) and heart rate vary
randomly from beat to beat (here by 10%). The beats are then stacked in the phase domain
(`ecg_phase_to_matrix`) to compute the mean, median and covariance of the beats.

What to look for: the beats aligned at the R-peak spread around their mean, unlike the
deterministic beat of the same kernels; the R- and T-wave amplitudes, the T-wave delay and the RR
interval change from beat to beat; the spread grows with the deviation fraction; the covariance
matrix of the phase bins shows where the beat-to-beat variations are concentrated (around the QRS
complex and the T-wave).

Python twin of matlab/examples/modeling/example_ecg_gen_stochastic.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn
from oset.ecg import (
    ecg_gen_stochastic,
    ecg_phase_to_matrix,
    peak_det_local_search,
    phase_calculator,
    phase_shifter,
)
from oset.generic.random import rng

# %% [markdown]
# ## Parameters
# 20 s at 500 Hz, 75 bpm, 11 Gaussian kernels; the random-walk noise is negligible (SNR 500 dB).
# %%
N, fs, snr = 10000, 500, 500
F = 75 / 60            # heart rate (Hz)
teta0 = -np.pi / 3     # initial phase of the ECG
n_bins = 250
tetai = [-1.09, -0.83, -0.19, -.07, 0, .06, 0.22, 1.2, 1.42, 1.68, 2.9]
alphai = [0.03, .08, -0.13, .85, 1.11, .75, 0.06, 0.1, 0.17, 0.39, .03]
bi = [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.6040, 0.3020, 0.1812, .5]

# %% [markdown]
# ## Synthetic ECG and its phase
# %%
noise = np.cumsum(randn(1, N), axis=1).ravel()
ECG, teta = ecg_gen_stochastic(N, fs, F, 0.1, alphai, 0.1, bi, 0.1, tetai, 0.1, teta0)
ECG = np.ravel(ECG)
s = ECG + np.sqrt(np.sum(ECG ** 2)) / np.sqrt(np.sum(noise ** 2)) / np.sqrt(10 ** (snr / 10)) * noise

peaks, peak_indexes = peak_det_local_search(s, F / fs)
phase, _ = phase_calculator(peaks)
pphase = phase_shifter(phase, np.pi / n_bins)  # compensate half a bin shift
M, end_of_beat_indexes = ecg_phase_to_matrix(pphase, n_bins)
end_of_beat_indexes = np.asarray(end_of_beat_indexes).ravel()

# %% [markdown]
# ## Beats in the phase domain
# %%
x_stacked = np.zeros((len(end_of_beat_indexes), n_bins))
start = 0
for ll, stop in enumerate(end_of_beat_indexes):
    Mb = M[:, start:stop + 1]
    x_stacked[ll] = ECG[start:stop + 1] @ (Mb / np.maximum(1, Mb.sum(axis=1))[:, None]).T
    start = stop + 1
ECG_mean = x_stacked.mean(axis=0)
ECG_median = np.median(x_stacked, axis=0)
K_x_ph = np.cov(x_stacked, rowvar=False)

# %% [markdown]
# ## Results
# The kernel amplitudes (about 1 for the R-wave) are taken in mV. The RR intervals are measured
# between the detected R-peaks.
# %%
t = np.arange(N) / fs
peak_indexes = np.asarray(peak_indexes, dtype=int).ravel()
rr = np.diff(peak_indexes)
print(f"RR intervals = {rr.mean():.1f} +- {rr.std(ddof=1):.1f} samples "
      f"({1000 * rr.mean() / fs:.0f} +- {1000 * rr.std(ddof=1) / fs:.0f} ms)")

# %% [markdown]
# **Figure 1.** Four seconds of the synthetic ECG with the detected R-peaks.
# %%
win = (t >= 4) & (t < 8)
pw = peak_indexes[win[peak_indexes]]
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t[win], s[win])
ax.plot(t[pw], s[pw], "o", color="C3", fillstyle="none", markersize=12, label="R-peaks")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Amplitude (mV)")
ax.set_title("Synthetic ECG with beat-to-beat variations")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What "stochastic" means: the beats aligned at the R-peak
# Fifteen beats are cut from 300 ms before to 500 ms after their R-peak and overlaid with their mean
# and a ±1 standard deviation (SD) band. The deterministic beat (zero deviations) is the sum of the
# nominal Gaussian kernels at the nominal heart rate, x(t) = sum_i alpha_i exp(-(2 pi F t - theta_i)^2
# / (2 b_i^2)).
# %%
pre, post = round(0.3 * fs), round(0.5 * fs)
tb = np.arange(-pre, post) / fs


def aligned_beats(x, peaks, n_max=None):
    """Beats of x cut from pre samples before to post samples after the R-peaks (beats x samples)."""
    keep = peaks[(peaks - pre >= 0) & (peaks + post <= len(x))][:n_max]
    return np.array([x[r - pre:r + post] for r in keep])


beats = aligned_beats(ECG, peak_indexes, 15)
beat_det = sum(a * np.exp(-(2 * np.pi * F * tb - th) ** 2 / (2 * b ** 2)) for a, b, th in zip(alphai, bi, tetai))

# %% [markdown]
# **Figure 2.** Fifteen beats aligned at the R-peak with their mean and ±1 SD band (left), and the
# deterministic beat of the same kernels without deviations (right, same scale).
# %%
fig, axs = plt.subplots(1, 2, sharey=True, figsize=(14, 5))
for x in beats:
    axs[0].plot(tb, x, color="0.6", linewidth=0.6)
m, sd = beats.mean(axis=0), beats.std(axis=0, ddof=1)
axs[0].fill_between(tb, m - sd, m + sd, color="C0", alpha=0.3, label="mean ± 1 SD")
axs[0].plot(tb, m, "C0", linewidth=2, label="mean")
axs[0].set_title(f"{len(beats)} beats with 10% deviations")
axs[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
axs[1].plot(tb, beat_det, "k", linewidth=2)
axs[1].set_title("Deterministic beat (zero deviations)")
axs[0].set_ylabel("Amplitude (mV)")
for ax in axs:
    ax.set_xlabel("Time from the R-peak (s)")
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Beat-to-beat features
# `ecg_gen_stochastic` does not return its per-beat parameters, so the example measures their
# effect on every beat: the R-peak amplitude, the T-wave peak (the maximum between 150 and 450 ms
# after the R-peak) and its delay, and the RR interval.
# %%
okb = peak_indexes[peak_indexes + round(0.45 * fs) < N]
r_amp = ECG[okb]
t_seg = [ECG[r + round(0.15 * fs):r + round(0.45 * fs)] for r in okb]
t_amp = np.array([seg.max() for seg in t_seg])
t_del = np.array([1000 * (np.argmax(seg) + round(0.15 * fs)) / fs for seg in t_seg])
print(f"R-peak {r_amp.mean():.2f} +- {r_amp.std(ddof=1):.2f} mV; T-wave peak {t_amp.mean():.3f} +- "
      f"{t_amp.std(ddof=1):.3f} mV at {t_del.mean():.0f} +- {t_del.std(ddof=1):.0f} ms after the R-peak")

# %% [markdown]
# **Figure 3.** The R-peak amplitude, the T-wave peak amplitude and delay, and the RR interval of
# every beat.
# %%
bn = np.arange(1, len(okb) + 1)
fig, axs = plt.subplots(4, 1, sharex=True, figsize=(14, 10))
axs[0].stem(bn, r_amp, basefmt=" ")
axs[0].set_ylabel("R-peak (mV)")
axs[1].stem(bn, t_amp, linefmt="C1-", markerfmt="C1o", basefmt=" ")
axs[1].set_ylabel("T-wave peak (mV)")
axs[2].stem(bn, t_del, linefmt="C2-", markerfmt="C2o", basefmt=" ")
axs[2].set_ylabel("T-wave delay (ms)")
axs[3].stem(np.arange(2, len(rr) + 2), 1000 * rr / fs, linefmt="C3-", markerfmt="C3o", basefmt=" ")
axs[3].set_ylabel("RR interval (ms)")
axs[3].set_xlabel("Beat number")
axs[0].set_title("Beat-to-beat features of the synthetic ECG")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The effect of the deviation fraction
# The same model with 2%, 10% and 20% deviations of all the parameters (10 s each, uniform draws
# after `rng(10)`): the SD band widens with the deviation fraction.
# %%
devs = [0.02, 0.1, 0.2]
rng(10)
bands = []
for d in devs:
    x_d, _ = ecg_gen_stochastic(N // 2, fs, F, d, alphai, d, bi, d, tetai, d, teta0)
    x_d = np.ravel(x_d)
    _, pk_d = peak_det_local_search(x_d, F / fs)
    bands.append(aligned_beats(x_d, np.asarray(pk_d)))
    print(f"deviations {100 * d:.0f}%: {len(bands[-1])} beats, mean SD over the beat "
          f"{1000 * bands[-1].std(axis=0, ddof=1).mean():.0f} uV")

# %% [markdown]
# **Figure 4.** Mean beat and ±1 SD band for the three deviation fractions (same scale).
# %%
fig, axs = plt.subplots(1, 3, sharey=True, figsize=(14, 4.5))
for ax, d, bb in zip(axs, devs, bands):
    m, sd = bb.mean(axis=0), bb.std(axis=0, ddof=1)
    ax.fill_between(tb, m - sd, m + sd, color="C0", alpha=0.3)
    ax.plot(tb, m, "C0", linewidth=2)
    ax.set_title(f"{100 * d:.0f}% deviations ({len(bb)} beats)")
    ax.set_xlabel("Time from the R-peak (s)")
    ax.grid(True)
axs[0].set_ylabel("Amplitude (mV)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The beats in the phase domain
# **Figure 5.** All the beats stacked in the phase domain with their mean and median (left), and the
# covariance matrix of the phase bins (right, mV²): the beat-to-beat variations are concentrated
# around the QRS complex and the T-wave.
# %%
fig = plt.figure(figsize=(14, 5.5), layout="constrained")
ax = fig.add_subplot(1, 2, 1)
ax.plot(x_stacked.T, color=(0.7, 0.7, 0.7), linewidth=0.5)
ax.plot(ECG_mean, "b", linewidth=2, label="mean")
ax.plot(ECG_median, "r--", linewidth=2, label="median")
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.set_xlabel("Phase bin")
ax.set_ylabel("Amplitude (mV)")
ax.set_title("Stacked beats in the phase domain")
ax = fig.add_subplot(1, 2, 2)
im = ax.imshow(K_x_ph, origin="lower", cmap="viridis")
fig.colorbar(im, ax=ax, label="Covariance (mV²)")
ax.set_xlabel("Phase bin")
ax.set_ylabel("Phase bin")
ax.set_title("Covariance of the beats in the phase domain")
plt.show()
