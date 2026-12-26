r"""Closed-form Gaussian fit of the T wave with gaus_fit_log_poly.

A Gaussian kernel $a\,e^{-(t-c)^2/2b^2}$ is the building block of the OSET beat models: its center $c$ times a
wave, its width $b$ gives the duration and $a$ the amplitude. Fitting it is a nonlinear least-squares problem
(`gaus_fit`), which needs a starting point. `gaus_fit_log_poly` gives one without any iteration over the
parameters and without a starting point: the logarithm of a Gaussian is a parabola, so a (weighted) polynomial
regression on the logarithm of the samples gives the three parameters in closed form.

The example fits the T wave of a 2-lead Holter record with manual wave annotations, on the average beat and on
every beat, and then measures the error of the closed-form estimator on simulated noise.

What to look for: the closed-form fit is almost the least-squares fit, at no iteration; fitted beat by beat, it
times the T peak of every beat; in simulated noise the error of the T-peak time grows in proportion to the noise
level, as long as the peak of the wave stands well above the noise.

Python twin of matlab/examples/ecg/example_gaus_fit_log_poly.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import randn
from oset.ecg.modeling import gaus_fit, gaus_fit_log_poly, gaus_val

# %% [markdown]
# ## T waves of the annotated beats
# The sample record ecg_0005 (QT Database, 2-lead Holter ECG at 250 Hz, in mV) has 30 beats with manual
# annotations. From the first lead, the segment from 100 to 450 ms after each annotated R peak holds the T wave,
# which is inverted in this lead. The function expects a wave on a zero baseline: the straight line through the
# two ends of each segment (mean of three samples) is subtracted. `t` is the time after the R peak, in ms, so
# the widths and centers below are in ms and the amplitudes in mV.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # Hz
ecg = rec["data"][0]  # mV
r_peaks = rec["ann_r"].ravel().astype(int) - 1  # 0-based samples
num_beats = r_peaks.size
n_start, n_stop = int(0.10 * fs), int(0.45 * fs)
t = 1000.0 * np.arange(n_start, n_stop + 1) / fs  # ms after the R peak
segments = np.array([ecg[r + n_start:r + n_stop + 1] for r in r_peaks])
first = segments[:, :3].mean(axis=1, keepdims=True)
last = segments[:, -3:].mean(axis=1, keepdims=True)
segments = segments - (first + (last - first) * np.linspace(0, 1, t.size)[None, :])
t_wave = segments.mean(axis=0)  # average T wave of the 30 beats (mV)
noise_sd = np.std(segments - t_wave)  # beat-to-beat deviation from the average (mV)
print(f"{num_beats} beats; deviation of the single beats from their average: {1000 * noise_sd:.1f} uV RMS")

# %% [markdown]
# ## Closed-form fit and least-squares refinement
# `gaus_fit_log_poly` uses the samples around the peak that exceed a fraction `threshold` of the peak (0.2: the
# foot of the wave, where the logarithm amplifies the noise, is left out), with `num_iter` weighted regressions.
# Its result is then given to `gaus_fit` as the starting point of the nonlinear least-squares fit.
# %%
threshold = 0.2
num_iter = 5
p_closed = gaus_fit_log_poly(t, t_wave, threshold, num_iter)
p_ls = np.ravel(gaus_fit(t, t_wave, p_closed))
print("                 amplitude (mV)  width (ms)  center (ms after R)")
print(f"closed form:     {p_closed[0]:10.4f} {p_closed[1]:12.2f} {p_closed[2]:12.2f}")
print(f"least squares:   {p_ls[0]:10.4f} {p_ls[1]:12.2f} {p_ls[2]:12.2f}")
fit_closed = np.ravel(gaus_val(t, p_closed))
fit_ls = np.ravel(gaus_val(t, p_ls))
rms_closed = np.sqrt(np.mean((fit_closed - t_wave) ** 2))
rms_ls = np.sqrt(np.mean((fit_ls - t_wave) ** 2))
print(f"residual of the fit: closed form {1000 * rms_closed:.1f} uV RMS, least squares {1000 * rms_ls:.1f} uV RMS")

# %% [markdown]
# ## The fitted T wave
# Left, the whole beat (the 30 single beats and their average), with the segment of the T wave shaded; right, the
# 30 single T waves of that segment (baseline subtracted), their average and the two fitted kernels. What to
# look for: the closed-form kernel and
# the least-squares kernel are almost the same curve; both miss the small overshoot that follows the wave (near
# 400 ms), which one Gaussian cannot represent.
# %%
n_beat = np.arange(-int(0.30 * fs), int(0.55 * fs) + 1)  # samples around the R peak: the whole beat
whole = np.array([ecg[r + n_beat] for r in r_peaks if r + n_beat[0] >= 0 and r + n_beat[-1] < ecg.size])
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), gridspec_kw={"width_ratios": [1, 1.2]})
ax[0].plot(1000.0 * n_beat / fs, whole.T, color="0.8", lw=0.6)
ax[0].plot(1000.0 * n_beat / fs, whole.mean(axis=0), "k", lw=1.5)
ax[0].axvspan(t[0], t[-1], color="tab:blue", alpha=0.12, lw=0)
ax[0].set_xlabel("time after the R peak (ms)")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("The whole beat, lead 1 of ecg_0005 (shaded: the T segment)")
ax[0].grid(True)
plt.sca(ax[1])
plt.plot(t, segments.T, color="0.8", lw=0.6)
plt.plot([], [], color="0.8", label="single beats")
plt.plot(t, t_wave, "k", lw=2, label="average of the 30 beats")
plt.plot(t, fit_closed, color="tab:red", label="closed-form fit (gaus_fit_log_poly)")
plt.plot(t, fit_ls, "--", color="tab:blue", label="least-squares fit (gaus_fit)")
plt.axvline(p_closed[2], color="tab:red", ls=":", lw=1)
plt.xlabel("time after the R peak (ms)")
plt.ylabel("amplitude (mV)")
plt.title("Gaussian fit of the T wave (baseline subtracted)")
plt.legend(loc="lower left", fontsize=8)
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## The T peak of every beat
# The closed-form fit needs no starting point, so it can be applied to every beat as it is. What to look for:
# the T-peak times of the 30 single beats scatter by about 6 ms (standard deviation) around the T peak of the
# average beat; this scatter holds the noise of the single beats and the true changes of the T wave from beat to
# beat (with the heart rate, for one).
# %%
p_beats = np.array([gaus_fit_log_poly(t, s, threshold, num_iter) for s in segments])
scatter_center = np.std(p_beats[:, 2])
print(f"T-peak time of the average beat: {p_closed[2]:.1f} ms after the R peak")
print(f"T-peak times of the {num_beats} single beats: {p_beats[:, 2].min():.1f} to {p_beats[:, 2].max():.1f} ms, "
      f"standard deviation {scatter_center:.1f} ms")

plt.figure(figsize=(7, 4))
plt.plot(np.arange(1, num_beats + 1), p_beats[:, 2], "o-", ms=4, label="single beats (gaus_fit_log_poly)")
plt.axhline(p_closed[2], color="tab:red", ls="--", label="average of the 30 beats")
plt.xlabel("beat number")
plt.ylabel("T-peak time after the R peak (ms)")
plt.title("T-peak time of every beat, by the closed-form fit")
plt.legend()
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## The closed-form estimator in noise
# A simulation with a known truth: the kernel of the closed-form fit plus white Gaussian noise of four levels
# (2.5 to 20 uV), 200 realizations each, fitted by `gaus_fit_log_poly`. What to look for: the standard deviation of the estimated
# T-peak time grows in proportion to the noise level, and its mean error stays well below this standard
# deviation, down to a peak-to-noise ratio of about 8 (20 uV). With more noise than that, samples of the foot of
# the wave reach the threshold or change sign, and the logarithm is no longer usable: the closed form is meant
# for clean or averaged waves and as the starting point of `gaus_fit`.
# %%
num_trials = 200
noise_levels = np.array([0.0025, 0.005, 0.01, 0.02])  # mV
clean = np.ravel(gaus_val(t, p_closed))
sd_center = np.zeros(noise_levels.size)
bias_center = np.zeros(noise_levels.size)
for i, level in enumerate(noise_levels):
    noise = level * randn(num_trials, t.size)
    estimates = np.array([gaus_fit_log_poly(t, clean + noise[k], threshold, num_iter) for k in range(num_trials)])
    sd_center[i] = np.std(estimates[:, 2])
    bias_center[i] = np.mean(estimates[:, 2]) - p_closed[2]
print("noise SD (uV):                          ", 1000 * noise_levels)
print("SD of the estimated T-peak time (ms):   ", np.round(sd_center, 2))
print("mean error of the T-peak time (ms):     ", np.round(bias_center, 2))

plt.figure(figsize=(7, 4))
plt.loglog(1000 * noise_levels, sd_center, "o-", color="tab:red", label="closed-form estimator, 200 realizations")
plt.loglog(1000 * noise_levels, sd_center[0] * noise_levels / noise_levels[0], "k--", lw=1,
           label="proportional to the noise level")
plt.xlabel("noise standard deviation (uV)")
plt.ylabel("standard deviation of the T-peak time (ms)")
plt.title("Error of the closed-form Gaussian fit against the noise level")
plt.legend()
plt.grid(True, which="both")
plt.tight_layout()
plt.show()
