"""Synthetic ECG noise from a time-variant AR model of a real noise template (Kalman filter/smoother).

Realistic ECG noise (baseline wander, electrode movement and muscle artifacts) is non-stationary.
To synthesize new noise with the same time-varying spectral content as a real noise record, a
time-variant AR model is fitted to it: the AR coefficients are the state of a Kalman filter
(`tvar_identify_kalman`), which tracks them sample by sample (random-walk model of the
coefficients), and a Rauch-Tung-Striebel smoother refines them with the whole record. White noise
filtered by the time-varying AR model then gives new noise realizations (Sameni et al., 2007).

What to look for: the synthetic noises have new waveforms but the same kind of time-varying
spectrum as the real template; the smoother gives smoother coefficient tracks than the filter. Try
another AR order or another coefficient variance `q`.

References: R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi (2007), Multichannel ECG and
noise modeling: application to maternal and fetal ECG signals, EURASIP Journal on Advances in Signal
Processing, 2007, 043407, doi:10.1155/2007/43407. G. B. Moody, W. E. Muldrow and R. G. Mark (1984), A
noise stress test for arrhythmia detectors, Computers in Cardiology, 11, 381-384 (the MIT-BIH Noise
Stress Test Database, https://physionet.org/content/nstdb/1.0.0/).

Python twin of matlab/examples/modeling/example_ar_noise_synthesis.m.
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import spectrogram
from scipy.signal.windows import hamming

from oset._compat import aryule, pwelch, randn, resample
from oset.generic import tvar_identify_kalman
from oset.generic.noise import biosignal_noise_gen

# %% [markdown]
# ## Parameters and the real noise template
# The noise template is a weighted mixture (weights 5, 1, 1) of the baseline wander, electrode
# movement and muscle artifact records of the MIT-BIH Noise Stress Test Database (NSTDB, 360 Hz),
# 30 s starting at sample 1000 (1-based). `biosignal_noise_gen` returns it with zero mean and unit
# power (signal power 1, SNR 0 dB), so the template and the synthetic noises below are in normalized
# units (n.u.: unit power), not in mV.
# %%
N, NumCh, fs = 10000, 8, 500  # 20 s of synthetic noise per channel at 500 Hz
M, fs_template = 10800, 360  # the template: 30 s at 360 Hz
template = np.ravel(biosignal_noise_gen(5, 1, 0, M, fs_template, [5, 1, 1], 999))  # start sample 999 (MATLAB 1000)

# %% [markdown]
# ## Time-variant AR model
# A global AR(12) model (Yule-Walker) initializes the Kalman filter; the variance of the coefficient
# random walk `q` is the square of 5% of the largest global coefficient, the observation noise
# variance is `R` = 1 (n.u.^2) and the initial state covariance `p0` = 1e6 `q` (an uninformative
# prior around the global model).
# %%
order = 12
a0, _ = aryule(template, order)  # a global AR model
q = (0.05 * np.max(np.abs(a0[1:]))) ** 2
R, p0, alpha = 1, 1e6 * q, 1  # observation noise variance (n.u.^2), initial covariance, no forgetting
Ahat, Asmoothed = tvar_identify_kalman(template, order, a0[1:], q, R, p0, alpha)[:2]

# %% [markdown]
# ## Synthetic noise
# Eight channels of white noise filtered by the time-variant AR models (the filter and the smoother
# coefficients), normalized to unit variance and resampled from 360 Hz to 500 Hz. The template is
# resampled to 500 Hz too, and the same 20 s (after the first 100 samples) of all signals are kept.
# %%
noise1, noise2 = np.zeros((NumCh, N)), np.zeros((NumCh, N))
for j in range(NumCh):
    x = randn(1, M).ravel()
    y1, y2 = np.zeros(M), np.zeros(M)
    for i in range(order, M - 1):
        y1[i] = x[i] - Ahat[:, i] @ y1[i - 1::-1][:order]       # KF
        y2[i] = x[i] - Asmoothed[:, i] @ y2[i - 1::-1][:order]  # KS
    noise1[j] = resample((y1 - y1.mean()) / np.std(y1, ddof=1), fs, fs_template)[100:N + 100]
    noise2[j] = resample((y2 - y2.mean()) / np.std(y2, ddof=1), fs, fs_template)[100:N + 100]
ref = resample(template / np.std(template, ddof=1), fs, fs_template)[100:N + 100]  # the template at 500 Hz
t = np.arange(N) / fs

# %% [markdown]
# ## The template and two synthetic noises
# What to look for: the three traces share the same mixture of a slow baseline wander and bursts of
# faster noise, but the synthetic waveforms are new realizations, not copies of the template.
# %%
fig, ax = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True, sharey=True, layout="constrained")
for a, sig, c, lbl in zip(ax, (ref, noise1[0], noise2[0]), ("k", "C0", "C1"),
                          ("(a) Real NSTDB noise template", "(b) Synthetic noise, channel 1 (Kalman filter AR model)",
                           "(c) Synthetic noise, channel 1 (Kalman smoother AR model)")):
    a.plot(t, sig, c, lw=0.6)
    a.set_title(lbl)
    a.set_ylabel("amplitude (n.u.)")
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle("Synthetic noises look like the real template without copying it", fontsize=14)
plt.show()

# %% [markdown]
# All three signals have unit variance. The template is a single deterministic record; each
# synthetic channel is a new realization of the same time-variant AR process.
#
# ## Time-varying spectra
# (a-c) Spectrograms (1 s Hamming windows, 50% overlap, 1024-point DFT, PSD in dB re 1 n.u.^2/Hz) of
# the template and of channel 1 of the two synthetic noises, 0 to 60 Hz. (d) The power of the
# 10-60 Hz band (electrode movement and muscle noise) in each 1 s window, for the template and for the
# eight channels of the Kalman smoother noise.
#
# What to look for: whether the changes of the wideband noise power of the template (louder at
# 0-2 s and 13-17 s, much quieter after 17 s) appear at the same times in the synthetic noises, i.e.
# whether the AR model tracks the non-stationarity of the template.
# %%
win = hamming(fs, sym=True)  # 1 s, symmetric as MATLAB hamming
band = (10, 60)  # Hz


def band_power(sig):
    """Spectrogram (f, t, PSD) and the power of the band (dB re 1 n.u.^2) in each window."""
    f, tt, P = spectrogram(sig, fs, window=win, noverlap=fs // 2, nfft=1024, detrend=False, scaling="density")
    inband = (f >= band[0]) & (f <= band[1])
    return f, tt, P, 10 * np.log10(P[inband].sum(axis=0) * (f[1] - f[0]))


fig, ax = plt.subplots(4, 1, figsize=(14, 11), sharex=True, layout="constrained")
for a, sig, lbl in zip(ax, (ref, noise1[0], noise2[0]),
                       ("(a) Real template", "(b) Synthetic, Kalman filter", "(c) Synthetic, Kalman smoother")):
    f, tt, P, _ = band_power(sig)
    im = a.pcolormesh(tt, f, 10 * np.log10(P), shading="auto", vmin=-60, vmax=10, cmap="viridis")
    a.set_ylim(0, 60)
    a.set_ylabel("frequency (Hz)")
    a.set_title(lbl)
fig.colorbar(im, ax=ax[:3], label="PSD (dB re 1 n.u.$^2$/Hz)")
tt, bp_ref = band_power(ref)[1], band_power(ref)[3]
bp_syn = np.array([band_power(n)[3] for n in noise2])
for b in bp_syn:
    ax[3].plot(tt, b, "C1", lw=0.6, alpha=0.5)
ax[3].plot(tt, bp_syn.mean(axis=0), "C1", lw=2, label="synthetic (Kalman smoother), mean of 8 channels")
ax[3].plot(tt, bp_ref, "k", lw=2, label="real template")
ax[3].set_ylabel(f"{band[0]}-{band[1]} Hz power (dB)")
ax[3].set_title(f"(d) Power of the {band[0]}-{band[1]} Hz band in 1 s windows")
ax[3].set_xlabel("time (s)")
ax[3].grid(True)
ax[3].legend(loc="lower left", ncol=2)
fig.suptitle("The synthetic noises follow the time-varying spectrum of the template", fontsize=14)
plt.show()
r1 = [np.corrcoef(bp_ref, band_power(n)[3])[0, 1] for n in noise1]
r2 = [np.corrcoef(bp_ref, b)[0, 1] for b in bp_syn]
print(f"correlation of the {band[0]}-{band[1]} Hz band power with the template, 8 channels: "
      f"Kalman filter {np.min(r1):.2f} to {np.max(r1):.2f}, Kalman smoother {np.min(r2):.2f} to {np.max(r2):.2f}")

# %% [markdown]
# The single-window spectrograms (a-c) are speckled by the variance of the estimate itself; the band
# power in (d) shows the point: the synthetic channels follow the slow changes of the template (the
# loud start, the peak at 16 s, the drop after 17 s), with correlations of about 0.5 to 0.85
# (printed above). They do not reproduce the fast 1 s fluctuations of the template, which are
# specific to this one record: the synthetic band power varies over a smaller range. A stationary
# AR model would give a flat band power.
#
# ## Average spectra
# Welch PSDs (2 s Hamming windows, 50% overlap) of the template and of the eight synthetic channels
# (thin lines), with the mean of the eight synthetic PSDs (thick), on log-log axes.
#
# What to look for: whether the synthetic PSDs follow the template over the whole band.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 5), sharey=True, layout="constrained")
Pt, f = pwelch(ref, 2 * fs, fs, 2 * fs, fs)
for a, noise, c, name in zip(ax, (noise1, noise2), ("C0", "C1"), ("Kalman filter", "Kalman smoother")):
    P = np.array([pwelch(n, 2 * fs, fs, 2 * fs, fs)[0] for n in noise])
    for p in P:
        a.loglog(f[1:], p[1:], c, lw=0.4, alpha=0.4)
    a.loglog(f[1:], P.mean(axis=0)[1:], c, lw=2, label=f"mean of the 8 synthetic channels ({name})")
    a.loglog(f[1:], Pt[1:], "k", lw=1.5, label="real template")
    a.set_xlim(0.5, fs / 2)
    a.set_xlabel("frequency (Hz)")
    a.set_title(f"Synthetic noise from the {name} AR model")
    a.grid(True, which="both", alpha=0.3)
    a.legend(loc="lower left")
ax[0].set_ylabel("PSD (n.u.$^2$/Hz)")
fig.suptitle("The synthetic noises have the average spectrum of the template", fontsize=14)
plt.show()

# %% [markdown]
# The synthetic channels scatter around their mean, as independent realizations of a random process
# should. The means follow the template above 10 Hz, including the bump around 30 Hz, and the steep
# low-frequency slope of the baseline wander; between 1 and 8 Hz they lie above the template (by up
# to about a factor 5): an AR(12) model cannot fit the dip of the template there. Above 180 Hz (half
# the 360 Hz rate of the template) there is no energy left after the resampling.
#
# ## Tracked AR coefficients
# The first two AR coefficients a1(n) and a2(n) of the 30 s template (360 Hz) estimated by the Kalman
# filter and by the smoother, with the global Yule-Walker values (dotted).
#
# What to look for: the coefficients vary in time (the noise is non-stationary); the filter estimate
# is noisier and lags, the smoother estimate is smoother and uses the whole record.
# %%
t_template = np.arange(M) / fs_template
fig, ax = plt.subplots(2, 1, figsize=(14, 5.5), sharex=True, layout="constrained")
for k, a in enumerate(ax):
    a.plot(t_template, Ahat[k], "C0", lw=0.6, label="Kalman filter")
    a.plot(t_template, Asmoothed[k], "C1", lw=1.5, label="Kalman smoother")
    a.axhline(a0[k + 1], color="k", ls=":", lw=1.2, label="global AR model (Yule-Walker)")
    a.set_ylabel(f"a{k + 1} (no unit)")
    a.set_title(f"AR coefficient a{k + 1}")
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncol=3)
fig.suptitle("The AR coefficients of the template change in time: the smoother tracks them with less noise",
             fontsize=14)
plt.show()

# %% [markdown]
# The global (dotted) values are the averages a stationary model would use; the tracked coefficients
# wander around them, and this time variation gives the changing noise power seen in the
# spectrograms. The filter estimate jumps at the start (the uninformative prior `p0`) and follows
# every local change; the smoother, which also uses the future samples, gives the slow trend.
