"""Robust instantaneous phase and frequency of an EEG alpha rhythm by randomized narrowband filters,
the SNR of the analytic signal, and Kalman smoothing of the average instantaneous frequency.

How reliable is the instantaneous phase of an EEG rhythm? In the statistical framework of Sameni
and Seraj [2], the analytic signal of a narrowband EEG component is a deterministic part (the
rhythm, of envelope A) plus a random part (the background activity that falls in the same band and
the arbitrary details of the filter, of variance sigma^2). The ratio of the two, the SNR of the
analytic signal, sets the statistics of the phase: at a high SNR the phase is close to that of the
rhythm, and as the SNR drops its distribution widens towards a uniform one, which is why the phase
of the low-amplitude epochs of the EEG is unreliable [1, 2]. The deterministic part and sigma^2
are not observed; [2] estimates them by Monte Carlo, with an ensemble of analytic signals obtained
from slightly randomized versions of the same narrowband filter:

* dithering: a small noise limited to the band is added to the signal;
* center frequency randomization;
* bandwidth randomization;
* all of them together.

The ensemble mean estimates the deterministic part, the spread of the ensemble estimates sigma^2,
and their ratio is an SNR of the analytic signal at every sample. The average instantaneous
frequency of the ensemble is then smoothed by a Kalman smoother with a random-walk model
(`tf_filter_kalman`) whose observation noise is the ensemble variance: the smoother trusts the
frequency where the ensemble agrees and bridges the epochs where it does not. Finally the alpha
rhythm is tracked by a resonator (AR) Kalman model (`notch_filter_kalman_ar`), another estimate of
the rhythm.

What to look for: the SNR of the analytic signal follows the envelope of the alpha band and drops
in its low-amplitude epochs, where the ensemble frequencies spread; the Kalman smoother follows the
frequency where the SNR is high and smooths over the low-SNR epochs. Try more iterations (`Itr`),
larger randomizations (`bw_base_dev`, `f0_dev`) or a wider bandwidth (`bw_base`).

References:

1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
   brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
   https://doi.org/10.1088/1361-6579/aa5bba
2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
   phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
   pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1

Python twin of matlab/examples/eeg/example_eeg_phase_snr.m (sample record eeg_0001, 250 Hz).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import hilbert

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import filtfilt, prctile, rand, randn
from oset.generic.filters import bp_filter_complex_ma, notch_filter_kalman_ar, tf_filter_kalman
from oset.generic.quantization import mround

# %% [markdown]
# ## Parameters and data
# 37 s of the single-channel EEG eeg_0001 (250 Hz; its amplitude unit is not documented, so the
# amplitudes are in arbitrary units, a.u.). The narrowband filter is `bp_filter_complex_ma` (a cascade
# of 6 moving averages applied to the frequency-shifted signal) at 10 Hz with a null-to-null bandwidth
# `bw_base` of 2 Hz: its -3 dB passband is about 10 $\pm$ 0.2 Hz. The ensemble has `Itr` = 10 randomized
# filters; the randomizations are small: a dither of standard deviation $10^{-4}$ a.u., center
# frequency offsets of at most $10^{-6}$ Hz and bandwidths widened by up to 0.1 Hz (the parameters of
# the legacy example). The first and last 3.5 s (filter transients) are removed.
# %%
rec = load_sample("eeg_0001")
fs = rec["fs"]
f0, f0_dev = 10, 1e-6                         # alpha rhythm and its center frequency deviation (Hz)
bw_base, bw_base_dev = 2.0, 0.1               # null-to-null bandwidth and its deviation (Hz)
dither_std, order, Itr = 1.0e-4, 6, 10        # dither SD (a.u.), moving averages, filters
transient = int(mround(3.5 * fs))
s = rec["data"][0, int(mround(10 * fs)) - 1:int(mround(47 * fs))]
N = len(s)


# %% [markdown]
# ## Reference narrowband signal
# The alpha band filtered with the unperturbed filter, and its analytic signal (Hilbert transform).
# %%
def bp(x, fc, bw):
    """The band of x around fc (Hz) with null-to-null bandwidth bw (Hz)."""
    return np.ravel(bp_filter_complex_ma(x, fc / fs, bw / fs, order))


s_BP = bp(s, f0, bw_base)
s_a = hilbert(s_BP)

# %% [markdown]
# ## Randomized filters
# For each iteration: a dithered, a frequency-randomized, a bandwidth-randomized and a fully
# randomized analytic signal. A change of the filter acts on the EEG like an additive noise in the
# band; its effective power, relative to the band power of a white noise, is measured on a white noise
# `n0` filtered by the perturbed and the unperturbed filters. The bandwidth enters the filter through
# its integer moving-average length round(2 fs / bw), so a draw within about 0.004 Hz of 2 Hz gives the
# unperturbed filter: a zero effective power, and a 0/0 that the SNR below leaves out (nanmean).
# %%
xx_dith, xx_f, xx_bw, xx_all = (np.zeros((Itr, N), dtype=complex) for _ in range(4))
ph, freq = np.zeros((Itr, N)), np.zeros((Itr, N))
bw, f = np.zeros(Itr), np.zeros(Itr)
effective_power_bw, effective_power_all = np.zeros(Itr), np.zeros(Itr)
n0 = randn(1, N).ravel()
n0_band_limited = hilbert(bp(n0, f0, bw_base))
n0_var = np.var(n0_band_limited, ddof=1)
for k in range(Itr):
    dither = bp(randn(1, N).ravel(), f0, bw_base)
    dither = dither_std * dither / np.std(dither, ddof=1)
    xx_dith[k] = hilbert(bp(s, f0, bw_base) + dither)
    bw[k] = bw_base + bw_base_dev * rand()                 # only wider deviations
    f[k] = f0 + f0_dev * (2 * rand() - 1)
    xx_f[k] = hilbert(bp(s, f[k], bw_base))                # center frequency randomization
    noise_bw = hilbert(bp(n0, f0, bw[k])) - n0_band_limited
    noise_all = hilbert(bp(n0, f[k], bw[k])) - n0_band_limited
    xx_bw[k] = hilbert(bp(s, f0, bw[k]))                   # bandwidth randomization
    xx_all[k] = hilbert(bp(s, f[k], bw[k]) + dither)       # all randomizations
    effective_power_bw[k] = np.var(noise_bw, ddof=1) / n0_var
    effective_power_all[k] = np.var(noise_all, ddof=1) / n0_var
    ph[k] = np.unwrap(np.arctan2(xx_all[k].imag, xx_all[k].real))
    freq[k] = fs * np.diff(np.concatenate([[ph[k, 0]], ph[k]])) / (2 * np.pi)   # instantaneous frequency (Hz)

# %% [markdown]
# ## Ensemble statistics
# The mean instantaneous frequency of the ensemble and its standard deviation at each sample, on the
# steady-state part (30 s).
# %%
keep = slice(transient, N - transient)  # the steady-state part
s, s_BP, s_a = s[keep], s_BP[keep], s_a[keep]
ph, freq = ph[:, keep], freq[:, keep]
freq_mean = freq.mean(axis=0)               # Hz
freq_std = np.std(freq, axis=0, ddof=1)     # Hz

# %% [markdown]
# ## SNR of the analytic signal
# For each randomization, the power of the deterministic part, $|\bar{x}_a|^2/2$ (the ensemble mean
# $\bar{x}_a$, or the unperturbed analytic signal), over the power of the random part: the variance of
# the ensemble around it, normalized by the effective power of the randomization and corrected for the
# dither power. The four normalizations differ, so the four SNRs have different levels (tens of dB
# apart); what they share is their variation in time.
# %%
xx_dith = xx_dith[:, keep]
xx_dith_mean = xx_dith.mean(axis=0)
snr_dith = 10 * np.log10((np.abs(xx_dith_mean) ** 2 / 2) / (np.var(xx_dith - xx_dith_mean, axis=0, ddof=1)
                                                             - dither_std ** 2 / 2))
xx_f = xx_f[:, keep]
xx_f_mean = xx_f.mean(axis=0)
snr_f = 10 * np.log10((np.abs(xx_f_mean) ** 2 / 2) / np.nanvar((xx_f - xx_f_mean) / n0_var, axis=0, ddof=1))
xx_bw = xx_bw[:, keep]
with np.errstate(invalid="ignore"):          # 0/0 for the draws that give the unperturbed filter
    noise_bw_normalized = (xx_bw - s_a) / np.sqrt(effective_power_bw)[:, None]
snr_bw = 10 * np.log10((np.abs(s_a) ** 2 / 2) / np.nanmean(np.abs(noise_bw_normalized) ** 2, axis=0))
xx_all = xx_all[:, keep]
xx_all_mean = xx_all.mean(axis=0)
noise_all_normalized = (xx_all - s_a) / np.sqrt(effective_power_all)[:, None]
snr_all = 10 * np.log10((np.abs(xx_all_mean) ** 2 / 2) / (np.nanmean(np.abs(noise_all_normalized) ** 2, axis=0)
                                                          - dither_std ** 2 / 2))

# %% [markdown]
# ## Kalman smoothing of the instantaneous frequency
# The average instantaneous frequency is the observation of a random walk, $f(n+1) = f(n) + v(n)$, with
# an observation noise variance R(n) equal to the ensemble variance (the ensemble SD smoothed by a
# 50-sample, 0.2-s moving average applied forward and backward, then squared),
# and two process noise variances Q, $10^{-5}$ and $10^{-3}$ Hz$^2$ per sample: the larger one follows
# faster frequency changes. The resonator Kalman model of `notch_filter_kalman_ar` tracks the 10 Hz
# rhythm in the band-limited signal (process noise variance Q = 1 a.u.$^2$, observation noise variance
# R fixed at 1000 times the variance of the band: with `gamma` = 1, R is not adapted and the 3-s
# adaptation window has no effect); the rhythm is the band minus the output of the notch.
# %%
wlen = 50
R = filtfilt(np.ones(wlen), [wlen], freq_std) ** 2
ys = tf_filter_kalman(freq_mean, 1, [1, -1], 1e-5, R, None, mround(0.5 * fs))[1]  # 0.5 s innovation monitoring window
ys2 = tf_filter_kalman(freq_mean, 1, [1, -1], 1e-3, R, None, mround(0.5 * fs))[1]
y1, y2 = notch_filter_kalman_ar(s_BP, f0, fs, 3, 1, 1000 * np.var(s_BP, ddof=1), 1)[:2]  # gamma = 1: fixed R

# %% [markdown]
# ## Figure 1: the alpha band and its envelope
# The EEG over the 30 s of the steady state (top) and its 10 Hz band (blue) with the envelope of the
# band, the modulus of the analytic signal (black, bottom). The band is narrow ($\pm$0.2 Hz), so it
# holds a small part of the EEG power (RMS ratio printed). The alpha rhythm waxes and wanes; the
# low-amplitude epochs, where the envelope is below its 20th percentile, are shaded in red in all the
# figures.
# %%
t = np.arange(len(s)) / fs
env = np.abs(s_a)                          # envelope of the band (a.u.)
low = env <= prctile(env, 20)              # low-amplitude epochs


def shade(a, mask, tt):
    """Shade the runs of mask on the time axis tt (s) of the axes a."""
    d = np.diff(np.concatenate([[0], mask.astype(int), [0]]))
    for s0, s1 in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1):
        a.axvspan(tt[s0], tt[s1], color="r", alpha=0.15, linewidth=0)


print(f"RMS of the 10 Hz band / RMS of the EEG (mean removed): {np.std(s_BP, ddof=1) / np.std(s, ddof=1):.3f}")
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 5.6), constrained_layout=True)
ax[0].plot(t, s - s.mean(), color="0.4", linewidth=0.5)
ax[0].set_title("EEG (mean removed)")
ax[1].plot(t, s_BP, color="tab:blue", linewidth=0.5, label="10 Hz band")
ax[1].plot(t, env, "k", label="envelope")
ax[1].set_title("The 10 Hz band and its envelope; low-amplitude epochs shaded")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
ax[1].set_xlabel("Time (s)")
for a in ax:
    shade(a, low, t)
    a.set_ylabel("Amplitude (a.u.)")
    a.grid(True)
plt.show()

# %% [markdown]
# ## Figure 2: the ensemble of instantaneous frequencies
# The instantaneous frequencies of the 10 randomized analytic signals (grey) and their mean (black,
# top), and the standard deviation of the ensemble at each sample (bottom, logarithmic scale). The
# randomizations are small, so the ensemble is tight (hundredths of a Hz), but its spread is several
# times larger in the low-amplitude epochs than elsewhere (medians printed): there, filters that are
# equally acceptable give different frequencies, the signature of a low SNR.
# %%
print(f"SD of the ensemble frequencies: median {np.median(freq_std[low]):.4f} Hz in the low-amplitude epochs, "
      f"{np.median(freq_std[~low]):.4f} Hz elsewhere")
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 5.6), constrained_layout=True)
ax[0].plot(t, freq.T, color="0.75", linewidth=1.5)
ax[0].plot(t, freq_mean, "k", linewidth=1)
ax[0].set_ylim(f0 - 1.5, f0 + 1.5)
ax[0].set_ylabel("Frequency (Hz)")
ax[0].set_title(f"Instantaneous frequency of the {Itr} randomized filters (grey) and their mean (black)")
ax[1].semilogy(t, freq_std, "k")
ax[1].set_ylabel("SD (Hz)")
ax[1].set_title("Standard deviation of the ensemble frequencies")
ax[1].set_xlabel("Time (s)")
for a in ax:
    shade(a, low, t)
    a.grid(True)
plt.show()

# %% [markdown]
# ## Figure 3: the SNR of the analytic signal follows the envelope
# The SNR of the analytic signal for each randomization (dB, left) and its relation to the envelope of
# the band for the full randomization (right; one dot per 10 samples). The four SNR curves are offset
# from each other by their normalizations but rise and fall together, with the envelope: the SNR of
# the analytic signal is a sample-by-sample measure of the reliability of the phase, low in the
# low-amplitude epochs (correlations with the envelope in dB printed).
# %%
env_db = 20 * np.log10(env)
for name, v in (("dithering", snr_dith), ("center frequency", snr_f), ("bandwidth", snr_bw), ("all", snr_all)):
    ok = np.isfinite(v)
    print(f"SNR ({name}): median {np.median(v[ok]):.1f} dB; correlation with the envelope (dB) "
          f"{np.corrcoef(v[ok], env_db[ok])[0, 1]:.2f}")
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), width_ratios=[2.2, 1], constrained_layout=True)
for v, name in ((snr_dith, "dithering"), (snr_f, "center frequency"), (snr_bw, "bandwidth"), (snr_all, "all")):
    ax[0].plot(t, v, linewidth=0.8, label=name)
shade(ax[0], low, t)
ax[0].set_xlabel("Time (s)")
ax[0].set_ylabel("SNR (dB)")
ax[0].set_title("SNR of the analytic signal for each randomization")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
ax[1].plot(env_db[::10], snr_all[::10], ".", markersize=3, color="tab:red")
ax[1].set_xlabel("Envelope (dB re 1 a.u.)")
ax[1].set_ylabel("SNR, all randomizations (dB)")
ax[1].set_title("SNR versus envelope")
for a in ax:
    a.grid(True)
plt.show()

# %% [markdown]
# ## Figure 4: Kalman smoothing of the instantaneous frequency
# The mean instantaneous frequency of the ensemble (grey) and its Kalman-smoothed versions with the
# process noise variances $10^{-5}$ (red) and $10^{-3}$ Hz$^2$ (blue). Where the ensemble variance (the
# observation noise of the smoother) is small, both follow the mean frequency; in the low-amplitude
# epochs, where it is large, the smoother relies on its random-walk model and bridges the frequency
# excursions, more so with the smaller process noise.
# %%
fig, ax = plt.subplots(figsize=(14, 4), constrained_layout=True)
ax.plot(t, freq_mean, color="0.6", linewidth=1.5, label="ensemble mean")
ax.plot(t, np.ravel(ys), "r", linewidth=1.5, label="Kalman smoother, Q = 1e-5 Hz²")
ax.plot(t, np.ravel(ys2), "b", linewidth=1, label="Kalman smoother, Q = 1e-3 Hz²")
shade(ax, low, t)
ax.set_ylim(f0 - 1.5, f0 + 1.5)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Frequency (Hz)")
ax.set_title("Instantaneous frequency of the alpha rhythm")
ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
ax.grid(True)
plt.show()

# %% [markdown]
# ## Figure 5: tracking the rhythm with a resonator Kalman model
# The 10 Hz band (grey) and the rhythm tracked by the resonator model of `notch_filter_kalman_ar`, by
# the Kalman filter (causal, red) and by the smoother (black), over 3 s (top), and the tracking errors,
# the band minus the tracked rhythm, over the 30 s (bottom). Both follow the band closely. The error of
# the causal filter, a few percent of the band, is proportional to the rhythm (it follows the envelope
# of Figure 1): a small lag and amplitude error of the causal estimate. The smoother, which also uses the
# future samples, has an error more than ten times smaller (RMS errors printed, relative to the RMS of
# the band).
# %%
print(f"RMS tracking error / RMS of the band: {np.std(y1, ddof=1) / np.std(s_BP, ddof=1):.3f} (filter), "
      f"{np.std(y2, ddof=1) / np.std(s_BP, ddof=1):.3f} (smoother)")
zoom = (t >= 10) & (t < 13)
fig, ax = plt.subplots(2, 1, figsize=(14, 5.6), constrained_layout=True)
ax[0].plot(t[zoom], s_BP[zoom], color="0.6", linewidth=3, label="10 Hz band")
ax[0].plot(t[zoom], (s_BP - y1)[zoom], "r", label="resonator, Kalman filter")
ax[0].plot(t[zoom], (s_BP - y2)[zoom], "k", label="resonator, Kalman smoother")
ax[0].set_title("The alpha rhythm tracked by the resonator Kalman model (3 s)")
ax[0].set_xlabel("Time (s)")
ax[1].plot(t, y1, "r", linewidth=0.6, label="Kalman filter")
ax[1].plot(t, y2, "k", linewidth=0.6, label="Kalman smoother")
shade(ax[1], low, t)
ax[1].set_title("Tracking error: band minus tracked rhythm")
ax[1].set_xlabel("Time (s)")
for a in ax:
    a.set_ylabel("Amplitude (a.u.)")
    a.legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
    a.grid(True)
plt.show()
