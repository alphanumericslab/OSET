r"""Instantaneous frequency tracking with the IFM correlator: synthetic FM signals and the ECG heart rate.

The instantaneous frequency of a narrowband component is the rate at which its phase advances. The
IFM (instantaneous frequency measurement) correlator measures it as in the delay-line discriminators
of radar receivers: the signal is mixed down to complex baseband around a reference frequency
$f_0$ (a local oscillator and lowpass filters of bandwidth `BW`), so that the baseband
$z(n)$ rotates at the deviation $f_x - f_0$; the product of the baseband with its delayed copy,
$z(n + \tau) z^*(n)$, has the phase $2\pi (f_x - f_0)\tau$, whatever the amplitude. After a
lowpass smoothing, $\angle\{z(n + \tau) z^*(n)\}/(2\pi\tau)$ gives the deviation.
`ifm_correlator` forms the real and imaginary parts of the lag product from squared sums and
differences only (square-law detection) and returns $f_0 - f_x$ (normalized by the sampling
frequency); the instantaneous frequency in Hz is $(f_0 - f)\,f_s$. Its help points to J. Tsui and
C.-H. Cheng, Digital Techniques for Wideband Receivers, 3rd ed., SciTech Publishing, 2016, for the
discriminator principle. A typical biosignal use is tracking the exact powerline frequency or a
quasi-periodic rhythm.

The bandwidth `BW` sets a bias/variance trade-off: it must pass the frequency excursions of the
component (a narrow band attenuates the baseband when the deviation exceeds it, and smooths the
frequency trajectory), while every extra Hz lets in more noise. The lag `tau` (samples) sets the
unambiguous range $|f_0 - f_x| < f_s/(2\tau)$.

This example tracks a synthetic frequency-modulated sinusoid with a known instantaneous frequency
(fs = 500 Hz, 30 Hz +/- 3 Hz at 0.5 Hz) in uniform white noise, measures the error versus the SNR
and the bandwidth, compares it with the phase derivative of the complex baseband, and tracks the
heart rate of a real ECG (the fundamental of the beat rate) against the RR intervals of its R-peaks.

Python twin of matlab/examples/generic/example_ifm_correlator.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng
from oset.generic.time_frequency import ifm_correlator

# %% [markdown]
# ## A synthetic FM signal with a known instantaneous frequency
# The instantaneous frequency is $f_x(t) = 30 + 3 \sin(2\pi\, 0.5\, t)$ Hz; uniform white noise is
# scaled to the wanted signal to noise ratio (SNR). The first and last second are excluded from the
# error measures (transients of the zero-phase filters).
# %%
rng(1)
fs = 500.0                                   # sampling frequency (Hz)
n = int(20 * fs)                             # 20 s
t = np.arange(n) / fs
f_true = 30 + 3 * np.sin(2 * np.pi * 0.5 * t)  # instantaneous frequency (Hz)
s = np.cos(2 * np.pi * np.cumsum(f_true) / fs)  # unit-amplitude FM signal (power 1/2)
u = rand(1, n).ravel() - 0.5                 # uniform white noise of variance 1/12
valid = (t >= 1) & (t < t[-1] - 1)           # samples used in the error measures
f0, BW, tau = 30.0, 4.0, 3                   # reference (Hz), bandwidth (Hz), lag (samples)


def noisy(snr_db):
    """The FM signal in white noise at the given SNR (dB)."""
    return s + u * np.sqrt(0.5 / 10 ** (snr_db / 10) * 12)


def ifm_hz(x, bw=BW):
    """Instantaneous frequency (Hz) estimated by ifm_correlator."""
    return f0 - ifm_correlator(x, f0 / fs, bw / fs, tau) * fs


def rms_error(f_est):
    return np.sqrt(np.mean((f_est - f_true)[valid] ** 2))


# %% [markdown]
# ### Figure 1: tracking at 10 dB SNR
# What to look for: the estimate follows the true instantaneous frequency over the 20 s; the error
# (bottom) is a small noise around zero, except in the filter transients at both ends (shaded).
# %%
x10 = noisy(10)
f10 = ifm_hz(x10)
print(f"RMS error at 10 dB SNR (BW = {BW:g} Hz, tau = {tau} samples): {rms_error(f10):.3f} Hz")
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 7), layout="constrained")
ax[0].plot(t, f10, color="C0", linewidth=0.8, label="IFM estimate")
ax[0].plot(t, f_true, "k--", linewidth=1.5, label="true instantaneous frequency")
ax[0].set_ylabel("Frequency (Hz)")
ax[0].set_ylim(25, 35)
ax[1].plot(t, f10 - f_true, color="C0", linewidth=0.8)
ax[1].set_ylabel("Error (Hz)")
ax[1].set_ylim(-2, 2)
ax[1].set_xlabel("Time (s)")
for a in ax:
    a.axvspan(0, 1, color="0.85")
    a.axvspan(t[-1] - 1, t[-1], color="0.85")
    a.grid(True)
ax[0].legend(loc="upper right")
fig.suptitle(f"Figure 1. IFM tracking of an FM sinusoid at 10 dB SNR (f0 = {f0:g} Hz, BW = {BW:g} Hz); "
             "shaded: filter transients")

# %% [markdown]
# ### Figure 2: the error versus the SNR
# What to look for: the RMS error falls by a factor of 2 to 3 for every 10 dB of SNR, from 0.37 Hz at
# 0 dB to 0.06 Hz at 20 dB; above 25 dB it levels off at about 0.045 Hz, the bias of the 4 Hz
# smoothing, which noise no longer dominates.
# %%
snrs = np.arange(-5, 35, 5)
rms_snr = np.array([rms_error(ifm_hz(noisy(v))) for v in snrs])
print("RMS error (Hz) per SNR (dB):", dict(zip(snrs.tolist(), np.round(rms_snr, 3).tolist())))
fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
ax.semilogy(snrs, rms_snr, "o-")
ax.set_xlabel("SNR (dB)")
ax.set_ylabel("RMS error (Hz)")
ax.grid(True, which="both")
ax.set_title(f"Figure 2. RMS error of the IFM estimate versus SNR (BW = {BW:g} Hz)")

# %% [markdown]
# ### Figure 3: the bandwidth trade-off
# What to look for: a bandwidth below the 3 Hz excursion of the frequency gives a large error (bias:
# the baseband is attenuated where the deviation exceeds the band, and the trajectory is smoothed);
# a wide bandwidth lets in more noise (variance), most at low SNR. The best bandwidth, 2 to 4 Hz
# here (2 Hz at 0 dB, 4 Hz at 10 and 20 dB), is near the frequency excursion.
# %%
bws = np.array([0.5, 1, 2, 4, 8, 16])
fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
for v in (0, 10, 20):
    xv = noisy(v)
    ax.loglog(bws, [rms_error(ifm_hz(xv, b)) for b in bws], "o-", label=f"SNR {v} dB")
ax.axvline(3, color="k", linestyle=":", label="frequency excursion (3 Hz)")
ax.set_xlabel("Bandwidth BW (Hz)")
ax.set_ylabel("RMS error (Hz)")
ax.legend()
ax.grid(True, which="both")
ax.set_title("Figure 3. RMS error versus the bandwidth of the IFM correlator")

# %% [markdown]
# ### Figure 4: comparison with the phase derivative of the baseband
# The usual alternative is the derivative of the unwrapped phase of the complex (analytic) baseband:
# here the same mix-down and the same lowpass filter (BW, zero-phase) are used, and the phase is
# differentiated sample by sample instead of through the smoothed lag product.
# What to look for: on the same data and the same band, the phase derivative is about five times
# noisier (RMS error 0.61 Hz against 0.12 Hz): the IFM correlator smooths the lag product before
# taking its angle, which averages the phase noise out.
# %%
lo = np.exp(-2j * np.pi * f0 * np.arange(n) / fs)  # local oscillator
z = lp_filter_zero_phase(x10 * lo.real, BW / fs) + 1j * lp_filter_zero_phase(x10 * lo.imag, BW / fs)
f_phase = f0 + np.concatenate([[np.nan], np.diff(np.unwrap(np.angle(z)))]) * fs / (2 * np.pi)
rms_phase = np.sqrt(np.nanmean((f_phase - f_true)[valid] ** 2))
print(f"RMS error at 10 dB SNR: IFM {rms_error(f10):.3f} Hz, phase derivative {rms_phase:.3f} Hz")
zoom = (t >= 5) & (t < 9)
fig, ax = plt.subplots(figsize=(14, 5), layout="constrained")
ax.plot(t[zoom], f_phase[zoom], color="C1", linewidth=0.8, label="phase derivative of the baseband")
ax.plot(t[zoom], f10[zoom], color="C0", linewidth=1.5, label="IFM estimate")
ax.plot(t[zoom], f_true[zoom], "k--", linewidth=1.5, label="true")
ax.set_ylim(20, 40)
ax.set_xlabel("Time (s)")
ax.set_ylabel("Frequency (Hz)")
ax.legend(loc="upper right")
ax.grid(True)
ax.set_title("Figure 4. IFM correlator and phase-derivative estimate at 10 dB SNR (4 s shown)")

# %% [markdown]
# ## Real data: the heart rate of an ECG
# Lead II of a PTB record (60 s, 1 kHz, baseline removed). The heart rate is the fundamental frequency
# of the ECG, about 1 Hz here: the reference is $f_0$ = 1 Hz, the bandwidth 0.2 Hz (above the
# heart rate changes and below the 1 Hz spacing of the harmonics) and the lag 250 samples (0.25 s;
# range +/-2 Hz). The reference heart rate is $1/RR$ of the R-peaks detected by `peak_det_likelihood`,
# interpolated between the beats.
# %%
rec = load_sample("ecg_0011")
fs_ecg = rec["fs"]
ecg = rec["data"][1]
ecg = ecg - lp_filter_zero_phase(ecg, 0.5 / fs_ecg)
t_ecg = np.arange(len(ecg)) / fs_ecg
_, _, peaks, _ = peak_det_likelihood(np.atleast_2d(ecg), fs_ecg)
peaks = np.asarray(peaks, dtype=int).ravel()
hr_rr = np.interp(t_ecg, (peaks[1:] + peaks[:-1]) / 2 / fs_ecg, fs_ecg / np.diff(peaks))  # Hz
hr_ifm = 1.0 - ifm_correlator(ecg, 1.0 / fs_ecg, 0.2 / fs_ecg, 250) * fs_ecg
v_ecg = (t_ecg >= 3) & (t_ecg < t_ecg[-1] - 3)
print(f"ECG: RMS difference between the IFM and the RR heart rates: "
      f"{60 * np.sqrt(np.mean((hr_ifm - hr_rr)[v_ecg] ** 2)):.2f} beats/min "
      f"(heart rate SD {60 * np.std(hr_rr[v_ecg]):.2f} beats/min)")

# %% [markdown]
# ### Figure 5: the ECG heart rate
# What to look for: the IFM estimate (blue) follows the changes of the heart rate given by the RR
# intervals (black), 56 to 64 beats/min, with an RMS difference of 0.76 beats/min against a heart
# rate SD of 1.74 beats/min; it is smoother, as it averages over a few beats (the 0.2 Hz bandwidth),
# and misses part of the beat-to-beat peaks.
# %%
fig, ax = plt.subplots(figsize=(14, 5), layout="constrained")
ax.plot(t_ecg[v_ecg], 60 * hr_ifm[v_ecg], color="C0", linewidth=1.5, label="IFM correlator (f0 = 1 Hz, BW = 0.2 Hz)")
ax.plot(t_ecg[v_ecg], 60 * hr_rr[v_ecg], "k", linewidth=1, label="1/RR of the R-peaks")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Heart rate (beats/min)")
ax.legend(loc="upper right")
ax.grid(True)
ax.set_title("Figure 5. Heart rate of a 60-s ECG (lead II): IFM correlator versus RR intervals")
plt.show()
