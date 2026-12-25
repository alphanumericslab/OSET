"""Adaptive (LMS) noise cancellation of a sinusoidal interference in an ECG: one lag and many lags.

An adaptive line enhancer removes a periodic interference from a signal without a separate
reference: the reference is the signal itself, delayed by a few samples (Widrow et al., 1975). The
delay decorrelates the broadband ECG (whose correlation is short) but not the periodic interference
(whose correlation is infinite), so an adaptive FIR filter driven by the delayed signal can only
predict the interference; its prediction is subtracted (`adaptive_filter_lms`, LMS adaptation with
step size `mu`). The choice of the delay matters, and `adaptive_filter_lms_multi_lag` runs a bank of
cancellers for a range of delays.

What to look for: the start-up transient of the canceller (its weights start at ones) and its
convergence, the ECG after convergence, the interference line removed from the spectrum, and the
output SNR versus the delay in part 2, for the bank of `adaptive_filter_lms_multi_lag` and for
independent cancellers. Try another step size or number of taps.

Reference: B. Widrow, J. R. Glover, J. M. McCool, J. Kaunitz, C. S. Williams, R. H. Hearn,
J. R. Zeidler, E. Dong and R. C. Goodlin, "Adaptive noise cancelling: Principles and applications,"
Proceedings of the IEEE, 63(12):1692-1716, 1975, https://doi.org/10.1109/PROC.1975.10036.

Python twin of matlab/examples/ecg/example_adaptive_filter_lms.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch, randn
from oset.generic import adaptive_filter_lms, adaptive_filter_lms_multi_lag

# %% [markdown]
# ## Data
# The first channel of a two-channel ECG at 128 Hz (sample record ecg_0004, 8.7 s; its amplitude
# unit is not documented, so amplitudes are in the arbitrary units (a.u.) of the record). The SNRs
# are measured on the third quarter of the record (about 4.3-6.5 s), after the convergence of the
# cancellers.
# %%
rec = load_sample("ecg_0004")
fs = rec["fs"]
ECG = rec["data"][0]
N = len(ECG)
n = np.arange(N)
t = n / fs
I = np.arange(int(np.floor(2 * N / 4)) - 1, int(np.ceil(3 * N / 4)))  # MATLAB floor(2N/4):ceil(3N/4)
SignalPower = np.mean(ECG[I] ** 2)

# %% [markdown]
# ## Part 1: one delay
# A 50 Hz sinusoid (amplitude 1.21 a.u.) and white noise (standard deviation 0.1 a.u.) are added;
# the canceller uses a delay of 7 samples (55 ms), 5 taps and a step size of 0.005 a.u.^-2.
# %%
x = ECG + 1.21 * np.sin(2 * np.pi * 50 * n / fs) + 0.1 * randn(1, N).ravel()
delay, taps, mu = 7, 5, 0.005
ECG_estimate, Noise_estimate = adaptive_filter_lms(x, delay, taps, mu)
Initial_SNR = 10 * np.log10(SignalPower / np.mean((x[I] - ECG[I]) ** 2))
AF_SNR = 10 * np.log10(SignalPower / np.mean((ECG[I] - ECG_estimate[I]) ** 2))
print(f"Initial_SNR = {Initial_SNR:.2f} dB, AF_SNR = {AF_SNR:.2f} dB")

# %% [markdown]
# ### Start-up transient and convergence
# (a) The noisy ECG and the original ECG over the whole record. (b) The canceller output and the
# original ECG. (c) The power of the output error (output minus original ECG), averaged over 33
# samples (0.26 s), in dB of a.u.^2, with the power of the added interference and noise (dashed).
#
# What to look for: the weights of the filter start at ones, so the output is wrong during the first
# second or so (the error power in (c) is at or above that of the interference); after about 1.5 s the
# error power has dropped by more than 10 dB and the output follows the original ECG.
# %%
w_avg = 33  # samples of the moving average of the error power (odd, so the average is centered)
err_pow = np.convolve((ECG_estimate - ECG) ** 2, np.ones(w_avg) / w_avg, "same")
noise_pow = np.mean((x - ECG) ** 2)
fig, ax = plt.subplots(3, 1, figsize=(14, 9), layout="constrained")
ax[0].plot(t, x, "b", lw=0.7, label="noisy ECG (ECG + 50 Hz + white noise)")
ax[0].plot(t, ECG, "g", lw=1.2, label="original ECG")
ax[0].set_title("(a) The ECG with the added 50 Hz interference")
ax[1].plot(t, ECG, "g", lw=2, label="original ECG")
ax[1].plot(t, ECG_estimate, "r", lw=1, label="canceller output")
ax[1].set_title("(b) The canceller output: a start-up transient, then the ECG")
ax[2].plot(t, 10 * np.log10(err_pow), "k", lw=1, label="output error power (0.26 s moving average)")
ax[2].axhline(10 * np.log10(noise_pow), color="b", ls="--", label="power of the added interference and noise")
ax[2].set_title("(c) Convergence: the error power drops by more than 10 dB within about 1.5 s")
ax[2].set_ylabel("power (dB re 1 a.u.$^2$)")
for a in ax:
    a.grid(True)
    a.set_xlabel("time (s)")
    a.set_xlim(0, t[-1])
    a.legend(loc="upper right", ncol=2)
for a in ax[:2]:
    a.set_ylabel("amplitude (a.u.)")
    a.margins(y=0.3)  # room for the legends
ax[2].set_ylim(-35, 15)
fig.suptitle(f"LMS canceller, delay {delay} samples, {taps} taps, mu = {mu}", fontsize=14)

# %% [markdown]
# ### After convergence
# The SNR printed above (third quarter of the record) is that of the converged canceller.
#
# A 2-beat zoom (5-6.6 s): the noisy ECG, the original ECG and the canceller output.
#
# What to look for: the output lies on the original ECG; the remaining error is mostly the added
# white noise, which is broadband and cannot be predicted from the delayed reference.
# %%
zoom = (t >= 5) & (t <= 6.6)
plt.figure(figsize=(14, 4.5), layout="constrained")
plt.plot(t[zoom], x[zoom], color="0.6", lw=1, label="noisy ECG")
plt.plot(t[zoom], ECG[zoom], "g", lw=2.5, label="original ECG")
plt.plot(t[zoom], ECG_estimate[zoom], "r", lw=1.2, label="canceller output")
plt.grid(True)
plt.xlabel("time (s)")
plt.ylabel("amplitude (a.u.)")
plt.margins(y=0.2)
plt.legend(loc="upper right", ncol=3)
plt.title(f"After convergence the output follows the ECG (output SNR {AF_SNR:.1f} dB, input {Initial_SNR:.1f} dB)")

# %% [markdown]
# ### Spectra
# Welch power spectral densities (256-sample Hamming windows, 50% overlap, 256-point DFT: a
# resolution of 0.5 Hz) of the noisy ECG, the canceller output and the original ECG, in dB of
# a.u.^2/Hz, after the convergence (from 2 s to the end).
#
# What to look for: the 50 Hz line of the noisy ECG (about 45 dB above the ECG spectrum) is lowered by
# more than 35 dB, close to the ECG; below about 25 Hz, where the ECG power is, the output follows
# the original ECG, and above it the output keeps (between 25 and 48 Hz even slightly raises) the
# white-noise floor of the noisy ECG: broadband noise cannot be predicted from the delayed reference.
# %%
conv = t >= 2  # after the convergence
plt.figure(figsize=(14, 4.5), layout="constrained")
for sig, lbl, style in ((x, "noisy ECG", "b"), (ECG_estimate, "canceller output", "r"), (ECG, "original ECG", "g")):
    p, f = pwelch(sig[conv], 256, 128, 256, fs)
    plt.plot(f, 10 * np.log10(p), style, lw=1.2, label=lbl)
plt.axvline(50, color="k", ls=":", lw=1, label="50 Hz")
plt.grid(True)
plt.xlim(0, fs / 2)
plt.xlabel("frequency (Hz)")
plt.ylabel("PSD (dB re 1 a.u.$^2$/Hz)")
plt.legend(loc="lower left", ncol=4)
plt.title("After convergence the canceller lowers the 50 Hz line by more than 35 dB")

# %% [markdown]
# ## Part 2: a range of delays
# A 37 Hz interference (amplitude 1.21 a.u.) and a weaker white noise (standard deviation 0.01 a.u.);
# delays from 5 to 30 samples (39-234 ms), 10 taps and a step size of 0.01 a.u.^-2.
# `adaptive_filter_lms_multi_lag` runs one filter per delay, but the filters are not independent: at
# each sample the delay with the smallest residual is selected and its residual updates all the
# filters. For comparison, the same delays are also run as independent cancellers
# (`adaptive_filter_lms`, one call per delay).
# %%
x2 = ECG + 1.21 * np.sin(2 * np.pi * 37 * n / fs) + 0.01 * randn(1, N).ravel()
min_delay, max_delay, taps2, mu2 = 5, 30, 10, 0.01
delays = np.arange(min_delay, max_delay + 1)
ECG_estimates, Noise_estimates = adaptive_filter_lms_multi_lag(x2, min_delay, max_delay, taps2, mu2)
Initial_SNR2 = 10 * np.log10(SignalPower / np.mean((x2[I] - ECG[I]) ** 2))
AF_SNR2 = 10 * np.log10(SignalPower / np.mean((ECG[I, None] - ECG_estimates[I, :]) ** 2, axis=0))  # per lag
single_SNR2 = np.array([10 * np.log10(SignalPower / np.mean((ECG[I] - adaptive_filter_lms(x2, d, taps2, mu2)[0][I]) ** 2))
                        for d in delays])  # independent cancellers, one per delay
best = int(np.argmax(AF_SNR2))
best_single = int(np.argmax(single_SNR2))
print(f"Initial_SNR2 = {Initial_SNR2:.2f} dB")
print(f"bank (adaptive_filter_lms_multi_lag): {AF_SNR2.min():.1f} to {AF_SNR2.max():.1f} dB, "
      f"best delay {delays[best]} samples")
print(f"independent cancellers (adaptive_filter_lms): {single_SNR2.min():.1f} to {single_SNR2.max():.1f} dB, "
      f"best delay {delays[best_single]} samples")

# %% [markdown]
# ### Output SNR versus the delay
# The output SNR (third quarter of the record) of each delay of the bank (stems) and of independent
# cancellers with the same delay, taps and step size (line), with the input SNR (dashed) and the
# best delay of each (circled).
#
# What to look for: every independent canceller improves the SNR by about 10 dB, almost whatever the
# delay (any delay beyond the short correlation of the ECG works, and 10 taps can reproduce any phase
# of the 37 Hz line). The columns of the bank do much worse and vary with the delay: each filter is
# updated with the residual of whichever delay wins at each sample, not with its own residual, so it
# does not converge to its own optimum and leaves part of the interference in its output (up to about
# half of its amplitude at the shortest delays). The outputs of the bank are therefore not those of
# independent cancellers; the bank is a way to cancel the interference when the best delay is
# unknown, and its best column (circled) is the one to use.
# %%
plt.figure(figsize=(14, 5), layout="constrained")
plt.stem(delays, AF_SNR2, linefmt="C0-", markerfmt="C0o", basefmt=" ", label="bank (adaptive_filter_lms_multi_lag)")
plt.plot(delays, single_SNR2, "C3.-", lw=1.5, label="independent cancellers (adaptive_filter_lms)")
plt.axhline(Initial_SNR2, color="k", ls="--", label=f"input SNR ({Initial_SNR2:.1f} dB)")
plt.plot(delays[best], AF_SNR2[best], "o", ms=14, mfc="none", mec="C0", mew=2, label=f"best delay of the bank ({delays[best]})")
plt.plot(delays[best_single], single_SNR2[best_single], "o", ms=14, mfc="none", mec="C3", mew=2,
         label=f"best independent delay ({delays[best_single]})")
plt.grid(True)
plt.xlabel("reference delay (samples, 1 sample = 7.8 ms)")
plt.ylabel("output SNR (dB)")
plt.ylim(min(Initial_SNR2, AF_SNR2.min()) - 2, single_SNR2.max() + 9)
plt.legend(loc="upper left", ncol=2)
plt.title("Output SNR versus the delay: independent cancellers gain about 10 dB at any delay")
plt.show()
