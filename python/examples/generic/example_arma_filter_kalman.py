r"""Kalman filter and smoother based on an AR(12) model of the ECG: baseline wander estimation.

An autoregressive (AR) model $x(n) = -\sum_{k=1}^{p} a_k x(n-k) + w(n)$ describes a signal as the
output of an all-pole filter driven by white noise $w(n)$. Written in state-space form, it can be
used in a Kalman filter. `arma_filter_kalman` runs the Kalman filter and smoother of an ARMA
model $b/a$ (model error variance `q`) observed in additive noise (variance `r`). In this legacy
example, an AR(12) model is fitted to the ECG by least squares and the observation noise variance
is set deliberately large (50 times the power of the ECG outside the 4-25 Hz band): the filter then
trusts the model only for the slow, high-power components of the signal, so that its outputs
follow the baseline wander. Subtracting them from the ECG removes the baseline; the broadband noise
is not removed.

What to look for: what the filter and smoother outputs really are: slow estimates that follow the
baseline of the ECG, so that the "denoised" signals are baseline-removed ECGs (the noise above
1 Hz is not reduced); their spectra differ from the ECG spectrum only below about 1 Hz. The
frequency response of the AR(12) model is a smooth lowpass that follows the overall slope of the
ECG spectrum, not its individual peaks. Try a smaller factor than 50 (the outputs then follow more
of the ECG itself) or another model order `p`. The amplitude unit of the
record is not documented (a.u.).

The AR model is fitted by least squares (as MATLAB's arx does). Python twin of
matlab/examples/generic/example_arma_filter_kalman.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample
from scipy.signal import freqz

from oset._compat import pwelch
from oset.generic.filters import arma_filter_kalman, bp_filter_dft
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and the AR model
# A single-lead ECG (1 kHz); an AR(12) model is fitted by least squares (the linear prediction of each
# sample from the 12 previous ones), and the variance of the prediction error is the process noise
# variance.
# %%
rec = load_sample("ecg_0001")
x = rec["data"][0]
fs = rec["fs"]
p = 12
X = np.column_stack([x[p - k - 1:len(x) - k - 1] for k in range(p)])  # x(n-1), ..., x(n-p)
coef = np.linalg.lstsq(X, x[p:], rcond=None)[0]
a = np.concatenate([[1.0], -coef])
beta = np.mean((x[p:] - X @ coef) ** 2)  # the noise variance

# %% [markdown]
# ## Kalman filter and smoother
# The observation noise variance is set from the power of the signal outside the 4-25 Hz band.
# %%
b, gamma = 1.0, 1.0
wlen = int(mround(fs * 0.250))
_, y1f, y1s, *_ = arma_filter_kalman(x, b, a, beta, 50 * np.var(x - bp_filter_dft(x, 4 / fs, 25 / fs), ddof=1), gamma,
                                     wlen, "observer")

# %% [markdown]
# ## The baseline estimates
# What to look for: a 3-s window of the ECG with the outputs of the Kalman filter (causal) and smoother
# (non-causal). Both follow the slow baseline of the ECG, under the beats; the filter lags behind the
# baseline, the smoother does not.
# %%
t = np.arange(len(x)) / fs
w3 = (t >= 5.0) & (t < 8.0)
plt.figure(figsize=(14, 4.4))
plt.plot(t[w3], x[w3], color="0.6", lw=1.0, label="ECG")
plt.plot(t[w3], y1f[w3], "r", lw=1.8, label="Kalman filter output")
plt.plot(t[w3], y1s[w3], "k--", lw=1.8, label="Kalman smoother output")
plt.xlabel("time (s)")
plt.ylabel("ECG (a.u.)")
plt.title("The filter and smoother outputs are baseline estimates")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The corrected ECG
# What to look for: the ECG minus each output, over the same 3 s, with the original ECG. The baseline is
# removed and the ECG waves are unchanged: the high-frequency noise of the beats is still there.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 5.6), sharex=True, sharey=True, layout="constrained")
ax[0].plot(t[w3], x[w3], color="0.4", lw=1.0)
ax[0].set_title("ECG", fontsize=10)
ax[1].plot(t[w3], (x - y1f)[w3], "r", lw=1.0, label="ECG minus the filter output")
ax[1].plot(t[w3], (x - y1s)[w3], "k--", lw=1.0, label="ECG minus the smoother output")
ax[1].set_title("Baseline-corrected ECG", fontsize=10)
ax[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
for a_ in ax:
    a_.set_ylabel("ECG (a.u.)")
    a_.grid(True)
ax[1].set_xlabel("time (s)")
fig.suptitle("Subtracting the outputs removes the baseline, not the noise")
plt.show()

# %% [markdown]
# ## Spectra
# Welch power spectral densities (1024-sample Hamming windows, about 1 Hz resolution at 1 kHz, 50 % overlap)
# on a logarithmic frequency axis, in dB of a.u.$^2$/Hz.
#
# What to look for: the three spectra coincide above about 1-2 Hz; they differ only in the lowest bins, where
# the baseline was removed.
# %%
plt.figure(figsize=(14, 4.6))
for sig, lbl, col, lw in ((x, "ECG", "0.4", 2.0), (x - y1f, "ECG minus the filter output", "r", 1.0),
                          (x - y1s, "ECG minus the smoother output", "k", 1.0)):
    pp, f = pwelch(sig, 1024, 512, 1024, fs)
    plt.semilogx(f[1:], 10 * np.log10(pp[1:]), color=col, lw=lw, label=lbl)
plt.xlabel("frequency (Hz)")
plt.ylabel("PSD (dB re 1 a.u.$^2$/Hz)")
plt.title("Only the lowest frequencies change: the outputs are baseline estimates")
plt.legend(loc="lower left")
plt.grid(True, which="both")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The AR model and the ECG spectrum
# The power spectrum of the AR model, $\beta |b / A(e^{j\omega})|^2$ with $\beta$ the prediction error
# variance (the PSD of the model in a.u.$^2$/Hz is that divided by `fs`), against the Welch PSD of the ECG.
#
# What to look for: with 12 poles at 1 kHz the model spectrum is a smooth lowpass that follows the overall
# slope of the ECG spectrum; the details of the ECG spectrum (its harmonics of the heart rate) are not
# modelled.
# %%
w, h = freqz(b, a, 1024, fs=fs)
pp, f = pwelch(x, 1024, 512, 1024, fs)
plt.figure(figsize=(14, 4.6))
plt.semilogx(f[1:], 10 * np.log10(pp[1:]), color="0.4", lw=1.5, label="ECG (Welch)")
plt.semilogx(w[1:], 10 * np.log10(beta * np.abs(h[1:]) ** 2 / fs), "C0", lw=2, label=f"AR({p}) model")
plt.xlabel("frequency (Hz)")
plt.ylabel("PSD (dB re 1 a.u.$^2$/Hz)")
plt.title(f"The AR({p}) model follows the overall slope of the ECG spectrum, not its peaks")
plt.legend(loc="lower left")
plt.grid(True, which="both")
plt.tight_layout()
plt.show()
