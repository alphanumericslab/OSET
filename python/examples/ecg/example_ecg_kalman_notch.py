r"""Kalman notch filter (and smoother) for powerline cancellation in an ECG with modulated 60 Hz noise.

The Kalman notch filter (Sameni, AISP 2012) cancels powerline interference by tracking it with a
linear Kalman filter: the interference is modeled as a sinusoid of known frequency with slowly
varying amplitude and phase, through the recursion $s(n) = 2\cos(\omega_0) s(n-1) - s(n-2) + w(n)$.
The process noise variance `Q` sets how fast the interference may change (the notch bandwidth), and
the observation noise variance `R` is the variance of the ECG. The smoother (forward-backward)
removes the lag of the filter.

What to look for: the 60 Hz interference with a modulated amplitude is removed; the spectra show the
notch; the a priori, a posteriori and smoothed error variances (Pbar, Phat, Psmoothed) converge. The
initial transient of the filter (set by the initial covariance P0) is shown apart from the results.

Reference: R. Sameni, "A Linear Kalman Notch Filter for Power-Line Interference Cancellation,"
AISP 2012, pp. 604-610. Python twin of matlab/examples/ecg/example_ecg_kalman_notch.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch
from oset.generic.filters import lp_filter_zero_phase, notch_filter_kalman

# %% [markdown]
# ## ECG with modulated powerline interference
# A single-lead ECG (sample record ecg_0001, 1 kHz; its amplitude unit is not documented, so the
# amplitudes are given in the arbitrary units (a.u.) of the record), baseline removed (zero-phase
# lowpass at 0.5 Hz subtracted), plus a 60 Hz interference whose amplitude is modulated at 0.1 Hz.
# %%
rec = load_sample("ecg_0001")
data = rec["data"][0]
fs = rec["fs"]
f0 = 60
data = data - lp_filter_zero_phase(data, 0.5 / fs)  # baseline wander removal
n = np.arange(len(data))
x = data + 0.01 * np.sin(2 * np.pi * n * 0.1 / fs) * np.sin(2 * np.pi * n * f0 / fs) / np.std(data, ddof=1)

# %% [markdown]
# ## Kalman notch filter and smoother
# `Q`, `R` and `gamma` are the tuning values of the original demo (Sameni, 2012): a small `Q` (a
# narrow notch), `R` a tenth of the variance of `x`, and `R` adapted over 3 s windows with `gamma` =
# 0.99. The initial state `X0` and its covariance `P0` are inputs of the filter: `X0` is the first two
# samples (the function's default, given explicitly), and `P0` is the mean power of `x` times the
# identity, a prior standard deviation equal to the RMS of `x`. The function's default `P0`
# (1e4 mean(x^2) I, a prior standard deviation 100 times the RMS of `x`) is uninformative but makes
# the Kalman gain overshoot more at the start; since the interference cannot be larger than the
# recorded signal that it is part of, the RMS of `x` is still a safe (uninformative) prior here, and
# it reduces the initial overshoot for the illustration. Both peak gains are printed.
# %%
Q = 1e-6  # variance of the model errors (a.u.^2): a narrow notch
R = 0.1 * np.var(x, ddof=1)  # variance of the ECG, the observation noise of the model (a.u.^2)
gamma = 0.99  # adaptation rate of R
X0 = np.array([x[1], x[0]])  # initial state: the first two samples
P0 = np.mean(x ** 2) * np.eye(2)  # initial covariance: prior standard deviation = RMS of x
KF, KS, Pbar, Phat, PSmoothed, Kgain = notch_filter_kalman(x, f0, fs, 3, Q, R, gamma, X0, P0)  # 3 s window of the adaptation of R
Kgain_default_P0 = notch_filter_kalman(x, f0, fs, 3, Q, R, gamma, X0)[5]  # the same with the default P0
print(f"peak |Kalman gain|: {np.abs(Kgain).max():.3f} with P0 = mean(x^2) I, "
      f"{np.abs(Kgain_default_P0).max():.3f} with the default P0 = 1e4 mean(x^2) I")

# %% [markdown]
# ## Powerline cancellation
# (a) The whole 20 s: the ECG with the modulated interference and the original ECG. (b) A 1.5 s zoom
# where the interference is largest (around 2.5 s), well after the initial transient of the filter
# (about 15 ms, see the Kalman gain below): the original ECG and the outputs of the Kalman filter and
# smoother. (c) The errors of the filter and the smoother (output minus the original ECG) over the
# whole record.
#
# What to look for: in (b) the filter and smoother outputs lie on the original ECG; in (c) the error
# of the filter is larger during the first 2 s (while `R` adapts over its 3 s window) and the error of
# the smoother is smaller than that of the filter throughout (the smoother uses the future samples
# too).
# %%
t = n / fs
zoom = (t >= 1.75) & (t <= 3.25)  # 1.5 s around the largest interference
fig, ax = plt.subplots(3, 1, figsize=(14, 10), layout="constrained")
ax[0].plot(t, x, "b", lw=0.5, label="noisy ECG (ECG + 60 Hz interference)")
ax[0].plot(t, data, "r", lw=0.8, label="original ECG")
ax[0].set_title("(a) The ECG with a 60 Hz interference modulated at 0.1 Hz")
ax[1].plot(t[zoom], data[zoom], "r", lw=2.5, label="original ECG")
ax[1].plot(t[zoom], KF[zoom], "m", lw=1.2, label="Kalman filter output")
ax[1].plot(t[zoom], KS[zoom], "g--", lw=1.2, label="Kalman smoother output")
ax[1].set_title("(b) Zoom on 1.75-3.25 s: the original ECG and the filtered ECGs")
ax[2].plot(t, KF - data, "m", lw=0.5, label="Kalman filter error")
ax[2].plot(t, KS - data, "g", lw=0.5, label="Kalman smoother error")
ax[2].set_title("(c) Errors: output minus original ECG")
for a in ax:
    a.grid(True)
    a.set_xlabel("time (s)")
    a.set_ylabel("amplitude (a.u.)")
    a.margins(y=0.25)  # room for the legends
ax[0].legend(loc="upper right", ncol=2)
ax[1].legend(loc="lower right", ncol=3)
leg = ax[2].legend(loc="upper right", ncol=2)
for h in leg.get_lines():
    h.set_linewidth(2.5)  # thin data lines, readable legend keys
fig.suptitle("Powerline cancellation with the Kalman notch filter and smoother", fontsize=14)

# %% [markdown]
# ## Spectra
# Welch power spectral densities (1024-sample Hamming windows, 50% overlap, 1024-point DFT: a
# resolution of about 1 Hz at 1 kHz) of the noisy ECG, the original ECG and the filter and smoother
# outputs, in dB of a.u.^2/Hz: (a) 0 to 500 Hz, (b) zoom on 50-70 Hz around the 60 Hz line (dotted).
#
# What to look for: the 60 Hz peak of the noisy ECG (about 50 dB above the ECG) is reduced by about
# 35 dB by the filter and removed by the smoother, which cuts a narrow notch into the spectrum of the
# ECG; away from 60 Hz the spectra of the outputs follow that of the original ECG. The line near
# 488 Hz is in the original record, not added here.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
for sig, lbl, style in ((x, "noisy ECG", "b"), (data, "original ECG", "r"), (KF, "Kalman filter", "m"),
                        (KS, "Kalman smoother", "g--")):
    p, f = pwelch(sig, 1024, 512, 1024, fs)
    for a in ax:
        a.plot(f, 10 * np.log10(p), style, lw=1, label=lbl)
for a, lim, title in zip(ax, ((0, fs / 2), (50, 70)), ("(a) 0 to fs/2", "(b) Zoom on 50-70 Hz")):
    a.axvline(f0, color="k", ls=":", lw=1, label=f"{f0} Hz")
    a.set_xlim(lim)
    a.grid(True)
    a.set_xlabel("frequency (Hz)")
    a.set_ylabel("PSD (dB re 1 a.u.$^2$/Hz)")
    a.set_title(title)
ax[1].legend(loc="lower left")
fig.suptitle("Power spectral densities (Welch)", fontsize=14)

# %% [markdown]
# ## The Kalman gain
# The two components of the Kalman gain (dimensionless): (a) the first 50 ms, with the chosen `P0`
# (solid) and the default `P0` (dashed); (b) the rest of the record, after the transient.
#
# What to look for: the large initial gain (the filter trusts the first samples, since the prior
# covariance `P0` is large) decays within about 15 ms; a smaller `P0` lowers the overshoot. After the
# transient, the gain follows the adaptation of `R` to the interference level.
# %%
early = t <= 0.05
fig, ax = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
for k, c in ((0, "C0"), (1, "C1")):
    ax[0].plot(1000 * t[early], Kgain[k, early], c, lw=1.5, label=f"K{k + 1}, P0 = mean(x$^2$) I")
    ax[0].plot(1000 * t[early], Kgain_default_P0[k, early], c, ls="--", lw=1,
               label=f"K{k + 1}, default P0 = 1e4 mean(x$^2$) I")
    ax[1].plot(t[~early], Kgain[k, ~early], c, lw=1, label=f"K{k + 1}")
ax[0].set_xlabel("time (ms)")
ax[0].set_title("(a) The initial transient (first 50 ms)")
ax[1].set_xlabel("time (s)")
ax[1].set_title("(b) After the transient (0.05-20 s)")
for a in ax:
    a.grid(True)
    a.set_ylabel("Kalman gain (dimensionless)")
    a.legend(loc="upper right", fontsize=9)
fig.suptitle("The Kalman gain", fontsize=14)

# %% [markdown]
# ## Estimation standard deviation
# The standard deviation of the estimated interference (the square root of the first diagonal entry
# of the a priori covariance Pbar, of the a posteriori covariance Phat of the filter and of the
# covariance Psmoothed of the smoother), on a logarithmic scale so that the initial value (the
# square root of `P0`) and the steady state are both visible.
#
# What to look for: the three decrease quickly from the prior; the smoother's is the smallest (it
# uses the whole record).
# %%
plt.figure(figsize=(14, 5), layout="constrained")
for P, style, lbl in ((Pbar, "b", "a priori (Pbar)"), (Phat, "r", "a posteriori, filter (Phat)"),
                      (PSmoothed, "g", "smoother (Psmoothed)")):
    plt.semilogy(t, np.sqrt(P[0, 0, :]), style, label=lbl)
plt.legend()
plt.grid(True, which="both")
plt.xlabel("time (s)")
plt.ylabel("standard deviation (a.u.)")
plt.title("Estimation standard deviation of the interference")
plt.show()
