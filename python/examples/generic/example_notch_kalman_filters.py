"""Power-line notch filters, an RLS noise canceller, a Kalman smoothness-prior filter and a time-varying AR model.

A 50 Hz interference is removed from an ECG by a zero-phase IIR notch (notch_filter_iir), a
constrained least squares notch (notch_filter_cls), an adaptive Kalman notch
(notch_filter_kalman_adaptive) and an RLS adaptive noise canceller fed with a 50 Hz reference
(adaptive_filter_rls). The same ECG with broadband noise is denoised by a Kalman filter, smoother
and H-infinity filter with a smoothness prior (smoothness_prior_filter_kalman), and the dominant
rhythm of an EEG is tracked by a time-varying autoregressive model identified by a Kalman filter
(tvar_identify_kalman_adaptive).

The power-line interference (50 or 60 Hz) is a narrowband component that a notch filter removes
with little effect on the ECG: an IIR notch is a fixed, narrow band-stop filter; the constrained
least squares notch finds the signal closest to the measurement whose residual is a sinusoid at
the mains frequency; the Kalman notch models the interference as a sinusoid whose amplitude and
phase may drift, and adapts its model-error variance to the innovations; the RLS noise canceller
learns the filter that maps a reference sinusoid to the interference. Kalman filters also denoise
broadband noise under a smoothness prior (the signal is a random walk of order 2), and identify a
time-varying autoregressive (AR) model, whose poles give the dominant frequency of a rhythm.

What to look for: the residual error of each notch filter (about 1 % of the ECG or less, after the
first second in which the adaptive filters converge; the zero-phase filters have transients at the
edges of the record), the output SNR of the smoothness-prior filters against the input SNR as Q/R
varies (Q/R too small over-smooths the QRS and the output is worse than the input), and the
dominant frequency of the band-passed EEG over its spectrogram (an AR(2) model has one resonance:
it settles between the bands that hold the EEG power). Try other notch widths (q, gamma), window
lengths and AR orders (a higher order resolves several rhythms).

Reference of the Kalman notch: R. Sameni, "A linear Kalman notch filter for power-line
interference cancellation," in Proc. 16th CSI International Symposium on Artificial Intelligence
and Signal Processing (AISP), 2012, pp. 604-610,
[doi:10.1109/AISP.2012.6313817](https://doi.org/10.1109/AISP.2012.6313817).

Python twin of matlab/examples/generic/example_notch_kalman_filters.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample
from scipy.signal import spectrogram

from oset._compat import rand
from oset.generic.filters import (
    adaptive_filter_rls,
    butterworth_filter_zero_phase,
    notch_filter_cls,
    notch_filter_iir,
    notch_filter_kalman_adaptive,
    smoothness_prior_filter_kalman,
)
from oset.generic.modeling import tvar_identify_kalman_adaptive
from oset.generic.random import rng

# %% [markdown]
# ## Data
# 5 s of the single-lead ECG ecg_0001 (fs = 1 kHz; amplitude units not documented, written "a.u."
# below), with its mean removed, plus a 50 Hz sinusoid of amplitude 0.3 a.u. (larger than the ECG's
# T waves) and phase 0.4 rad. The errors are measured after the first second (the convergence time
# of the adaptive filters), as percentages of the ECG norm.
#
# What to look for: the interference is larger than the P and T waves of the ECG; only the QRS
# complexes stand out of it.
# %%
rec = load_sample("ecg_0001")
fs = rec["fs"]  # Hz
duration = 5  # s
ecg = rec["data"][0, :round(duration * fs)]
ecg = ecg - np.mean(ecg)
t = np.arange(len(ecg)) / fs  # s
f_mains = 50.0  # Hz
x = ecg + 0.3 * np.sin(2 * np.pi * f_mains * t + 0.4)
after = t >= 1  # samples after the first second


def err_pct(y):
    y = np.ravel(y)
    return 100 * np.linalg.norm(y[after] - ecg[after]) / np.linalg.norm(ecg[after])


print(f"input: error {err_pct(x):.1f} %")
plt.figure(figsize=(14, 3.6))
plt.plot(t, x, color="0.7", lw=0.8, label="ECG + 50 Hz")
plt.plot(t, ecg, "k", lw=1.2, label="clean ECG")
plt.xlim(0, 2.5)
plt.grid(True)
plt.xlabel("time (s)")
plt.ylabel("ECG (a.u.)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.title("Input: a 50 Hz interference of 0.3 a.u. hides the P and T waves")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Notch filters
# notch_filter_iir: a second-order IIR notch of quality factor 30 (a -3 dB width of 50/30 = 1.7 Hz)
# run forward and backward. notch_filter_cls: the regularization 25000 gives a narrow notch.
# notch_filter_kalman_adaptive: a 0.5 s innovations window for the adaptation of the model-error
# variance; its nominal value Qbar = 1e-6 var(x) (a slowly drifting interference) and the
# observation noise variance R = var(x) (the ECG is the noise of the interference model) set the
# notch width; the initial state is the first two samples and its covariance P0 is large (100 times
# the RMS of x as prior standard deviation), so that the first samples set the state.
# %%
q_factor = 30.0  # IIR notch quality factor
gamma_cls = 25000.0  # CLS regularization: the larger, the narrower the notch
q_wlen = 0.5  # s: innovations window of the Kalman notch
R = np.var(x, ddof=1)  # a.u.^2
Qbar = 1e-6 * np.var(x, ddof=1)  # a.u.^2
X0 = np.array([x[1], x[0]])  # a.u.
P0 = 1e4 * np.mean(x ** 2) * np.eye(2)  # a.u.^2: uninformative prior
y_iir = notch_filter_iir(x, fs, f_mains, q=q_factor)
y_cls = notch_filter_cls(x[None, :], f_mains / fs, gamma_cls)
y_kf = notch_filter_kalman_adaptive(x, f_mains, fs, q_wlen, Qbar, X0, P0, R)[1]

# %% [markdown]
# ## RLS noise canceller
# adaptive_filter_rls adapts a 2-tap FIR filter that maps a unit 50 Hz reference (whose phase does
# not need to match the interference: two taps reproduce any amplitude and phase) to the desired
# signal, the noisy ECG; its error output y is the cleaned ECG. The forgetting factor 0.999 gives a
# memory of about 1000 samples (1 s) and delta = 0.01 a weak initial prior (fast convergence).
#
# What to look for: the residual of each filter (its output minus the clean ECG), one panel per
# filter, over the whole record: the forward-backward IIR notch has transients at both ends of the
# record (the start one is the larger), the CLS notch near its end, and the adaptive filters (Kalman, RLS) converge within a
# fraction of a second from the start and then stay near zero.
# %%
ref = np.cos(2 * np.pi * f_mains * t)  # reference: the mains frequency only
n_taps = 2
lam = 0.999  # forgetting factor
delta = 0.01  # initial P = I/delta
y_rls = adaptive_filter_rls(ref, x, n_taps, lam, delta)[0]
outputs = {"notch_filter_iir": y_iir, "notch_filter_cls": y_cls, "notch_filter_kalman_adaptive": y_kf,
           "adaptive_filter_rls": y_rls}
fig, ax = plt.subplots(4, 1, figsize=(14, 9.2), sharex=True, sharey=True, layout="constrained")
for k, (name, y) in enumerate(outputs.items()):
    e = err_pct(y)
    print(f"{name:30s} error after 1 s: {e:5.1f} %")
    ax[k].plot(t, np.ravel(y) - ecg, color=f"C{k}", lw=0.8)
    ax[k].set_title(f"{name}: error after 1 s {e:.1f} % of the ECG", fontsize=10)
    ax[k].set_ylabel("residual (a.u.)")
    ax[k].grid(True)
ax[0].set_ylim(-0.1, 0.1)
ax[-1].set_xlabel("time (s)")
fig.suptitle("Residuals (output minus clean ECG): edge transients (IIR, CLS) and convergence (adaptive filters)")
plt.show()

# %% [markdown]
# ## Zooms: one QRS complex and the end of the record
# What to look for: left, two beats of the clean ECG (the QRS complexes are the narrow troughs; the waves of
# this lead are small); middle, the outputs of the four filters around the second QRS complex (shaded on the
# left) lie on the clean ECG: the narrow notches leave the QRS intact; right, the residuals over the last
# 0.5 s, where the IIR notch (run backward from the end) and the CLS notch have their transients, while the
# causal adaptive filters do not.
# %%
fig, (ax0, *ax) = plt.subplots(1, 3, figsize=(16, 4.8), layout="constrained")
wb = (t >= 0.7) & (t < 2.5)  # two beats
ax0.plot(t[wb], ecg[wb], "k", lw=1)
ax0.axvspan(1.8, 2.0, color="tab:blue", alpha=0.1, lw=0)
ax0.set_xlabel("time (s)")
ax0.set_ylabel("ECG (a.u.)")
ax0.set_title("Two beats of the clean ECG (shaded: the zoom)", fontsize=10)
ax0.grid(True)
wq = (t >= 1.8) & (t < 2.0)
ax[0].plot(t[wq], ecg[wq], "k", lw=3, alpha=0.35, label="clean ECG")
for k, (name, y) in enumerate(outputs.items()):
    ax[0].plot(t[wq], np.ravel(y)[wq], color=f"C{k}", lw=1, ls=["-", "--", "-.", ":"][k], label=name)
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel("ECG (a.u.)")
ax[0].set_title("One QRS complex: the outputs lie on the clean ECG", fontsize=10)
ax[0].grid(True)
we = t >= duration - 0.5
for k, (name, y) in enumerate(outputs.items()):
    ax[1].plot(t[we], (np.ravel(y) - ecg)[we], color=f"C{k}", lw=1, label=name)
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("residual (a.u.)")
ax[1].set_title("Last 0.5 s: the IIR and CLS notches have end transients", fontsize=10)
ax[1].legend(*ax[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
ax[1].grid(True)
plt.show()

# %% [markdown]
# ## Kalman filter with a smoothness prior
# The ECG, normalized to unit variance, gets a uniform noise of SD 0.1 (rand after rng(0)), an input
# SNR of 20 dB. smoothness_prior_filter_kalman models the ECG as a random walk of order 2 (smooth
# second differences): R = 0.01 is the noise variance; Q is the variance of the driving noise, and the
# ratio Q/R sets the smoothness; gamma = 0.9 adapts R and Q is adapted (true) over 100-sample (0.1 s)
# windows; the initial state is that of a constant signal equal to the first sample and P0 is large
# (prior standard deviation 100 times the RMS of the signal). y1 is the filter, y2 the smoother and y3
# the H-infinity filter.
#
# What to look for: the output SNR of each method against Q/R, with the input SNR as a dashed line.
# When Q/R is too small, the prior is too smooth: the outputs round off the QRS complexes and their
# SNR falls below the input SNR (the filters then do harm). Near Q/R = 0.1 the causal filters gain
# about 3 dB and the smoother, which uses the future samples too, about 5-6 dB.
# %%
rng(0)
s = ecg / np.std(ecg, ddof=1)
noise_sd = 0.1  # SD of the added noise (unit-variance ECG)
noisy = s + noise_sd * np.sqrt(12) * (np.ravel(rand(1, len(s))) - 0.5)
R_sp = noise_sd ** 2
order = 2
gamma_sp = 0.9
wlen_sp = 100  # samples (0.1 s)
X0_sp = noisy[0] * np.array([1.0, -1.0])  # state of a constant signal (observer form of (1 - z^-1)^2)
P0_sp = 1e4 * np.mean(noisy ** 2) * np.eye(order)


def snr(y):
    return 10 * np.log10(np.sum(s ** 2) / np.sum((np.ravel(y) - s) ** 2))


q_over_r = 10.0 ** np.arange(-4, 0.01, 0.5)  # the ratios Q/R of the sweep
snr_sweep = np.zeros((len(q_over_r), 3))
for i, qr in enumerate(q_over_r):
    o = smoothness_prior_filter_kalman(noisy, R_sp, order, qr * R_sp, gamma_sp, True, wlen_sp, X0=X0_sp, P0=P0_sp)
    snr_sweep[i] = [snr(o[0]), snr(o[1]), snr(o[7])]
plt.figure(figsize=(8, 5.5))
for k, (lbl, mk) in enumerate((("Kalman filter", "o"), ("Kalman smoother", "s"), ("H-infinity filter", "^"))):
    plt.semilogx(q_over_r, snr_sweep[:, k], marker=mk, color=f"C{k}", label=lbl)
plt.axhline(snr(noisy), color="k", ls="--", label="input SNR")
plt.xlabel("Q/R")
plt.ylabel("output SNR (dB)")
plt.title("Too smooth a prior (small Q/R) makes the output worse than the input")
plt.legend(loc="lower right")
plt.grid(True, which="both")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The three outputs on one QRS complex
# Q/R = 0.1 (Q = 1e-3), near the best output SNR of the sweep.
#
# What to look for: top, two beats of the noisy and the clean ECG; below, the shaded QRS complex, one
# panel per method, each with the noisy and the clean ECG.
# The smoother removes the most noise; the causal filters (Kalman and H-infinity, nearly identical
# here) keep more of it and lag slightly behind the fast slopes of the QRS.
# %%
Q_sp = 1e-3
out = smoothness_prior_filter_kalman(noisy, R_sp, order, Q_sp, gamma_sp, True, wlen_sp, X0=X0_sp, P0=P0_sp)
y1, y2, y3 = out[0], out[1], out[7]
print(f"smoothness prior (Q/R = {Q_sp / R_sp:g}): SNR noisy {snr(noisy):.1f} dB, Kalman filter {snr(y1):.1f} dB, "
      f"smoother {snr(y2):.1f} dB, H-infinity {snr(y3):.1f} dB")
fig = plt.figure(figsize=(14, 11), layout="constrained")
ax0 = fig.add_subplot(4, 1, 1)
ax0.plot(t, noisy, color="0.75", lw=0.8, label="noisy ECG")
ax0.plot(t, s, "k", lw=1.2, label="clean ECG")
ax0.axvspan(1.8, 2.05, color="tab:blue", alpha=0.1, lw=0)
ax0.set_xlim(0.7, 2.5)
ax0.set_ylim(-3, 2.5)
ax0.set_title("Two beats (shaded: the zoom of the panels below)", fontsize=10)
ax0.set_xlabel("time (s)")
ax0.set_ylabel("normalized amplitude")
ax0.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
ax0.grid(True)
ax = [fig.add_subplot(4, 1, 2)]
ax += [fig.add_subplot(4, 1, k, sharex=ax[0], sharey=ax[0]) for k in (3, 4)]
for k, (lbl, y) in enumerate((("Kalman filter", y1), ("Kalman smoother", y2), ("H-infinity filter", y3))):
    ax[k].plot(t, noisy, color="0.75", lw=0.8, label="noisy ECG")
    ax[k].plot(t, s, "k", lw=1.5, label="clean ECG")
    ax[k].plot(t, np.ravel(y), color=f"C{k}", lw=1.3, label=lbl)
    ax[k].set_title(f"{lbl}: output SNR {snr(y):.1f} dB (input {snr(noisy):.1f} dB)", fontsize=10)
    ax[k].set_ylabel("normalized amplitude")
    ax[k].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
    ax[k].grid(True)
ax[0].set_xlim(1.8, 2.05)
ax[0].set_ylim(-1, 2)
ax[-1].set_xlabel("time (s)")
fig.suptitle("Smoothness-prior Kalman filtering of one QRS complex (Q/R = 0.1)")
plt.show()

# %% [markdown]
# ## Time-varying AR model of an EEG
# 10 s of the EEG eeg_0001 (fs = 250 Hz; units not documented), band-passed between 5 and 30 Hz
# (a zero-phase Butterworth filter of order 2: the slow waves below 5 Hz, which dominate this record,
# are removed) and normalized to unit variance. tvar_identify_kalman_adaptive tracks the coefficients of an AR model of order 2 (one resonance)
# as random walks: Q = 1e-4 per sample (slow changes of the coefficients, which are unitless);
# R = 1 (the variance of the normalized EEG, an upper bound of the AR innovations) is kept fixed
# (gamma = 1) and monitored over 0.5 s windows; the coefficients start from zero with the
# uninformative default-size prior 1e4*max_k nchoosek(2, k)^2 = 4e4. The angle of the complex pole
# of the smoothed model gives the dominant frequency over time.
#
# What to look for: top, 2 s of the band-passed EEG; bottom, its spectrogram (1-s Hann windows, 90 %
# overlap, dB of the normalized EEG) with the dominant frequency of the AR(2) model drawn over it. The
# power of this record lies mostly between 5 and 12 Hz, with weaker bursts near 15-20 Hz; the single
# resonance of the AR(2) model cannot represent this spread and settles between them, at 12-16 Hz,
# above the strongest power. The tracked frequency describes the balance of the power in the band, not
# a rhythm; a higher AR order resolves the separate peaks.
# %%
eeg = load_sample("eeg_0001")
fs_eeg = eeg["fs"]  # Hz
y = eeg["data"][0, :round(10 * fs_eeg)]
band_eeg = [5.0, 30.0]  # Hz: above the slow waves, below the muscle activity
y = butterworth_filter_zero_phase(y, fs_eeg, band_eeg, btype="bandpass", order=2)
y = (y - np.mean(y)) / np.std(y, ddof=1)
L = 2  # AR order
Q_ar = 1e-4
R_ar = 1.0
innov_wlen = round(0.5 * fs_eeg)  # samples
X0_ar = np.zeros(L)
P0_ar = 4e4
a_ks = np.asarray(tvar_identify_kalman_adaptive(y, L, Q_ar, R_ar, 1, innov_wlen, X0=X0_ar, P0=P0_ar)[2])
# AR model y(n) = -a1 y(n-1) - a2 y(n-2) + e(n): poles of z^2 + a1 z + a2
f_dom = np.abs(np.angle((-a_ks[0] + np.sqrt((a_ks[0] ** 2 - 4 * a_ks[1]).astype(complex))) / 2)) * fs_eeg / (2 * np.pi)
k1 = round(fs_eeg)
print(f"dominant EEG frequency (after the first second): median {np.median(f_dom[k1:]):.2f} Hz, "
      f"mean {np.mean(f_dom[k1:]):.2f} Hz")
t_eeg = np.arange(len(y)) / fs_eeg  # s
nwin = round(1.0 * fs_eeg)  # samples: 1-s windows
fsp, tsp, Sxx = spectrogram(y, fs_eeg, window="hann", nperseg=nwin, noverlap=round(0.9 * nwin))
S_db = 10 * np.log10(Sxx)
fig, ax = plt.subplots(2, 1, figsize=(14, 7.0), height_ratios=[1, 1.6], layout="constrained")
ax[0].plot(t_eeg, y, lw=0.9)
ax[0].set_xlim(4, 6)
ax[0].grid(True)
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel("normalized amplitude")
ax[0].set_title("Band-passed EEG (5-30 Hz), 2 s", fontsize=10)
im = ax[1].pcolormesh(tsp, fsp, S_db, shading="gouraud", cmap="viridis", vmin=S_db.max() - 30, vmax=S_db.max())
ax[1].plot(t_eeg, f_dom, "w", lw=1.8, label="dominant frequency of the TV-AR(2) model")
ax[1].set_ylim(0, 35)
ax[1].set_xlim(0, t_eeg[-1])
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("frequency (Hz)")
ax[1].set_title("The single AR(2) resonance sits between the 5-12 Hz power and the weaker 15-20 Hz power", fontsize=10)
ax[1].legend(loc="upper right", fontsize=8)
fig.colorbar(im, ax=ax[1], label="power (dB re 1/Hz)")
plt.show()
