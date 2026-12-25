"""Gaussian kernel model of an ECG beat: least-squares fit from given kernels, fit from peak positions, and the mixture.

The sum-of-Gaussians ECG model represents one beat in the cardiac phase domain (theta in [-pi, pi),
the R-peak at 0) by a few kernels, each with an amplitude alpha_i, a width b_i and a center
theta_i, typically one per wave (P, Q, R, S, T). It is the basis of the synthetic ECG generators
and of the model-based (EKF) denoisers of OSET: the single-channel dynamical model of McSharry et
al. (2003, https://doi.org/10.1109/TBME.2003.808805), used for ECG denoising by Sameni et al.
(2007, https://doi.org/10.1109/TBME.2007.897817), who fitted the kernels to the mean beat by least
squares as done here. This example fits five kernels to the mean beat of
a real ECG, non-interactively:

* `ecg_beat_fitter_gmm`: Levenberg-Marquardt least squares from given initial parameters
  (amplitudes, widths and centers);
* `ecg_beat_fitter_gmm_optimize`: the same fit started from the sample indexes of the kernel
  centers only (the amplitudes are read from the beat at these samples);
* `gaussian_mixture_model`: the sum of Gaussians evaluated at any phase (or time) samples, here
  the fitted model evaluated again from its parameters.

What to look for: both fits explain the mean beat with a model error (percent of the beat energy)
of a few percent or less; the fitted centers stay close to the initial ones (the P, Q, R, S and T
waves); the mixture recomputed by gaussian_mixture_model is the model of the fitter; the residual
(mean beat minus model) stays within the beat-to-beat variability except on the sharp QRS and
after the T wave. Try four or six kernels, or other initial centers.

Python twin of matlab/examples/modeling/example_ecg_beat_kernel_fit.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import avg_beat_calculator_phase_domain
from oset.ecg.modeling import (
    ecg_beat_fitter_gmm,
    ecg_beat_fitter_gmm_optimize,
    gaussian_mixture_model,
)
from oset.ecg.peak_detection import peak_det_likelihood
from oset.ecg.phase import phase_calculator
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Mean beat in the phase domain
# 15 s of lead II of record ecg_0011 (PTB, 1000 Hz, mV), baseline removed by a zero-phase lowpass
# at 0.7 Hz (below the heart rate). The R-peaks are found by `peak_det_likelihood` (its consensus
# peaks, with the default parameters), which set the cardiac phase (0 at each R peak, +/- pi
# halfway between R peaks; `phase_calculator`); the mean beat is computed on
# 250 phase bins (about 4 ms each at a 1 s RR interval), with its baseline aligned to zero (flag 1).
# What to look for in the figure: one marker on every R peak.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
duration = 15.0  # s: about fifteen beats
data = rec["data"][1, :round(duration * fs)]
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # 0.7 Hz: below the heart rate
r_peaks = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)  # consensus R-peaks (0-based)
peaks = np.zeros(len(x))
peaks[r_peaks] = 1  # impulse train of the R-peaks
phase = phase_calculator(peaks)[0]
num_bins = 250  # phase bins of the mean beat
ecg_mean, ecg_sd, mph = avg_beat_calculator_phase_domain(x, phase, num_bins, 1)[:3]
print(f"{int(np.sum(peaks))} beats; mean beat on {len(ecg_mean)} phase bins, R amplitude {np.max(ecg_mean):.3f} mV")
t = np.arange(len(x)) / fs
plt.figure(figsize=(14, 3))
plt.plot(t, x, "k", lw=0.8, label="lead II, baseline removed")
plt.plot(t[r_peaks], x[r_peaks], "o", color="C3", ms=8, fillstyle="none", mew=1.5, label="R peaks (peak_det_likelihood)")
plt.grid(True)
plt.xlim(0, duration)
plt.xlabel("Time (s)")
plt.ylabel("Amplitude (mV)")
plt.title("The input: 15 s of lead II with the detected R peaks, which set the cardiac phase")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.tight_layout()
plt.show()

# %% [markdown]
# Every beat has one R peak marker; the phase of each sample is its position between two R peaks.

# %% [markdown]
# ## Fit from initial kernels (ecg_beat_fitter_gmm)
# Five initial centers, read on the mean beat: P (-1.08 rad), Q (-0.2), R (0), S (0.23) and T
# (1.76 rad). The initial amplitudes are the values of the mean beat at these phases, and the
# initial widths 0.05 rad (about the half-width of the QRS waves; the fit widens the P and T
# kernels). The default options are used (at most 200 iterations).
# %%
centers = np.array([-1.08, -0.2, 0.0, 0.23, 1.76])  # rad: P, Q, R, S, T
idx = np.array([int(np.argmin(np.abs(mph - c))) for c in centers])  # 0-based bins of the centers
width0 = 0.05  # rad: initial kernel widths
p0 = np.concatenate([ecg_mean[idx], np.full(len(centers), width0), centers])
p, model, err, info = ecg_beat_fitter_gmm(ecg_mean, mph, p0)
print(f"ecg_beat_fitter_gmm: error {err:.3f} % after {info['iterations']} iterations")
print("   alpha (mV)  b (rad)  theta (rad)")
for a, b, th in p.reshape(3, -1).T:
    print(f"{a:12.4f} {b:8.4f} {th:12.4f}")

# %% [markdown]
# ## Fit from the kernel positions only (ecg_beat_fitter_gmm_optimize)
# The same five centers given as bin indexes (0-based in Python, 1-based in MATLAB); the function
# builds the initial parameters itself.
# %%
p_opt, model_opt, err_opt = ecg_beat_fitter_gmm_optimize(ecg_mean, idx, mph)
print(f"ecg_beat_fitter_gmm_optimize: error {err_opt:.3f} %; centers (rad) {np.round(p_opt[2 * len(idx):], 4)}")

# %% [markdown]
# ## The Gaussian mixture (gaussian_mixture_model)
# `gaussian_mixture_model(params, t)` evaluates the sum of the kernels at the samples t; with the
# fitted parameters and the phases of the bins, it gives back the model of the fitter (the kernels
# are narrow, so the wrapping of the phase at +/- pi, which the fitter applies, does not matter).
#
# The figure: (top) the mean beat with its beat-to-beat standard deviation and the two fitted
# models; (middle) the five fitted kernels, each computed alone by gaussian_mixture_model, and their
# sum; (bottom) the residual, mean beat minus the model of ecg_beat_fitter_gmm, against the
# beat-to-beat standard deviation. What to look for: the two models coincide and follow the beat;
# each wave is one Gaussian (the wide negative Q kernel also shapes the PR and ST baseline); the
# residual is small (about 0.03 mV RMS) and mostly within the variability of the beats.
# %%
mix = gaussian_mixture_model(p, mph)
print(f"max |gaussian_mixture_model - fitted model| = {np.max(np.abs(np.ravel(mix) - np.ravel(model))):.2e} mV")
resid = ecg_mean - np.ravel(model)
print(f"residual RMS {np.sqrt(np.mean(resid ** 2)):.4f} mV, largest |residual| {np.max(np.abs(resid)):.3f} mV "
      f"at phase {mph[np.argmax(np.abs(resid))]:.2f} rad")
fig, ax = plt.subplots(3, 1, figsize=(14, 10), sharex=True, height_ratios=[1.3, 1.3, 1])
ax[0].fill_between(mph, ecg_mean - ecg_sd, ecg_mean + ecg_sd, color=(0.8, 0.87, 1), label="mean beat +/- SD")
ax[0].plot(mph, ecg_mean, "k", lw=1.5, label="mean beat")
ax[0].plot(mph, model, "r", lw=1.2, label=f"ecg_beat_fitter_gmm ({err:.2f} % error)")
ax[0].plot(mph, model_opt, "g--", lw=1.2, label=f"ecg_beat_fitter_gmm_optimize ({err_opt:.2f} % error)")
ax[0].set_title("Five Gaussian kernels fitted to the mean beat (lead II): both fits follow the beat")
ax[0].set_ylabel("Amplitude (mV)")
for (a, b, th), wave in zip(p.reshape(3, -1).T, "PQRST"):
    ax[1].plot(mph, gaussian_mixture_model(np.array([a, b, th]), mph), lw=1.2,
               label=f"{wave}: alpha {a:.2f} mV, b {b:.2f} rad, theta {th:.2f} rad")
ax[1].plot(mph, np.ravel(mix), "k--", lw=1, label="sum (gaussian_mixture_model)")
ax[1].set_title("The fitted kernels, one per wave, and their sum")
ax[1].set_ylabel("Amplitude (mV)")
ax[2].fill_between(mph, -ecg_sd, ecg_sd, color=(0.8, 0.87, 1), label="+/- SD of the beats")
ax[2].plot(mph, resid, "k", lw=1.2, label="mean beat - model")
ax[2].set_title("Residual of the fit: largest on the sharp QRS and in the dip after the T wave")
ax[2].set_xlabel("Cardiac phase (rad)")
ax[2].set_ylabel("Residual (mV)")
for a in ax:
    a.grid(True)
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=9)
ax[2].set_xlim(-np.pi, np.pi)
plt.tight_layout()
plt.show()

# %% [markdown]
# The residual leaves the band of the beat-to-beat variability in two places: on the QRS (up to
# about 0.1 mV), where the R and S waves are sharper and less symmetric than Gaussians, and after
# the T wave (phase 2.2 to 3 rad), where the mean beat dips about 0.06 mV below zero and none of the
# five kernels models this dip. A sixth, small negative kernel after T, or two kernels for the QRS,
# would reduce both.
