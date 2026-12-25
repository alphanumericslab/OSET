r"""Sum-of-Gaussians (Gaussian mixture) model of an ECG beat in the cardiac phase domain: automatic fit,
interactive fit (ecg_beat_fitter_gmm_gui) and synthetic ECG from the fitted kernels.

The Gaussian-kernel (sum-of-Gaussians) ECG model (McSharry et al., 2003; Sameni et al., 2007)
represents one beat in the cardiac phase domain ($\theta \in [-\pi, \pi)$, with the R-peak at 0) by
a few kernels, each with an amplitude $\alpha_i$, a width $b_i$ and a center $\theta_i$:

$$s(\theta) = \sum_i \alpha_i \exp\left(-\frac{(\theta - \theta_i)^2}{2 b_i^2}\right),$$

typically one or two kernels per wave (P, Q, R, S, T). The model is the basis of the EKF/EKS
denoisers and of the synthetic ECG generators of OSET. The kernels are fitted to the mean beat by
nonlinear least squares, from initial positions that can be chosen:

* automatically (`ecg_beat_fitter_gmm_auto_segments`: kernels placed on the segments of the mean beat);
* interactively (`ecg_beat_fitter_gmm_gui`: click to add kernels, drag, scroll and right-click to
  edit them, then optimize and export). With a non-interactive backend (e.g. in notebooks) the
  given initial kernels are fitted without the window.

What to look for: the automatic fit models a smoothed copy of the mean beat, so its printed error
is measured against that smoothed beat, not against the mean beat; the five-kernel fit gives one
kernel per wave; the synthetic ECG generated from the kernels with the phase of the real ECG
(`ecg_gen_from_phase`) reproduces the beats but not the offset of the isoelectric level.

References: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
generating synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
doi:10.1109/TBME.2003.808805. R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A
nonlinear Bayesian filtering framework for ECG denoising," IEEE Trans. Biomed. Eng.,
54(12):2172-2185, 2007, doi:10.1109/TBME.2007.897817.

Python counterpart of matlab/examples/ecg/example_ecg_beat_fitter_gmm.m. With an interactive matplotlib
backend the GUI opens (click to add kernels, drag/scroll/right-click to edit, Optimize, then Export);
otherwise (e.g. the Agg backend) the given initial kernels are fitted without the window.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import avg_beat_calculator_phase_domain
from oset.ecg.modeling import (
    ecg_beat_fitter_gmm_auto_segments,
    ecg_beat_fitter_gmm_gui,
    ecg_gen_from_phase,
)
from oset.ecg.peak_detection import peak_det_likelihood
from oset.ecg.phase import phase_calculator
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window

# %% [markdown]
# ## R-peaks, cardiac phase and mean beat
# 15 s of lead II of a 15-lead ECG (sample record ecg_0011, 1 kHz, in mV), baseline removed by
# subtracting a zero-phase lowpass at 0.7 Hz. The R-peaks are detected by `peak_det_likelihood`
# (consensus peaks); the cardiac phase (`phase_calculator`) grows linearly from $-\pi$ to $\pi$
# between consecutive R-peaks and is 0 at each R-peak. The mean beat and its standard deviation are
# computed over 250 phase bins (`avg_beat_calculator_phase_domain`).
#
# What to look for: one marker on every R-peak, and the phase crossing 0 at each of them.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
data = rec["data"][1, :int(15 * fs)]
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline wander removal (0.7 Hz)
r_peaks = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)  # consensus R-peaks (0-based)
peaks = np.zeros(len(x))
peaks[r_peaks] = 1
phase = phase_calculator(peaks)[0]
bins = 250  # number of phase bins of the mean beat
ecg_mean, ecg_sd, mean_phase = avg_beat_calculator_phase_domain(x, phase, bins, 1)[:3]
rr_mean = np.mean(np.diff(r_peaks)) / fs  # mean RR interval (s)
ms_per_rad = 1000 * rr_mean / (2 * np.pi)  # duration of 1 rad of phase at the mean RR (ms)
print(f"{len(r_peaks)} R-peaks, mean RR {rr_mean:.3f} s: 1 rad of phase = {ms_per_rad:.0f} ms, "
      f"one phase bin = {2 * np.pi / bins * ms_per_rad:.1f} ms")

t = np.arange(len(x)) / fs
win = t <= 5  # the first 5 s
r_win = r_peaks[t[r_peaks] <= 5]
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True, layout="constrained")
ax[0].plot(t[win], x[win], "k", lw=0.8, label="ECG (lead II)")
ax[0].plot(t[r_win], x[r_win], "ro", ms=7, mfc="none", mew=1.5, label="R-peaks (peak_det_likelihood)")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("(a) Lead II, baseline removed, with the detected R-peaks")
ax[0].legend(loc="upper right", ncol=2)
ax[0].margins(y=0.25)
ax[1].plot(t[win], phase[win], "b", lw=1)
ax[1].plot(t[r_win], phase[r_win], "ro", ms=7, mfc="none", mew=1.5)
ax[1].set_ylabel("phase (rad)")
ax[1].set_xlabel("time (s)")
ax[1].set_title("(b) Cardiac phase: from $-\\pi$ to $\\pi$ between R-peaks, 0 at each R-peak")
for a in ax:
    a.grid(True)
fig.suptitle("The R-peaks define the cardiac phase", fontsize=13)

# %% [markdown]
# The phase is the time axis of the beat model: at this heart rate 1 rad lasts about 160 ms (printed
# above), so the QRS complex (about 100 ms) spans about 0.6 rad around 0.

# %% [markdown]
# ## Automatic fit
# `ecg_beat_fitter_gmm_auto_segments` first smooths the mean beat (moving average over 5 phase bins),
# places kernels on the segments between the zero crossings of the smoothed beat by six rules, and
# keeps the rule with the smallest error. The returned model and error refer to the *smoothed* beat
# (see its help), so the error is also computed here against the mean beat.
#
# What to look for: (a) the automatic model (dashed) lies on the smoothed beat (dotted), whose R-peak
# is lower than that of the mean beat (5 bins last about 20 ms here, a large part of the R wave);
# (b) the residual against the mean beat is concentrated on the R-peak.
# %%
params_auto, model_auto, err_auto, approach = ecg_beat_fitter_gmm_auto_segments(ecg_mean, mean_phase)
smoothed = np.ravel(baseline_sliding_window(ecg_mean, 5, "mn"))  # the beat that the automatic fit models
err_auto_mean = 100 * np.sum((ecg_mean - model_auto) ** 2) / np.sum(ecg_mean ** 2)
print(f"Automatic fit: {len(params_auto) // 3} kernels (rule {approach}); error {err_auto:.3f} % of the "
      f"smoothed beat energy, {err_auto_mean:.2f} % of the mean beat energy")
print(f"R-peak amplitude: mean beat {ecg_mean.max():.2f} mV, smoothed beat {smoothed.max():.2f} mV, "
      f"automatic model {model_auto.max():.2f} mV")

fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True, height_ratios=[2, 1], layout="constrained")
ax[0].plot(mean_phase, ecg_mean, "k", lw=1.5, label="mean beat")
ax[0].plot(mean_phase, smoothed, "c:", lw=3, label="smoothed mean beat (5 bins)")
ax[0].plot(mean_phase, model_auto, "b--", lw=1.5,
           label=f"automatic model ({len(params_auto) // 3} kernels, rule {approach})")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title(f"(a) The automatic model fits the smoothed beat\n(error {err_auto:.3f} % of the smoothed "
                f"beat, {err_auto_mean:.2f} % of the mean beat)")
ax[0].legend(loc="upper left")
ax[1].plot(mean_phase, ecg_mean - model_auto, "b", lw=1)
ax[1].set_ylabel("residual (mV)")
ax[1].set_xlabel(f"cardiac phase (rad; 1 rad = {ms_per_rad:.0f} ms at the mean RR)")
ax[1].set_title("(b) Mean beat minus automatic model")
for a in ax:
    a.grid(True)

# %% [markdown]
# The error of the automatic fit is small only with respect to the beat it was fitted to. With a
# finer phase grid (e.g. 1000 bins, about 1 ms each) the 5-bin smoothing is shorter in time and the
# two errors become close.

# %% [markdown]
# ## Five-kernel fit: one kernel per wave
# The initial kernels are placed at the P, Q, R, S and T waves of the mean beat and fitted by
# `ecg_beat_fitter_gmm_gui`; its error is measured against the mean beat itself.
#
# What to look for: (a) the five kernels drawn separately (labelled at their centers) add up to the
# model; the "Q" kernel comes out wide (about 0.5 rad), so it models the negative area around the
# QRS complex rather than a narrow Q wave; (b) the residual is largest on the QRS complex and on the
# slow negative segment after the T wave, which five kernels do not model.
# %%
init_phases = [-1.08, -0.2, 0, 0.23, 1.76]  # P, Q, R, S, T waves of the mean beat (rad)
wave_names = ["P", "Q", "R", "S", "T"]
params_gui, model_gui, err_gui = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, mean_phase, None, "Lead II mean beat",
                                                         {"init_phases": init_phases})
L = len(params_gui) // 3
print(f"Five-kernel fit: {L} kernels, error {err_gui:.3f} % of the mean beat energy")
print("wave   alpha (mV)  b (rad)  theta (rad)")
for name, k in zip(wave_names, params_gui.reshape(3, L).T):
    print(f"{name:>4} {k[0]:11.4f} {k[1]:8.4f} {k[2]:12.4f}")

fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True, height_ratios=[2, 1], layout="constrained")
ax[0].plot(mean_phase, ecg_mean, "k", lw=2, label="mean beat")
for k in range(L):
    kernel = ecg_gen_from_phase(params_gui[[k, L + k, 2 * L + k]], mean_phase)
    ax[0].plot(mean_phase, kernel, lw=1.2, ls="--", color=f"C{k}", label=f"{wave_names[k]} kernel")
    ax[0].annotate(wave_names[k], (params_gui[2 * L + k], params_gui[k]), textcoords="offset points",
                   xytext=(0, 6 if params_gui[k] > 0 else -18), ha="center", fontsize=12, color=f"C{k}",
                   fontweight="bold")
ax[0].plot(mean_phase, model_gui, "r", lw=1.5, label="sum of the 5 kernels")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title(f"(a) One Gaussian kernel per wave (error {err_gui:.2f} % of the mean beat energy)")
ax[0].legend(loc="upper left", ncol=2)
ax[0].margins(y=0.12)
ax[1].plot(mean_phase, ecg_mean - model_gui, "r", lw=1)
ax[1].set_ylabel("residual (mV)")
ax[1].set_xlabel(f"cardiac phase (rad; 1 rad = {ms_per_rad:.0f} ms at the mean RR)")
ax[1].set_title("(b) Mean beat minus five-kernel model")
for a in ax:
    a.grid(True)

# %% [markdown]
# ## Synthetic ECG from the fitted kernels
# `ecg_gen_from_phase` evaluates the five-kernel model at the phase of the real ECG, which gives a
# synthetic ECG with the same beat times. Zoom on three beats (2.5-5.5 s).
#
# What to look for: the P, QRS and T waves of the synthetic ECG follow the real ones; between the T
# wave and the next P wave the real ECG is near zero in the first beat but about 0.1 mV below zero in
# the next two, while the synthetic ECG always returns to zero. The baseline removal subtracted the
# lowpassed ECG, which follows the local average of the signal (waves included), so the zero of the
# real ECG is its local average and not its isoelectric (TP) level; a sum of Gaussians is zero away
# from its kernels and has no offset term.
# %%
synthetic = ecg_gen_from_phase(params_gui, phase)
zoom = (t >= 2.5) & (t <= 5.5)
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t[zoom], x[zoom], "k", lw=1.2, label="real ECG (lead II)")
ax.plot(t[zoom], synthetic[zoom], "r", lw=1.2, label="synthetic ECG (5 kernels, phase of the real ECG)")
ax.axhline(0, color="gray", lw=1, ls=":")
ax.grid(True)
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title("The synthetic ECG follows the waves but not the offset of the isoelectric level")
ax.legend(loc="upper right", ncol=2)
ax.margins(y=0.1)
plt.show()

# %% [markdown]
# Between the beats the two traces differ by a slowly varying offset of the real ECG, not by a
# modeling error of the waves. The EKF/EKS denoiser of `example_ecg_ekf_denoising` uses such kernels as its dynamical
# model.
