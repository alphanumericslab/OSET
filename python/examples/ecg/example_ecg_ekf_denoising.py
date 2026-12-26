"""ECG denoising with the extended Kalman filter and smoother of the Gaussian-kernel ECG model.

ECG denoising with the extended Kalman filter (EKF) and smoother (EKS) of the Gaussian-kernel ECG
model (Sameni et al., 2007). This is the reference example of the method:

1. the R-peaks give the cardiac phase (`phase_calculator`), which is part of the observations;
2. the mean beat in the phase domain is modeled by Gaussian kernels
   (`ecg_beat_fitter_gmm_auto_segments`);
3. the state of the filter is the phase and the ECG amplitude; the dynamical model moves the phase
   at the heart rate and generates the ECG from the kernels, and the process noise (covariance `Q`)
   allows random deviations of the kernel parameters and of the heart rate;
4. the EKF (causal) and EKS (forward-backward) estimate the clean ECG and its error variance.

What to look for: the EKF and EKS outputs follow the clean ECG; the EKS is smoother and has a
higher SNR. The error envelopes (1 and 3 standard deviations) contain the clean ECG most of the
time; for a well-calibrated filter about 68%, 95% and 99.7% of the samples would lie within 1, 2
and 3 sigma, and here the coverage is higher (the envelopes are conservative). The last figure
shows the effect of scaling `Q`.

Reference: R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian
filtering framework for ECG denoising," IEEE Trans. Biomed. Eng., 54(12):2172-2185, 2007,
doi:10.1109/TBME.2007.897817.

The model parameters are fitted by ecg_beat_fitter_gmm_auto_segments (ecg_beat_fitter_gmm_gui can
be used to adjust them). Python twin of matlab/examples/ecg/example_ecg_ekf_denoising.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import randn
from oset.ecg import (
    avg_beat_calculator_phase_domain,
    ecg_beat_fitter_gmm_auto_segments,
    ecg_den_ekf_smoother,
    ecg_gen_from_phase,
    peak_det_likelihood,
    phase_calculator,
    phase_shifter,
)
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Noisy ECG
# Lead I of a 15-lead ECG (sample record ecg_0011, 1 kHz, in mV, first 15 s), baseline removed
# (zero-phase lowpass at 0.7 Hz subtracted), plus white Gaussian noise at 10 dB SNR (the noise
# power is a tenth of the ECG power). The R-peaks are detected on the noisy ECG by
# `peak_det_likelihood` (consensus peaks).
#
# What to look for: at 10 dB the P and T waves are buried in the noise, while the R-peaks are still
# detected on every beat.
# %%
rec = load_sample("ecg_0011")
data = rec["data"][0, :15000]
fs = rec["fs"]
t = np.arange(len(data)) / fs
data1 = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline wander removal
SNR = 10  # noisy ECG at 10 dB SNR
NoisePower = np.mean(data1 ** 2) / 10 ** (SNR / 10)
x = data1 + np.sqrt(NoisePower) * randn(1, len(data1)).ravel()
r_peaks = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)  # consensus R-peaks (0-based)
peaks = np.zeros(len(x))
peaks[r_peaks] = 1

zoom = (t >= 3) & (t <= 6)  # three beats
rz = r_peaks[zoom[r_peaks]]
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t[zoom], x[zoom], color="0.6", lw=0.8, label=f"noisy ECG ({SNR} dB SNR)")
ax.plot(t[zoom], data1[zoom], "k", lw=1.2, label="clean ECG")
ax.plot(t[rz], x[rz], "ro", mfc="none", ms=8, mew=1.5, label="R-peaks (peak_det_likelihood, noisy ECG)")
ax.grid(True)
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title(f"Lead I with white noise at {SNR} dB SNR (3-6 s): the R-peaks are still detected")
ax.legend(loc="upper right", ncol=3)
ax.margins(y=0.2)

# %% [markdown]
# ## Cardiac phase and the Gaussian-kernel model
# The mean beat of the noisy ECG over 250 phase bins and its Gaussian-kernel model
# (`ecg_beat_fitter_gmm_auto_segments`), the dynamical model of the filter.
#
# What to look for: averaging over the 15 beats removes most of the noise (the shaded band is the
# beat-to-beat standard deviation, dominated by the noise); the kernels (thin lines) add up to the
# model of the beat. The R-peak of the model is lower than that of the mean beat because the fitter
# models a smoothed copy of the beat (see `example_ecg_beat_fitter_gmm`); the filter corrects it with
# the observations.
# %%
phase, _ = phase_calculator(peaks)
pphase = phase_shifter(phase, 0)
ECGmean, ECGsd, meanphase, *_ = avg_beat_calculator_phase_domain(x, pphase, 250, 1)
OptimumParams = ecg_beat_fitter_gmm_auto_segments(ECGmean, meanphase)[0]  # Gaussian-kernel model
N = len(OptimumParams) // 3  # number of Gaussian kernels
print(f"{len(r_peaks)} R-peaks; {N} Gaussian kernels")

fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
ax.fill_between(meanphase, ECGmean - ECGsd, ECGmean + ECGsd, color="0.85", label="mean beat $\\pm$ 1 SD")
ax.plot(meanphase, ECGmean, "k", lw=1.5, label="mean beat (noisy ECG)")
for k in range(N):
    ax.plot(meanphase, ecg_gen_from_phase(OptimumParams[[k, N + k, 2 * N + k]], meanphase), "b", lw=0.6,
            label="Gaussian kernels" if k == 0 else None)
ax.plot(meanphase, ecg_gen_from_phase(OptimumParams, meanphase), "r--", lw=1.5, label=f"model ({N} kernels)")
ax.grid(True)
ax.set_xlabel("cardiac phase (rad)")
ax.set_ylabel("amplitude (mV)")
ax.set_title("The mean beat and its Gaussian-kernel model: the dynamical model of the EKF/EKS")
ax.legend(loc="upper left")

# %% [markdown]
# ## EKF/EKS parameters and filtering
# The observation noise variance of the phase is that of a uniform quantization of the phase step,
# and that of the ECG is the variance of the mean beat in its first 10% (an isoelectric segment). The
# process noise covariance `Q` allows 10% deviations of the kernel amplitudes, 0.05 rad of the widths
# and centers, the beat-to-beat deviation of the heart rate and 5% of the isoelectric noise level,
# all variances scaled by `q_scale` = 10.
# %%
JJ = np.flatnonzero(peaks)
fm = fs / np.diff(JJ)  # heart rate
w = np.mean(2 * np.pi * fm)  # average heart rate (rad/s)
wsd = np.std(2 * np.pi * fm)  # heart rate standard deviation (rad/s)
y = np.vstack([phase, x])
X0 = np.array([-np.pi, 0.0])
P0 = np.diag([(2 * np.pi) ** 2, (10 * np.abs(x).max()) ** 2])
sd0 = np.mean(ECGsd[:int(np.round(len(ECGsd) / 10))])
q_scale = 10  # scale of the process noise variances
Q0 = np.diag(np.concatenate([(0.1 * OptimumParams[:N]) ** 2, (0.05 * np.ones(N)) ** 2,
                             (0.05 * np.ones(N)) ** 2, [wsd ** 2, (0.05 * sd0) ** 2]]))
Q = q_scale * Q0
R = np.diag([(w / fs) ** 2 / 12, sd0 ** 2])
Wmean = np.concatenate([OptimumParams, [w, 0.0]])
Inits = np.concatenate([OptimumParams, [w, fs]])
innov_wlen_s = 0.5  # innovations monitoring window length (s)
r_adapt_wlen_s = 3  # window length for observation covariance adaptation (s)
Xekf, Phat, Xeks, PSmoothed, _ = ecg_den_ekf_smoother(y, X0, P0, Q, R, Wmean, np.zeros(2), Inits,
                                                      innov_wlen_s, None, 1, r_adapt_wlen_s, 1)
Xekf, Xeks = Xekf[1], Xeks[1]
Phat, PSmoothed = Phat[1, 1, :], PSmoothed[1, 1, :]

# %% [markdown]
# ## Denoised ECG
# Three beats (3-6 s): (a) the EKF output and (b) the EKS output, each over the noisy ECG (gray) and
# the clean ECG (black).
#
# What to look for: both outputs recover the P and T waves that are hidden in the noisy ECG; the EKF
# output keeps more of the noise (it uses the past samples only), the EKS output is smoother.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, sharey=True, layout="constrained")
for a, X, c, name in ((ax[0], Xekf, "g", "EKF"), (ax[1], Xeks, "r", "EKS")):
    a.plot(t[zoom], x[zoom], color="0.75", lw=0.8, label="noisy ECG")
    a.plot(t[zoom], data1[zoom], "k", lw=2, label="clean ECG")
    a.plot(t[zoom], X[zoom], c, lw=1, label=f"{name} output")
    a.grid(True)
    a.set_ylabel("amplitude (mV)")
    a.legend(loc="upper right", ncol=3)
    a.margins(y=0.15)
ax[0].set_title("(a) EKF (causal) output")
ax[1].set_title("(b) EKS (forward-backward) output")
ax[1].set_xlabel("time (s)")
fig.suptitle("ECG denoising with the EKF and EKS (3-6 s)", fontsize=13)

# %% [markdown]
# ## Error envelopes
# (a) One full beat of the EKS output and the clean ECG, with the span of the zoom shaded. (b) The zoom on
# its QRS complex (0.1 s before to 0.15 s after the R-peak): the EKS output with its 1 and 3 sigma
# envelopes ($\pm\sqrt{P}$ and $\pm 3\sqrt{P}$, `PSmoothed` being the smoother's error variance of the
# ECG state) and the clean ECG. (c) The EKS error (clean minus EKS) over 3-6 s with the same
# envelopes centered on zero.
#
# What to look for: the clean ECG stays inside the 3 sigma envelope, which widens on the QRS complex
# where the model is least certain (outside the QRS the envelopes are about 0.02 and 0.06 mV, too
# thin to see at the scale of a whole beat); the error stays mostly within 1 sigma.
# %%
r0 = r_peaks[np.argmin(np.abs(t[r_peaks] - 4.5))]  # the R-peak closest to 4.5 s
beat = (t >= t[r0] - 0.1) & (t <= t[r0] + 0.15)
sd_eks = np.sqrt(PSmoothed)
full = (t >= t[r0] - 0.35) & (t <= t[r0] + 0.5)  # the whole beat: P, QRS and T
fig, axd = plt.subplot_mosaic([["beat", "qrs"], ["error", "error"]], figsize=(14, 8), layout="constrained")
axd["beat"].plot(t[full], data1[full], "k", lw=1.5, label="clean ECG")
axd["beat"].plot(t[full], Xeks[full], "r", lw=1, label="EKS output")
axd["beat"].axvspan(t[r0] - 0.1, t[r0] + 0.15, color="tab:blue", alpha=0.12, lw=0, label="the zoom of (b)")
axd["beat"].set_title("(a) One beat: the EKS output follows the clean ECG")
axd["beat"].legend(loc="upper right")
ax = [axd["qrs"], axd["error"]]
ax[0].fill_between(t[beat], Xeks[beat] - 3 * sd_eks[beat], Xeks[beat] + 3 * sd_eks[beat], color="m", alpha=0.15,
                   label="EKS $\\pm 3\\sigma$")
ax[0].fill_between(t[beat], Xeks[beat] - sd_eks[beat], Xeks[beat] + sd_eks[beat], color="c", alpha=0.4,
                   label="EKS $\\pm 1\\sigma$")
ax[0].plot(t[beat], data1[beat], "k", lw=1.5, label="clean ECG")
ax[0].plot(t[beat], Xeks[beat], "r", lw=1, label="EKS output")
ax[0].set_title("(b) Zoom on the QRS complex: the EKS output and its error envelopes")
ax[0].legend(loc="upper right", ncol=2)
ax[1].fill_between(t[zoom], -3 * sd_eks[zoom], 3 * sd_eks[zoom], color="m", alpha=0.15, label="$\\pm 3\\sigma$")
ax[1].fill_between(t[zoom], -sd_eks[zoom], sd_eks[zoom], color="c", alpha=0.4, label="$\\pm 1\\sigma$")
ax[1].plot(t[zoom], data1[zoom] - Xeks[zoom], "k", lw=0.8, label="error: clean ECG minus EKS output")
ax[1].set_title("(c) EKS error and its envelopes (3-6 s)")
ax[1].legend(loc="upper right", ncol=3)
for a in axd.values():
    a.grid(True)
    a.set_xlabel("time (s)")
    a.set_ylabel("amplitude (mV)")
    a.margins(y=0.25)

# %% [markdown]
# ## Envelope coverage and SNR
# The percentage of the clean ECG samples within the k sigma envelopes (k = 1, 2, 3) of the EKF and
# EKS, and the output SNRs (clean ECG power over the power of the error), printed and drawn.
# %%
coverage = np.array([[100 * np.mean(np.abs(data1 - X) <= k * np.sqrt(P)) for k in (1, 2, 3)]
                     for X, P in ((Xekf, Phat), (Xeks, PSmoothed))])
EKFsnr = 10 * np.log10(np.mean(data1 ** 2) / np.mean((data1 - Xekf) ** 2))
EKSsnr = 10 * np.log10(np.mean(data1 ** 2) / np.mean((data1 - Xeks) ** 2))
print("coverage (%) within 1, 2, 3 sigma (rows: EKF, EKS) =\n", np.round(coverage, 2))
print(f"input SNR = {SNR} dB, EKFsnr = {EKFsnr:.2f} dB, EKSsnr = {EKSsnr:.2f} dB")
print(f"RMS error of the EKS / mean envelope sigma = "
      f"{np.sqrt(np.mean((data1 - Xeks) ** 2)) / np.sqrt(np.mean(PSmoothed)):.2f}")

# %% [markdown]
# What to look for: (a) the EKF improves the SNR by about 8 dB and the EKS by about 10 dB; (b) the
# coverage is above the 68/95/99.7% of a nominal Gaussian error: the envelopes are conservative
# (the estimated error variance is larger than the actual one, as the printed RMS error over the
# mean envelope shows), partly because `Q` is scaled up by `q_scale`.
# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
snrs = [SNR, EKFsnr, EKSsnr]
bars = ax[0].bar(["noisy input", "EKF output", "EKS output"], snrs, color=["0.6", "g", "r"])
ax[0].bar_label(bars, fmt="%.1f dB")
ax[0].set_ylabel("SNR (dB)")
ax[0].set_ylim(0, 1.2 * max(snrs))
ax[0].set_title("(a) Output SNR")
xk = np.arange(3)
for off, cov, c, name in ((-0.25, [68.27, 95.45, 99.73], "0.7", "nominal Gaussian"), (0, coverage[0], "g", "EKF"),
                          (0.25, coverage[1], "r", "EKS")):
    ax[1].bar_label(ax[1].bar(xk + off, cov, 0.25, color=c, label=name), fmt="%.1f", fontsize=8)
ax[1].set_xticks(xk, ["1 sigma", "2 sigma", "3 sigma"])
ax[1].set_ylabel("samples within the envelope (%)")
ax[1].set_ylim(50, 112)
ax[1].set_title("(b) Envelope coverage")
ax[1].legend(loc="upper left", ncol=3, fontsize=9)
for a in ax:
    a.grid(True, axis="y")

# %% [markdown]
# ## Effect of scaling Q
# The EKF and EKS are run again with `Q` = `q_scale` x the base covariance, for `q_scale` from 0.1
# to 1000 (10 is the value used above).
#
# What to look for: a small `Q` trusts the model (the mean beat) and smooths the beat-to-beat changes
# away, a large `Q` trusts the observations and lets the noise through; the output SNR is largest
# in between, here at `q_scale` = 1 (about 2 dB above the value 10 of the legacy demo, which is kept
# above). The best `Q` depends on the record and on the noise level.
# %%
q_scales = np.array([0.1, 1, 10, 100, 1000])
snr_q = np.zeros((len(q_scales), 2))  # columns: EKF, EKS
for i, qs in enumerate(q_scales):
    xf, _, xs, _, _ = ecg_den_ekf_smoother(y, X0, P0, qs * Q0, R, Wmean, np.zeros(2), Inits,
                                           innov_wlen_s, None, 1, r_adapt_wlen_s, 1)
    snr_q[i] = [10 * np.log10(np.mean(data1 ** 2) / np.mean((data1 - xx[1]) ** 2)) for xx in (xf, xs)]
for qs, (sf, ss) in zip(q_scales, snr_q):
    print(f"q_scale = {qs:7g}: EKF {sf:5.2f} dB, EKS {ss:5.2f} dB")

fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
ax.semilogx(q_scales, snr_q[:, 0], "go-", label="EKF")
ax.semilogx(q_scales, snr_q[:, 1], "rs-", label="EKS")
ax.axhline(SNR, color="0.5", ls="--", label="input SNR")
ax.axvline(q_scale, color="k", ls=":", label=f"q_scale used above ({q_scale})")
ax.grid(True, which="both")
ax.set_xlabel("q_scale (Q = q_scale x base covariance)")
ax.set_ylabel("output SNR (dB)")
ax.set_title("Output SNR versus the process noise scale")
ax.legend(loc="lower left", fontsize=9)
plt.show()
