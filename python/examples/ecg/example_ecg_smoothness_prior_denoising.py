"""ECG denoising with smoothness priors: LTI, segment-wise, adaptive, recursive and Kalman smoothers.

A smoothness prior assumes that the clean ECG has a small second-order difference: the estimate y of
a noisy ECG x minimizes ||x - y||^2 + lambda * ||D y||^2, with D the second-order difference. This is
the Whittaker smoother, a Tikhonov (ridge) regularization of the identity: the smoothness factor
lambda trades the fidelity to the data (small lambda) against the smoothness of the output (large
lambda). The OSET smoothers solve this problem in different ways:

* `ecg_den_lti_smoother`: the whole signal at once, as the linear time-invariant filter
  1 / (1 + lambda * |D(e^jw)|^2) (zero phase);
* `ecg_den_seg_wise_smoother`: segment by segment (small linear systems), with a second round on
  shifted segments that corrects the segment borders;
* `ecg_den_seg_wise_smoother_adaptive`: segment by segment, with a smoothness factor chosen for
  each segment by `optimal_smoothness_factor` (here from the known noise variance);
* `ecg_den_seg_wise_smoother_filtfilt`: the same segment-wise solution, and its approximation by a
  recursive forward-backward filter (streaming friendly);
* `ecg_den_smoothness_priors_kf`: the stochastic counterpart, a Kalman filter and smoother of a
  second-order random walk, whose steady-state smoother equals the LTI smoother with
  lambda = R / Q (observation over driving noise variance).

`optimal_smoothness_factor` is also called directly on one segment, and `findknots` places the
knots (turning points) of one beat, which can serve as segment borders.

What to look for: lambda sets the cut-off frequency of the smoother (its frequency response); too
small a lambda leaves the noise, too large a lambda flattens the QRS complex, and the output SNR
peaks in between; the smoothers with the same lambda give the same output to a few microvolts; the
adaptive smoother chooses a different factor in every segment, from its content and the noise
level. Try a lower input SNR, or another lead.

References: E. T. Whittaker, "On a new method of graduation," Proc. Edinburgh Math. Soc., 41:63-75,
1922, doi:10.1017/S0013091500077853. P. H. C. Eilers, "A perfect smoother," Anal. Chem.,
75(14):3631-3636, 2003, doi:10.1021/ac034173t. R. Sameni, "Online filtering using piecewise
smoothness priors: Application to normal and abnormal electrocardiogram denoising," Signal
Processing, 133:52-63, 2017, doi:10.1016/j.sigpro.2016.10.019.

Python twin of matlab/examples/ecg/example_ecg_smoothness_prior_denoising.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.fft import dct, idct

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.denoising import (
    ecg_den_lti_smoother,
    ecg_den_seg_wise_smoother,
    ecg_den_seg_wise_smoother_adaptive,
    ecg_den_seg_wise_smoother_filtfilt,
    ecg_den_smoothness_priors_kf,
    optimal_smoothness_factor,
)
from oset.ecg.modeling import findknots
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng

# %% [markdown]
# ## Data: 8 s of lead II with white noise at 10 dB SNR
# Record ecg_0011 (PTB Diagnostic ECG Database, 1000 Hz, in mV), lead II. The baseline is removed by
# subtracting a zero-phase lowpass at 0.7 Hz (below the heart rate, about 60 beats per minute).
# Uniform white noise (rand after rng(0), the same numbers in MATLAB and Python) is scaled to an
# SNR of 10 dB, a typical level of an ambulatory recording. The baseline-corrected recording is the
# reference of every SNR below (it is itself nearly noise-free).
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
lead = 1  # lead II (0-based; 2 in MATLAB)
duration = 8.0  # s: about eight beats, quick to run
s = rec["data"][lead, :round(duration * fs)]
s = s - lp_filter_zero_phase(s, 0.7 / fs)  # 0.7 Hz: below the heart rate
snr_in = 10.0  # dB
rng(0)
noise = rand(1, len(s)).ravel() - 0.5
noise = noise * np.std(s) / np.std(noise) * 10 ** (-snr_in / 20)
noise_var = np.var(noise)  # mV^2, the known noise variance
x = s + noise
t = np.arange(len(x)) / fs


def snr(y):
    return 10 * np.log10(np.sum(s ** 2) / np.sum((np.ravel(y) - s) ** 2))


print(f"fs = {fs:g} Hz, {len(x)} samples, noise variance {noise_var:.4g} mV^2, input SNR {snr(x):.2f} dB")

# %% [markdown]
# ## What lambda means: the frequency response of the LTI smoother
# On a long signal the minimizer is the zero-phase filter H(f) = 1 / (1 + lambda * (2 - 2 cos w)^2),
# w = 2 pi f / fs. Its gain is 1 at DC and falls as f^-4 above the cut-off; for large lambda the
# half-amplitude frequency (H = 1/2) is close to w = lambda^(-1/4), and the half-power frequency
# (H^2 = 1/2) is close to w = ((sqrt(2) - 1) / lambda)^(1/4), about 0.8 times lower. Each factor 10
# of lambda lowers the cut-off by 10^(1/4) = 1.8. What to look for: lambda = 100 (thick curve) keeps
# the ECG band up to about 40 Hz (half power; half amplitude at about 50 Hz) and attenuates the white
# noise above it.
# %%
f = np.linspace(0, fs / 2, 2001)  # Hz
w = 2 * np.pi * f / fs  # rad/sample
lam_list = [1.0, 10.0, 100.0, 1e3, 1e4, 1e5]  # smoothness factors of the sweeps (dimensionless)


def half_power_hz(lam_):
    """Half-power frequency (Hz) of 1 / (1 + lambda (2 - 2 cos w)^2)."""
    return np.arccos(1 - np.sqrt((np.sqrt(2) - 1) / lam_) / 2) * fs / (2 * np.pi)


lam_colors = plt.cm.viridis(np.linspace(0, 0.9, len(lam_list)))  # one color per lambda, dark to light
plt.figure(figsize=(11, 4.5))
for lam_, c in zip(lam_list, lam_colors):
    h = 1 / (1 + lam_ * (2 - 2 * np.cos(w)) ** 2)
    plt.semilogx(f[1:], 20 * np.log10(h[1:]), color=c, lw=3 if lam_ == 100 else 1.2,
                 label=f"lambda = {lam_:g}: half power at {half_power_hz(lam_):.0f} Hz")
    plt.plot(half_power_hz(lam_), -10 * np.log10(2), "o", color=c)
plt.axhline(-10 * np.log10(2), color="k", ls="--", lw=0.8)
plt.text(1.2, -6.5, "half power (-3 dB)", fontsize=9)
plt.ylim(-60, 3)
plt.xlim(1, fs / 2)
plt.title("A larger lambda lowers the cut-off frequency of the smoother (factor 1.8 per decade)")
plt.xlabel("frequency (Hz)")
plt.ylabel("gain |H(f)| (dB)")
plt.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
plt.grid(True, which="both", alpha=0.3)
plt.tight_layout()

# %% [markdown]
# The dots mark the half-power frequency of each factor: from about 130 Hz (lambda = 1) down to
# about 7 Hz (lambda = 100 000), where even the QRS complex (energy up to about 40 Hz) is cut.
#
# ## Smoothers with a fixed smoothness factor
# lambda = 100 for the second-order difference (half power at about 40 Hz).
# `ecg_den_seg_wise_smoother` penalizes lambda_^2 * ||D y||^2 (its factor enters squared), so it is
# given sqrt(100) = 10 to solve the same problem, on segments of 200 samples (200 ms, a few segments
# per beat) with 3 guard samples on each side. `ecg_den_seg_wise_smoother_filtfilt` uses
# lambda = 100 (mode 0) on segments of 300 samples (300 ms). The Kalman smoother uses the known noise
# variance R and Q = R / lambda, its fixed-R mode (gamma = 1) and no adaptation of Q (the adaptation
# window, 100 samples, is then unused); X0 and P0 are left to their defaults (a constant signal equal
# to the first sample, and a large initial covariance).
#
# The figure zooms on two beats. What to look for: the LTI output (red) follows the recording through
# the P wave, the QRS complex and the T wave; only the R peak is slightly lower.
# %%
lam = 100.0  # smoothness factor (dimensionless): half power at about 40 Hz at 1000 Hz
diff_order = 2  # second-order difference
seg_len = 200  # samples (200 ms) per segment of ecg_den_seg_wise_smoother
guard = 3  # guard samples on each side of the second-round segments
knots_len = 300  # samples (300 ms) per segment of the segment-wise smoothers with knots

results = {}
results["ecg_den_lti_smoother"] = ecg_den_lti_smoother(x, diff_order, lam, 0)
results["ecg_den_seg_wise_smoother"] = ecg_den_seg_wise_smoother(x, diff_order, seg_len, np.sqrt(lam), guard,
                                                                 guard, False, False)[0]
s1, s2, s3, _, _ = ecg_den_seg_wise_smoother_filtfilt(x, lam, 0, diff_order, knots_len)
results["seg_wise_filtfilt (matrix)"] = s2
results["seg_wise_filtfilt (recursive)"] = s3
kf = ecg_den_smoothness_priors_kf(x, diff_order, noise_var, noise_var / lam, 1, False, 100, X0=None, P0=None)
results["ecg_den_smoothness_priors_kf"] = kf[1]
for name, y in results.items():
    print(f"{name:30s} output SNR {snr(y):6.2f} dB")

zoom = (1.4, 3.4)  # s: two beats
y_lti = np.ravel(results["ecg_den_lti_smoother"])
plt.figure(figsize=(14, 4.5))
plt.plot(t, x, color="0.7", lw=0.6, label=f"noisy ({snr(x):.1f} dB)")
plt.plot(t, s, "k", lw=1, label="original recording (reference)")
plt.plot(t, y_lti, "r", lw=1.2, label=f"ecg_den_lti_smoother, lambda = 100 ({snr(y_lti):.1f} dB)")
plt.xlim(*zoom)
plt.title("lambda = 100 removes most of the white noise and keeps the P, QRS and T waves")
plt.xlabel("time (s)")
plt.ylabel("lead II (mV)")
plt.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# The output SNR rises from 10 dB to about 20 dB; the remaining error is the noise inside the
# passband (below about 40 Hz), which no smoother of this kind can separate from the ECG.
#
# ## Five implementations, one solution
# The four other fixed-lambda smoothers solve the same problem by segments, by recursion or by a
# Kalman smoother. Rather than overlaying five nearly identical curves, the figure shows the absolute
# difference of each from the LTI output, in microvolts on a log scale (floored at 1e-4 uV), over the
# whole 8 s; the dotted lines are the borders of the 300 ms segments. What to look for: the three
# exact solvers (segment-wise, segment-wise matrix and Kalman smoother) coincide with the LTI output
# to far below a microvolt except in the first and last samples of the record, where the LTI filter
# and the exact solutions treat the ends differently; the recursive approximation has short transients at its
# segment borders (up to a few tenths of a millivolt).
# %%
fig, ax = plt.subplots(figsize=(14, 4.5))
for name, y in results.items():
    if name != "ecg_den_lti_smoother":
        d = 1000 * np.abs(np.ravel(y) - y_lti)  # uV
        print(f"{name:30s} |difference from LTI| (0.5 to 7.5 s): max {d[500:7500].max():.3g} uV")
        ax.semilogy(t, np.maximum(d, 1e-4), lw=0.8, label=f"{name} ({snr(y):.2f} dB)")
for tb in np.arange(knots_len, len(x), knots_len) / fs:
    ax.axvline(tb, color="0.6", ls=":", lw=0.6)
ax.set_title("Three exact solvers match the LTI output; the recursive approximation has transients at its "
             "segment borders")
ax.set_xlabel("time (s)")
ax.set_ylabel("|difference from LTI output| (uV)")
ax.set_xlim(t[0], t[-1])
ax.set_ylim(1e-4, 1e3)
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
ax.grid(True, which="major", alpha=0.3)
plt.tight_layout()

# %% [markdown]
# With the same lambda the five outputs have the same SNR to about 0.2 dB: the choice between them is
# one of computation (whole signal, segments, streaming, Kalman), not of result; the recursive
# approximation trades a small error at the segment borders for a streaming implementation.
#
# ## Choosing lambda: its effect on the QRS complex
# The LTI smoother is run for lambda from 1 to 100 000 (one per decade). The figure shows one whole beat
# (left, the zoomed span shaded) and zooms on its QRS complex (right, 200 ms). What to look for: a small lambda
# leaves the noise on the QRS; a large lambda
# lowers and widens the R peak and fills the S wave.
# %%
qrs = (1.60, 1.80)  # s: one QRS complex, with its onset and the ST segment
beat_view = (1.40, 2.35)  # s: the whole beat, P wave to T wave
fig, ax = plt.subplots(1, 2, figsize=(15, 4.8), sharey=True, gridspec_kw={"width_ratios": [1, 1.2]})
for a in ax:
    a.plot(t, x, color="0.75", lw=0.8, label="noisy")
    a.plot(t, s, "k", lw=2, label="original recording")
for lam_, c in zip(lam_list, lam_colors):
    y_lam = np.ravel(ecg_den_lti_smoother(x, diff_order, lam_, 0))
    for a in ax:
        a.plot(t, y_lam, color=c, lw=1.2, label=f"lambda = {lam_:g}")
ax[0].axvspan(*qrs, color="tab:blue", alpha=0.12, lw=0)
ax[0].set_xlim(*beat_view)
ax[0].set_title("The whole beat (shaded: the zoom)")
ax[0].set_ylabel("lead II (mV)")
ax[1].set_xlim(*qrs)
ax[1].set_title("Zoom on the QRS complex")
ax[1].legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
for a in ax:
    a.set_xlabel("time (s)")
    a.grid(True)
fig.suptitle("Too small a lambda keeps the noise; too large a lambda flattens and widens the R peak")
fig.tight_layout()

# %% [markdown]
# lambda = 1 to 100 track the R peak; from lambda = 1000 on, the R peak loses a visible part of its
# amplitude.
#
# ## Choosing lambda: the output SNR
# The same smoother is swept finely (four values per decade, from 0.1 to 10^6) and the output SNR is
# plotted against lambda. What to look for: the SNR has a maximum at an intermediate lambda, and falls
# on both sides (noise left on one side, ECG removed on the other).
# %%
lam_sweep = 10 ** np.arange(-1, 6.01, 0.25)  # dimensionless: 0.1 to 10^6, four points per decade
snr_sweep = np.array([snr(ecg_den_lti_smoother(x, diff_order, v, 0)) for v in lam_sweep])
best = int(np.argmax(snr_sweep))
print(f"best lambda of the sweep {lam_sweep[best]:.3g}: output SNR {snr_sweep[best]:.2f} dB "
      f"(lambda = 100: {snr(y_lti):.2f} dB)")
plt.figure(figsize=(10, 4.5))
plt.semilogx(lam_sweep, snr_sweep, "o-", label="ecg_den_lti_smoother")
plt.axhline(snr_in, color="k", ls="--", lw=0.8, label=f"input SNR ({snr_in:g} dB)")
plt.plot(lam, snr(y_lti), "rs", ms=9, label=f"lambda = 100 ({snr(y_lti):.1f} dB)")
plt.plot(lam_sweep[best], snr_sweep[best], "g*", ms=14,
         label=f"best lambda = {lam_sweep[best]:.3g} ({snr_sweep[best]:.1f} dB)")
plt.title("The output SNR peaks at an intermediate lambda")
plt.xlabel("smoothness factor lambda (dimensionless)")
plt.ylabel("output SNR (dB)")
plt.legend(loc="lower center", fontsize=8)
plt.grid(True, which="both", alpha=0.3)
plt.tight_layout()

# %% [markdown]
# The curve is flat near its maximum: the choice of lambda is not critical within a decade, but a
# wrong order of magnitude costs several dB. On a real recording the clean ECG is unknown, so lambda
# is chosen from the data: the adaptive smoother below and `optimal_smoothness_factor` do it from
# the noise variance.
#
# ## Adaptive smoother: one smoothness factor per segment
# Mode 3 of `ecg_den_seg_wise_smoother_adaptive` chooses, in each 300-sample segment, the factor
# for which the residual ||x - y||^2 equals the number of samples times the noise variance (the
# discrepancy principle); here the noise variance is known. What to look for: the factor (blue,
# log scale) is lowest in the segments that hold a QRS complex (the signal varies fast, so little
# smoothing fits the noise budget) and up to 10^5 or more in the flat segments between beats. A
# segment where even the maximal smoothing (a straight line, for the second-order difference) leaves
# less residual than the noise budget gets lambda = Inf, drawn at the top of the axis (dashed).
# %%
out = ecg_den_seg_wise_smoother_adaptive(x, noise_var, 3, diff_order, knots_len)
y_adapt = np.ravel(out[1])
lambdas = np.ravel(out[3])
print(f"seg_wise_smoother_adaptive output SNR {snr(y_adapt):6.2f} dB")
print(f"adaptive factors per sample: min {lambdas.min():.3g}, median {np.median(lambdas):.3g}, "
      f"max {lambdas.max():.3g}")

lam_top = 1e7  # where lambda = Inf is drawn (above every finite factor here)
fig, ax = plt.subplots(figsize=(14, 4.5))
ax_ecg = ax.twinx()
ax_ecg.plot(t, x, color="0.7", lw=0.5)
ax_ecg.set_ylabel("noisy lead II (mV)", color="0.4")
ax.semilogy(t, np.where(np.isinf(lambdas), np.nan, lambdas), "b", lw=1.5)
ax.semilogy(t, np.where(np.isinf(lambdas), lam_top, np.nan), "b--", lw=2.5)
ax.set_ylim(30, 3 * lam_top)
ax.set_ylabel("lambda (dimensionless)", color="b")
ax.set_zorder(ax_ecg.get_zorder() + 1)
ax.patch.set_visible(False)
ax.set_xlim(t[0], t[-1])
ax.grid(True, which="both", alpha=0.3)
ax.set_xlabel("time (s)")
ax.text(t[np.argmax(np.isinf(lambdas))], 1.6 * lam_top, "lambda = Inf", color="b", fontsize=9)
ax.set_title(f"The adaptive smoother picks a low lambda on the QRS complexes and a high one between beats "
             f"(output {snr(y_adapt):.1f} dB)")
plt.tight_layout()

# %% [markdown]
# The adaptive smoother needs no clean reference, only the noise variance, and its output SNR
# (printed, about 20.2 dB) is slightly above that of the best fixed lambda of the sweep: smoothing
# the flat segments more and the QRS complexes less is better than one compromise for all.
#
# ## The smoothness factor of one segment (optimal_smoothness_factor)
# In an orthonormal DCT basis the second-order difference is (nearly) diagonal, with the singular
# values ss = 2 - 2 cos(pi k / N), so the costs of any lambda are closed-form sums and the smoothed
# segment is y = IDCT(DCT(x) / (1 + lambda ss^2)). The segment is 400 samples (400 ms, one QRS
# complex and the start of the T wave); bisection accuracy 1e-6 with at most 100 iterations;
# forgetting factor 1 (a single segment: no memory of a previous one, whose factor is set to Inf).
# Mode 3 returns the discrepancy factor (fidelity cost per sample equal to the noise variance);
# mode 7 starts from it, sweeps gamma = 1/lambda linearly over 40 values between gamma/100 and
# 100 gamma, and keeps the point of the sweep with the smallest sum of the fidelity cost per sample
# and the smoothness cost.
#
# The figure: (left) the trade-off curve of the two costs for lambda from 0.01 to 10^7 (gray,
# computed in closed form; lambda grows from left to right), the 40 points of the mode-7 sweep
# (blue), the discrepancy factor (green, on the noise-variance line by construction) and the mode-7
# choice (red); (right) the whole beat, with the segment (shaded) smoothed with both. What to look for: the
# curve bends near the
# noise-variance line, the knee between fitting the noise (left branch, steep) and removing the ECG
# (right branch); both factors lie in the knee, the mode-7 one slightly toward less smoothing.
# %%
i0, i1 = 1550, 1950  # samples: 1.55 to 1.95 s (0-based; 1551 to 1950 in MATLAB)
seg = x[i0:i1]
N = len(seg)
xx = dct(seg, norm="ortho")
ss = 2 - 2 * np.cos(np.pi * np.arange(N) / N)
sweep_len = 40  # points of the mode-7 sweep
sweep_factor = 100.0  # range factor of the mode-7 sweep
osf_args = (noise_var, np.inf, np.std(x), 1e-6, 100, 1.0, sweep_len, sweep_factor)
lam_disc = optimal_smoothness_factor(xx, np.zeros(N), ss, 3, *osf_args)[0]
lam_lc, cc, ee, Lc, Le = optimal_smoothness_factor(xx, np.zeros(N), ss, 7, *osf_args)


def costs(lam_):
    """Fidelity cost per sample (mV^2) and smoothness cost (mV^2) of one lambda on the segment."""
    yk = xx / (1 + lam_ * ss ** 2)
    return np.mean((xx - yk) ** 2), np.sum((ss * yk) ** 2)


curve = np.array([costs(v) for v in 10 ** np.arange(-2, 7.01, 0.05)])
y_disc = idct(xx / (1 + lam_disc * ss ** 2), norm="ortho")
y_lc = idct(xx / (1 + lam_lc * ss ** 2), norm="ortho")
print(f"optimal_smoothness_factor: mode 3 lambda = {lam_disc:.4g} (residual per sample "
      f"{np.mean((seg - y_disc) ** 2):.4g} mV^2, noise variance {noise_var:.4g} mV^2), "
      f"mode 7 lambda = {lam_lc:.4g}")
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
ax[0].loglog(curve[:, 0], curve[:, 1], color="0.6", lw=2, label="lambda = 0.01 to 10^7 (closed form)")
ax[0].loglog(np.ravel(Lc), np.ravel(Le), "b.", ms=6, label=f"mode-7 sweep ({sweep_len} points)")
ax[0].loglog(*costs(lam_disc), "gs", ms=10, label=f"mode 3 (discrepancy): lambda = {lam_disc:.3g}")
ax[0].loglog(*costs(lam_lc), "r*", ms=14, label=f"mode 7 (sweep minimum): lambda = {lam_lc:.3g}")
ax[0].axvline(noise_var, color="k", ls="--", lw=0.8, label="noise variance")
ax[0].set_title("Fidelity against smoothness: the two choices of optimal_smoothness_factor")
ax[0].set_xlabel("fidelity cost per sample (mV^2)")
ax[0].set_ylabel("smoothness cost ||D y||^2 (mV^2)")
ax[0].legend(loc="lower left", fontsize=8)
ax[0].grid(True, which="both", alpha=0.3)
i_beat = slice(round(beat_view[0] * fs), round(beat_view[1] * fs))  # the whole beat around the segment
ax[1].axvspan(t[i0], t[i1], color="tab:blue", alpha=0.1, lw=0, label="the segment")
ax[1].plot(t[i_beat], x[i_beat], color="0.7", lw=0.8, label="noisy")
ax[1].plot(t[i_beat], s[i_beat], "k", label="original recording")
ax[1].plot(t[i0:i1], y_disc, "g", lw=1.5, label=f"mode 3, lambda = {lam_disc:.3g}")
ax[1].plot(t[i0:i1], y_lc, "r", lw=1.5, label=f"mode 7, lambda = {lam_lc:.3g}")
ax[1].set_title("The 400 ms segment (shaded) in its beat, smoothed with the two factors")
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("lead II (mV)")
ax[1].legend(loc="upper right", fontsize=8)
ax[1].grid(True)
plt.tight_layout()

# %% [markdown]
# Both factors keep the QRS complex and remove most of the noise; the discrepancy factor (the larger)
# lowers the R peak a little more. The sum minimized by mode 7 adds a cost per sample to a total cost,
# so its choice depends on the segment length and on the sweep; mode 3 needs the noise variance.
#
# ## Knots of one beat (findknots)
# `findknots` places the knots one by one on the sample farthest from the polyline through the
# current knots: they fall on the turning points of the beat. Thirteen knots (the two end samples
# and eleven turning points) are placed on the original recording over one full beat, from 1.45 to
# 2.35 s (P wave, QRS complex and T wave). The indexes are 1-based in MATLAB and 0-based in Python
# (they differ by one). What to look for: the knots gather where the waveform bends fast (the QRS
# complex) and few are needed on the slow P and T waves.
# %%
b0, b1 = 1450, 2350  # samples: 1.45 to 2.35 s, one beat (0-based; 1451 to 2350 in MATLAB)
beat = s[b0:b1]
n_knots = 13  # two end samples and eleven turning points
k = np.ravel(findknots(beat, n_knots))
print("knots (0-based samples of the beat):", k)
plt.figure(figsize=(14, 4.5))
plt.plot(t[b0:b1], beat, color="0.5", lw=1.5, label="lead II (original recording)")
plt.plot(t[b0 + k], beat[k], "ro--", lw=1, label=f"{n_knots} knots and their polyline")
plt.title("findknots: the knots fall on the turning points of the beat, densest on the QRS complex")
plt.xlabel("time (s)")
plt.ylabel("lead II (mV)")
plt.legend(loc="upper right")
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# The polyline through thirteen points already outlines the P wave, the QRS complex and the T wave;
# segments bounded by such knots are the natural pieces of the segment-wise smoothers.
