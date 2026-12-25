r"""QT interval estimation by Gaussian fits of the Q and T waves: segments of interest, maximum
likelihood (ML) and Bayesian (BYS) fits, and the multilead analysis.

The QT interval (from the Q-wave onset to the T-wave offset) is a key measure of ventricular
repolarization; its prolongation is a marker of arrhythmia risk. Its automatic measurement is
difficult because the T-wave offset is gradual. Model-based methods fit Gaussian kernels to the Q
and T waves in a segment of interest around each beat, and define the wave onset and offset as the
kernel center $\mp \beta$ times its width (Fattahi and Sameni, 2022). Here $\beta = 3$: three
widths hold 99.7% of the kernel's area.

This example covers the whole chain on lead II of a PTB record:

1. segments of interest: fixed, RR-based (`ecg_waves_soi_rr`) and knot-based (`ecg_waves_soi_k`);
2. QT intervals with the three segment choices (`qt_int_gaus_fit` with `soi_method` `'fixed'`, `'rr'`, `'knots'`);
3. maximum likelihood (least-squares) fits of the kernels (`qt_params_gaus_fit_cl`), shown on the
   whole record and zoomed on two beats;
4. Bayesian (maximum a posteriori) fits of a noisy ECG, with the ML estimates as the prior, and how
   the prior keeps the QT stable as the noise grows;
5. the fit quality and the QT of every lead, and the QT distributions of the leads
   (`qt_analysis_gaussian_fit`).

What to look for: on lead II the kernels follow the Q and T waves and the QT is stable from beat to
beat; the Bayesian fits stay within a few ms of the clean-ECG QT down to 10 dB SNR, where the ML
fits fail on some beats; across leads, the QT is reliable only where the waves are well fitted, which
the box plots of the last figure summarize.

Python counterpart of matlab/examples/ecg/example_qt_interval_gaussian_fit.m (sample record
ecg_0010, the legacy ecgptb.mat).

Reference: D. Fattahi and R. Sameni, "Cramer-Rao Lower Bounds of Model-Based Electrocardiogram
Parameter Estimation," IEEE Transactions on Signal Processing 70 (2022): 3181-3192.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import colon, randn
from oset.ecg.delineation import (
    ecg_waves_soi_k,
    ecg_waves_soi_rr,
    qt_analysis_gaussian_fit,
    qt_int_gaus_fit,
    qt_params_gaus_fit_cl,
)
from oset.ecg.modeling import gaus_val
from oset.ecg.peak_detection import peak_det_amp_threshold
from oset.generic.filters import baseline_sliding_window
from oset.generic.quantization import mround
from oset.generic.random import rng


# %% [markdown]
# ## Helpers
# `qt_params_gaus_fit_cl` fits each kernel to its segment minus a local level: the Q segment minus
# the isoelectric level (mean of the 40 ms before the segment) and the T segment minus the ST level
# (mean from 40 to 100 ms after the R-peak). `wave_levels` recomputes these levels, so that the
# kernels can be drawn on the ECG, and `fit_r2` measures the fit quality as the fraction of the
# segment variance explained by the kernel ($R^2$; 1 is a perfect fit).
# %%
def wave_levels(x, fs, r, soi_q):
    """Isoelectric (Q) and ST (T) levels of the beat at R-peak sample r, as in qt_params_gaus_fit_cl."""
    q_on = int(np.floor(soi_q[0] * fs))
    iq = np.clip(r + np.arange(q_on - int(np.floor(0.04 * fs)), q_on + 1), 0, len(x) - 1)
    it = r + np.arange(int(np.floor(0.04 * fs)), int(np.floor(0.1 * fs)) + 1)
    return np.mean(x[iq]), np.mean(x[it])


def fit_r2(x, fs, r, seg, par, level):
    """Fraction of the variance of segment seg (s from the R-peak) explained by the kernel par."""
    k = np.arange(int(np.floor(seg[0] * fs)), int(np.ceil(seg[1] * fs)) + 1)
    y = x[r + k] - level
    return 1 - np.sum((y - gaus_val(k / fs, par)) ** 2) / np.sum((y - np.mean(y)) ** 2)


def plot_beat(ax, x, fs, r, params, soi, wave, j, color, label):
    """Kernels of beat j (drawn on their local levels) and its Q onset and T offset, in ms from the R-peak."""
    lq, lt = wave_levels(x, fs, r, soi["q"][j])
    tq = colon(soi["q"][j, 0], 1 / fs, soi["q"][j, 1])
    tt = colon(soi["t"][j, 0], 1 / fs, soi["t"][j, 1])
    ax.plot(1000 * tq, lq + gaus_val(tq, params["q"][:, j]), color=color, linewidth=2, label=label)
    ax.plot(1000 * tt, lt + gaus_val(tt, params["t"][:, j]), color=color, linewidth=2)
    for b in (wave["q"][0, j], wave["t"][1, j]):
        ax.axvline(1000 * b, color=color, linestyle="--")


# %% [markdown]
# ## Data and R-peaks
# 10 s of the 15-lead PTB record, converted to mV with the ADC gains of the record. The baseline is
# removed with a 0.75 s median filter followed by a 0.9 s moving average (windows longer than the
# QRS complex and the T wave, so these are not distorted), and the R-peaks of lead II are detected
# with an expected heart rate of 70 beats per minute.
# %%
rec = load_sample("ecg_0010")
fs = rec["fs"]
n0, n1 = int(10 * fs), int(20 * fs)
ecg = (rec["data"][:, n0:n1] - rec["adc_zero"].T) / rec["adc_gain"].T
ecg = ecg - baseline_sliding_window(baseline_sliding_window(ecg, int(mround(0.75 * fs)), "md"),
                                    int(mround(0.9 * fs)), "mn")
ch = 1  # lead II
x = ecg[ch]
tst = np.arange(len(x)) / fs
_, rpeaks = peak_det_amp_threshold(x, 70 / 60 / fs, 0.6, 2, "MEDIAN")
print(f"{len(rpeaks)} beats, sampling frequency {fs:g} Hz")

# %% [markdown]
# ## Segments of interest
# The kernels are fitted inside a segment of interest of each wave (s, relative to the R-peak). The
# fixed segments are 80 to 20 ms before the R-peak (Q wave) and 100 to 500 ms after it (T wave);
# `ecg_waves_soi_rr` adapts the segments to the RR intervals and `ecg_waves_soi_k` places them
# between knots of the beat.
# %%
soi_fixed = {"q": [-0.080, -0.020], "t": [0.1, 0.5]}
_, Q, _, _, T = ecg_waves_soi_rr(x, rpeaks, True)
soi_rr = {"q": Q[:, [0, 2]] / fs, "t": T[:, [0, 2]] / fs}
_, Q, _, _, T = ecg_waves_soi_k(x, rpeaks, True)
soi_k = {"q": Q[:, [0, 2]] / fs, "t": T[:, [0, 2]] / fs}
print("Median T segment (s): RR-based", np.round(np.nanmedian(soi_rr["t"], axis=0), 3),
      "knot-based", np.round(np.nanmedian(soi_k["t"], axis=0), 3))

# %% [markdown]
# ## QT intervals with the three segment choices
# `qt_int_gaus_fit` fits the kernels in the segments chosen by its `soi_method`: `'fixed'`,
# `'rr'` (`ecg_waves_soi_rr`) or `'knots'` (`ecg_waves_soi_k`), the segments of the previous cell.
# %%
qt_fixed = qt_int_gaus_fit(x, fs, "fixed", rpeaks, 3, 3)
qt_rr = qt_int_gaus_fit(x, fs, "rr", rpeaks, 3, 3)
qt_knots = qt_int_gaus_fit(x, fs, "knots", rpeaks, 3, 3)
print(f"Median QT (ms): fixed {1000 * np.nanmedian(qt_fixed):.1f}, RR-based {1000 * np.nanmedian(qt_rr):.1f}, "
      f"knot-based {1000 * np.nanmedian(qt_knots):.1f}")

# %% [markdown]
# ## Maximum likelihood fit
# One kernel per wave, fitted by least squares in the fixed segments.
#
# **Figure: the ML Q onsets and T offsets on the whole record.** Each shaded span is the QT
# interval of one beat; the boundaries fall at the same place on every beat.
# %%
ml_params, _, soi_ml, wave_ml, qt_ml = qt_params_gaus_fit_cl(x, fs, rpeaks, None, soi_fixed, None, None, 3)
q_on = rpeaks + np.floor(fs * wave_ml["q"][0]).astype(int)
t_off = rpeaks + np.floor(fs * wave_ml["t"][1]).astype(int)
plt.figure(figsize=(14, 3.5))
for a, b in zip(q_on, t_off):
    plt.axvspan(tst[a], tst[b], color="tab:orange", alpha=0.2, linewidth=0)
plt.plot(tst, x, "k", linewidth=0.8, label="lead II")
plt.plot(tst[q_on], x[q_on], "g>", label="Q onset")
plt.plot(tst[t_off], x[t_off], "r<", label="T offset")
plt.xlabel("time (s)")
plt.ylabel("amplitude (mV)")
plt.title("ML QT intervals (shaded) on lead II")
plt.legend(loc="upper right")
plt.grid(True)
plt.show()

# %% [markdown]
# ## Gaussian kernels on the best and the worst fitted beats
# **Figure: the Gaussian kernels on the best and the worst fitted beats.** The kernels (red) are
# drawn on their local levels over their segments of interest (shaded); the dashed lines are the Q
# onset and the T offset (kernel center $\mp 3$ widths). Even on the worst fitted beat the T kernel
# follows the T wave and the T offset sits where the wave returns to the baseline.
# %%
r2_ml = np.zeros(len(rpeaks))
for j, r in enumerate(rpeaks):
    lq, lt = wave_levels(x, fs, r, soi_ml["q"][j])
    r2_ml[j] = min(fit_r2(x, fs, r, soi_ml["q"][j], ml_params["q"][:, j], lq),
                   fit_r2(x, fs, r, soi_ml["t"][j], ml_params["t"][:, j], lt))
print("Fit quality R^2 (lower of the Q and T fits) of each beat:", np.round(r2_ml, 2))
twin = np.arange(int(np.floor(-0.15 * fs)), int(np.ceil(0.55 * fs)) + 1)  # 150 ms before to 550 ms after the R-peak
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5), sharey=True)
for ax, j, name in zip(axs, (int(np.argmax(r2_ml)), int(np.argmin(r2_ml))), ("best", "worst")):
    r = rpeaks[j]
    for w in ("q", "t"):
        ax.axvspan(1000 * soi_ml[w][j, 0], 1000 * soi_ml[w][j, 1], color="0.9")
    ax.plot(1000 * twin / fs, x[r + twin], "k", label="lead II")
    plot_beat(ax, x, fs, r, ml_params, soi_ml, wave_ml, j, "tab:red", "Gaussian kernels")
    ax.set_title(f"{name} fitted beat ({j + 1} of {len(rpeaks)}): R^2 = {r2_ml[j]:.2f}, "
                 f"QT = {1000 * qt_ml[j]:.0f} ms")
    ax.set_xlabel("time from the R-peak (ms)")
    ax.grid(True)
axs[0].set_ylabel("amplitude (mV)")
axs[0].legend(loc="upper right")
plt.show()

# %% [markdown]
# ## Bayesian fit of a noisy ECG
# White noise is added at an SNR of 400 (as a power ratio, 26 dB), and the kernels are fitted as
# maximum a posteriori estimates, with the mean and covariance of the ML estimates of all the beats
# as the prior.
# %%
var_noise = np.var(x, ddof=1) / 400
rng(1)  # noise seed
xn = x + np.sqrt(var_noise) * randn(1, len(x)).ravel()
pr_mu = {k: np.nanmean(ml_params[k], axis=1) for k in ("q", "t")}
pr_cov = {k: np.cov(ml_params[k][:, ~np.isnan(ml_params[k]).any(axis=0)]) for k in ("q", "t")}
bys_params, _, soi_bys, wave_bys, qt_bys = qt_params_gaus_fit_cl(xn, fs, rpeaks, None, soi_ml, None, None, 3,
                                                                 pr_mu, pr_cov, var_noise)
print(f"Median QT (ms): ML {1000 * np.nanmedian(qt_ml):.1f}, Bayesian (noisy ECG) {1000 * np.nanmedian(qt_bys):.1f}")

# %% [markdown]
# ## The prior as the noise grows
# The same comparison at lower SNRs: the RMS difference between the QT of the noisy ECG and the ML
# QT of the clean ECG, for ML (no prior) and Bayesian fits, and the number of beats whose ML QT is
# more than 50 ms off. Each SNR uses the same noise seed.
# %%
snr_db = np.array([26, 20, 15, 10])
err = np.zeros((2, len(snr_db)))
for i, s in enumerate(snr_db):
    v = np.var(x, ddof=1) / 10 ** (s / 10)
    rng(1)
    xs = x + np.sqrt(v) * randn(1, len(x)).ravel()
    ml_s, _, _, wave_mls, qt_mls = qt_params_gaus_fit_cl(xs, fs, rpeaks, None, soi_fixed, None, None, 3)
    bys_s, _, _, wave_bys_s, qt_bys_s = qt_params_gaus_fit_cl(xs, fs, rpeaks, None, soi_ml, None, None, 3,
                                                               pr_mu, pr_cov, v)
    err[:, i] = [np.sqrt(np.nanmean((1000 * (q - qt_ml)) ** 2)) for q in (qt_mls, qt_bys_s)]
    print(f"SNR {s} dB: RMS QT difference ML {err[0, i]:.1f} ms, Bayesian {err[1, i]:.1f} ms; "
          f"ML fits more than 50 ms off: {int(np.sum(np.abs(qt_mls - qt_ml) > 0.05))} of {len(rpeaks)} beats")

# %% [markdown]
# ## QT error against the SNR
# **Figure: the QT error against the SNR (logarithmic scale).** Without a prior, the ML error grows
# by one to two orders of magnitude as the SNR falls to 10 dB: on some beats the unbounded Q kernel
# drifts out of its segment and the QT is off by tens to hundreds of ms. The Bayesian fits stay
# within a few ms of the clean-ECG QT. The failing beats and their errors differ between MATLAB and
# Python: the noise draws agree only statistically, and the two least-squares solvers (lsqnonlin,
# least_squares) end at different points on these ill-posed fits (see the help of
# `qt_params_gaus_fit_cl`).
# %%
plt.figure(figsize=(8, 4.5))
plt.semilogy(snr_db, err[0], "o-", label="ML (no prior)")
plt.semilogy(snr_db, err[1], "s-", label="Bayesian (prior: ML fits of the clean ECG)")
plt.gca().invert_xaxis()
plt.xlabel("SNR (dB)")
plt.ylabel("RMS QT difference to the clean ECG (ms)")
plt.title("QT of the noisy lead II, ML against Bayesian fits")
plt.legend()
plt.grid(True, which="both")
plt.show()

# %% [markdown]
# ## The worst ML beat at 10 dB SNR
# **Figure: the worst ML beat at 10 dB SNR.** Inside the Q segment, the ML Q kernel (orange) of the
# noisy ECG (grey) looks like a good fit, but it is the tail of a kernel centered far outside the
# segment (printed below): its Q onset (center minus 3 widths) is off the axis and the QT is
# meaningless. The Bayesian kernels (red) stay on the Q and T waves found by the ML fit of the clean
# ECG (blue). Bounds on the kernel centers (the `lb` and `ub` inputs) are the other remedy.
# %%
j = int(np.nanargmax(np.abs(qt_mls - qt_ml)))
r = rpeaks[j]
print(f"Beat {j + 1}, ML Q kernel of the noisy ECG: center {1000 * ml_s['q'][2, j]:.0f} ms, width "
      f"{1000 * ml_s['q'][1, j]:.0f} ms from the R-peak (segment of interest: -80 to -20 ms)")
fig, ax = plt.subplots(figsize=(14, 4.5))
ax.plot(1000 * twin / fs, xs[r + twin], color="0.6", linewidth=0.8, label="noisy lead II (10 dB)")
plot_beat(ax, x, fs, r, ml_params, soi_ml, wave_ml, j, "tab:blue", "ML, clean ECG")
plot_beat(ax, xs, fs, r, ml_s, soi_ml, wave_mls, j, "tab:orange", "ML, noisy ECG")
plot_beat(ax, xs, fs, r, bys_s, soi_ml, wave_bys_s, j, "tab:red", "Bayesian, noisy ECG")
ax.set_xlim(1000 * twin[[0, -1]] / fs)
ax.set_xlabel("time from the R-peak (ms)")
ax.set_ylabel("amplitude (mV)")
ax.set_title(f"beat {j + 1}: QT {1000 * qt_ml[j]:.0f} ms (clean), {1000 * qt_mls[j]:.0f} ms (ML, noisy), "
             f"{1000 * qt_bys_s[j]:.0f} ms (Bayesian, noisy)")
ax.legend(loc="upper right")
ax.grid(True)
plt.show()

# %% [markdown]
# ## QT of every beat of lead II
# **Figure: the QT of every beat of lead II.** The three segment choices and the Bayesian fit of
# the noisy ECG (26 dB) give QTs within a few ms of each other, beat by beat: on this regular rhythm
# the RR-based and knot-based segments are close to the fixed ones.
# %%
plt.figure(figsize=(14, 4))
for q, m, lbl in ((qt_fixed, "o-", "fixed segments (ML)"), (qt_rr, "s-", "RR-based segments"),
                  (qt_knots, "^-", "knot-based segments"), (qt_bys, "x--", "Bayesian, noisy ECG (26 dB)")):
    plt.plot(tst[rpeaks], 1000 * np.asarray(q), m, label=lbl)
plt.xlabel("time of the R-peak (s)")
plt.ylabel("QT interval (ms)")
plt.title("QT interval of every beat of lead II")
plt.legend(ncol=2)
plt.grid(True)
plt.show()

# %% [markdown]
# ## Fit quality and QT in every lead
# The ML fits of all the leads, with the R-peaks of lead II (the leads are simultaneous). A QT can
# be wrong for two reasons: a poor fit (low $R^2$: a flat, biphasic or notched wave that one kernel
# does not describe) or a negative fitted width (the model depends on the width only through its
# square, so the onset and offset are swapped and the QT is shortened; see the help of
# `qt_params_gaus_fit_cl`).
#
# **Figure: the QT against the fit quality of every beat and lead.** The beats with $R^2 \ge 0.9$
# and positive widths cluster around 400 ms (median and median absolute deviation printed below);
# the negative widths (crosses) shorten the QT by tens of ms, and the poor fits scatter the QT over
# hundreds of ms.
# %%
P, _, S, _, QT = qt_params_gaus_fit_cl(ecg, fs, rpeaks, None, soi_fixed, None, None, 3)
num_ch = ecg.shape[0]
r2_all = np.full(QT.shape, np.nan)
for c in range(num_ch):
    for j, r in enumerate(rpeaks):
        lq, lt = wave_levels(ecg[c], fs, r, S["q"][j])
        r2_all[j, c] = min(fit_r2(ecg[c], fs, r, S["q"][j], P["q"][:, j, c], lq),
                           fit_r2(ecg[c], fs, r, S["t"][j], P["t"][:, j, c], lt))
neg = (P["q"][1] < 0) | (P["t"][1] < 0)  # beats x leads with a negative fitted width
good = (r2_all >= 0.9) & ~neg
print(f"{int(good.sum())} of {good.size} beat-leads are well fitted (R^2 >= 0.9, positive widths): "
      f"median QT {1000 * np.median(QT[good]):.0f} ms, median absolute deviation "
      f"{1000 * np.median(np.abs(QT[good] - np.median(QT[good]))):.0f} ms; "
      f"{int(neg.sum())} have a negative width")
plt.figure(figsize=(10, 5))
plt.plot(r2_all[~neg], 1000 * QT[~neg], "o", label="positive widths")
plt.plot(r2_all[neg], 1000 * QT[neg], "rx", label="a negative width")
plt.axvline(0.9, color="k", linestyle=":", label="R^2 = 0.9")
plt.xlim(-0.5, 1.02)
plt.ylim(0, 700)
plt.xlabel("fit quality R^2 (lower of the Q and T fits)")
plt.ylabel("QT interval (ms)")
plt.title("QT against fit quality, every beat of the 15 leads (axes limited)")
plt.legend(loc="lower left")
plt.grid(True)
plt.show()

# %% [markdown]
# ## QT intervals of all leads
# `qt_analysis_gaussian_fit` repeats the analysis lead by lead (its own baseline removal and R-peak
# detection), with ML fits and Bayesian fits (noise variance of the 26 dB case; prior from the ML
# fits of the same lead).
#
# **Figure: the ML and Bayesian QT of every beat, by lead.** The QT is a property of the lead as
# much as of the heart: the leads with large, well-defined Q and T waves (II, aVF, V5, V6 and the
# Frank leads) give tight distributions near 400 ms, while the leads with small or biphasic waves
# (I, aVL, V1, V3, V4) spread widely or are biased. The prior narrows some distributions but cannot
# correct a lead whose waves one kernel does not describe. A multilead QT should therefore come
# from the well-fitted leads, not from any single lead. The axis is limited to 300-500 ms: a few
# outliers, and lead V2, whose T wave is not captured, are off the axis.
# %%
qt_ml_leads, qt_bys_leads = qt_analysis_gaussian_fit(ecg, fs, soi_fixed, var_noise)
fig, axs = plt.subplots(2, 1, figsize=(14, 8), sharex=True, sharey=True)
for ax, q, name in zip(axs, (qt_ml_leads, qt_bys_leads), ("ML", "Bayesian")):
    ax.boxplot([1000 * v[~np.isnan(v)] for v in q], tick_labels=rec["channel_names"])
    ax.axhline(1000 * np.nanmedian(qt_ml), color="tab:red", linestyle=":", label="median ML QT of lead II")
    ax.set_ylim(300, 500)
    ax.set_ylabel("QT interval (ms)")
    ax.set_title(f"{name} QT interval of every beat, by lead")
    ax.grid(True)
axs[0].legend(loc="upper right")
axs[1].set_xlabel("lead")
plt.show()
