"""QT intervals from Gaussian kernels: the kernel fit, the segments of interest, the estimator and the QT/RR prior.

The QT interval, from the onset of the Q wave to the end of the T wave, measures the duration of ventricular
depolarization and repolarization; its prolongation is a marker of the risk of ventricular arrhythmias. The
model-based approach of OSET (Fattahi and Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
parameter estimation", IEEE Trans. Signal Process., 2022) fits a Gaussian kernel to the Q and to the T wave of each
beat, inside segments of interest (SOI) relative to the R-peak, and defines the Q onset and the T offset as the
kernel center -/+ beta kernel widths (beta = 3).

This example shows the pieces of that chain that the other QT example (example_qt_interval_gaussian_fit) does not:

1. one Gaussian kernel fitted to one T wave (`gaus_fit`, with the analytic Jacobian of `gaus_grad`);
2. the whole estimator, `qt_estimator_sum_of_gaussians`, compared beat by beat with the expert annotations of
   sample record ecg_0005 (QT Database, 250 Hz, mV);
3. the fitted Q and T kernels of one beat of each lead (`qt_params_gaus_fit_cl`), which show where the estimator
   goes wrong, and a sweep of beta;
4. two of the segment-of-interest finders, `ecg_waves_soi_rrt` (RR fractions and fixed durations) and
   `ecg_waves_soi_crr` (the Q segment bounded by its zero crossings), on lead II of the PTB record ecg_0010
   (1 kHz), and the per-beat fits of raw segments with bounds (`qt_params_gaus_fit`);
5. the QT/RR prior of the long-record LSIM delineator (`compute_qt_rr_prior`), with the smoothed RR intervals of
   `hr_smoother_conditional_z_score`.

What to look for: the fitted T kernel on the T wave; the QT of both leads against the expert QT, too long in lead
1 and scattered in lead 2, and the kernels that explain it (no Q wave in lead 1, diverged unbounded fits in lead
2); the QT errors as beta changes; the segments of interest of both finders and the bounded kernels; the QT/RR
prior of the clean beats. The model is only as good as the match between one Gaussian and the wave in its
segment: a lead without a Q wave, or a flat, biphasic T wave, gives biased or diverged boundaries. What to try:
other segments of interest; widen the bounds of `qt_params_gaus_fit`.

Reference: D. Fattahi and R. Sameni, IEEE Trans. Signal Process. 2022;70:3181-3192,
doi:10.1109/TSP.2022.3182113.

The MATLAB version fits with lsqnonlin and the Python version with SciPy's least_squares (both trust-region
reflective, with the same Jacobian): the single fits agree to 0.1 ms, but on noisy beats the solvers can stop at
different solutions (including widths of opposite signs), so the medians of the estimator differ by a few ms and
those of the beta sweep by 10 to 25 ms (see docs/language_gaps.csv).

Python twin of matlab/examples/ecg/example_qt_gaussian_kernels.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.delineation import (
    compute_qt_rr_prior,
    ecg_waves_soi_crr,
    ecg_waves_soi_rrt,
    qt_estimator_sum_of_gaussians,
    qt_params_gaus_fit,
    qt_params_gaus_fit_cl,
)
from oset.ecg.modeling import gaus_fit, gaus_grad, gaus_val
from oset.ecg.peak_detection import peak_det_likelihood
from oset.ecg.rhythm import hr_smoother_conditional_z_score
from oset.generic.filters import baseline_sliding_window, lp_filter_zero_phase

# %% [markdown]
# ## One Gaussian kernel on one T wave
# Lead 1 of sample record ecg_0005 (mV), its baseline removed by a zero-phase lowpass filter at 0.5 Hz
# (below the heart rate). The first annotated T wave, from its expert onset to its expert offset, minus the
# straight line between its end points (the local baseline), is fitted by one kernel g(t) = a exp(-(t - c)^2
# / (2 b^2)); the initial width is 40 ms, a typical T-wave width, and the initial amplitude and center are
# those of the largest sample. `gaus_grad` is the Jacobian of the kernel with respect to (a, b, c): one row
# per parameter, one column per sample. The figure shows the whole beat, with the annotated T wave shaded
# (left; the kernel is drawn on the local baseline), and a zoom on this T wave with the fit and the boundary
# it defines (right): the T end is the kernel center + 3 widths, compared with the expert T end (the last
# sample of the segment).
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]
x = rec["data"][0] - lp_filter_zero_phase(rec["data"][0], 0.5 / fs)
r = int(rec["ann_r"].ravel()[0]) - 1  # the first annotated R-peak (0-based)
t_on = int(rec["ann_t_on"].ravel()[0]) - 1 - r  # expert T wave, samples from the R-peak
t_off = int(rec["ann_t_off"].ravel()[0]) - 1 - r
k = np.arange(t_on, t_off + 1)
tk = k / fs  # s from the R-peak
seg = x[r + k] - np.linspace(x[r + t_on], x[r + t_off], len(k))  # local baseline removed
i_max = int(np.argmax(np.abs(seg)))
width0 = 0.04  # s, a typical T-wave width
p = np.ravel(gaus_fit(tk, seg, [seg[i_max], width0, tk[i_max]]))
print(f"T kernel: amplitude {p[0]:.4f} mV, width {1000 * p[1]:.1f} ms, center {1000 * p[2]:.1f} ms after the R-peak")
jac = gaus_grad(tk, p)
print(f"Jacobian: {jac.shape[0]} parameters x {jac.shape[1]} samples")
beta = 3  # kernel widths from the center to the wave boundary (Fattahi and Sameni, 2022)
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={"width_ratios": [1, 1.2]})
kb = np.arange(round(-0.3 * fs), round(0.6 * fs) + 1)  # the whole beat, samples from the R-peak
ax[0].plot(1000 * kb / fs, x[r + kb], "k", lw=1)
ax[0].plot(1000 * tk, x[r + k] - seg + gaus_val(tk, p), "r", lw=2)
ax[0].axvspan(1000 * tk[0], 1000 * tk[-1], color="tab:blue", alpha=0.1, lw=0)
ax[0].set_title("The first annotated beat, lead 1 (shaded: the zoom)")
ax[1].plot(1000 * tk, seg, "k", label="T wave (local baseline removed)")
ax[1].plot(1000 * tk, gaus_val(tk, p), "r", label="Gaussian kernel")
ax[1].axvline(1000 * p[2], color="r", ls=":", label="kernel center")
ax[1].axvline(1000 * (p[2] + beta * p[1]), color="r", ls="--", label="T end = center + 3 widths")
ax[1].axvline(1000 * tk[-1], color="k", ls="--", label="expert T end")
ax[1].set_title("The T wave and its kernel")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
for a in ax:
    a.set_xlabel("time from the R-peak (ms)")
    a.set_ylabel("amplitude (mV)")
    a.grid(True, alpha=0.3)
fig.suptitle("One Gaussian kernel fits the first T wave of ecg_0005 and defines its end")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The estimator against the expert annotations
# `qt_estimator_sum_of_gaussians` removes the baseline (a 750 ms median filter, then a 900 ms moving
# average), detects the R-peaks and fits one Q and one T kernel to every beat of both leads (maximum
# likelihood only: BayesianEstimation false, to keep the example fast). The Q segment is 80 to 20 ms before
# the R-peak and the T segment 100 to 500 ms after it; the Q kernel is fitted after the isoelectric level
# (the mean of the 40 ms before the Q segment) is subtracted, the T kernel after the ST level (the mean of
# 40 to 100 ms after the R-peak). The segment of the record starts 5 s before the first annotated beat and
# lasts 60 s (about 80 beats); the 30 annotated beats are matched to the nearest detected R-peak. The Q
# onset (compared with the expert QRS onset) and the T offset are in ms relative to the R-peak.
#
# The estimator cleans each of its outputs on its own: a QT outside 0.2 to 0.6 s is NaN, Q boundaries
# earlier than 150 ms before the R-peak are NaN, T boundaries later than 400 ms after it are NaN. A beat can
# therefore keep its QT while its T offset is removed: in lead 1 every T offset falls after 400 ms and is
# removed, but the QTs stay. The table counts the finite estimates of the 30 annotated beats.
#
# What to look for in the figure: the QT of every annotated beat against the expert QT of the same beat.
# Lead 1 is about 100 ms too long on every beat, a steady bias; lead 2 is mostly too short, scattered, and
# has gaps (QTs outside 0.2 to 0.6 s). The next two sections show why.
# %%
n0 = int(rec["ann_r"].min()) - round(5 * fs)  # 5 s before the first annotated beat (0-based start)
seg60 = rec["data"][:, n0:n0 + round(60 * fs)]
fid = qt_estimator_sum_of_gaussians(seg60, fs, {"BayesianEstimation": False})
r_ann = rec["ann_r"].ravel() - 1 - n0  # annotated R-peaks, 0-based in the segment
exp_q = 1000 * (rec["ann_qrs_on"].ravel() - rec["ann_r"].ravel()) / fs  # ms from the R-peak
exp_t = 1000 * (rec["ann_t_off"].ravel() - rec["ann_r"].ravel()) / fs
exp_qt = exp_t - exp_q
match = [np.array([int(np.argmin(np.abs(fid["R_peaks"][ch] - a))) for a in r_ann]) for ch in range(2)]
print(f"{'(ms, 30 annotated beats)':26s} {'lead 1':>14s} {'lead 2':>14s} {'expert':>8s}")
for name, key, ref in (("Q onset", "Q_onsets_ML", exp_q), ("T offset", "T_offsets_ML", exp_t),
                       ("QT", "QT_ML", exp_qt)):
    est = [1000 * np.asarray(fid[key][ch])[match[ch]] for ch in range(2)]
    cells = [f"{np.nanmedian(e) if np.isfinite(e).any() else np.nan:6.0f} ({np.isfinite(e).sum():2d} ok)"
             for e in est]
    print(f"{name + ' (median)':26s} {cells[0]:>14s} {cells[1]:>14s} {np.median(ref):8.0f}")
beat_no = np.arange(1, len(r_ann) + 1)
fig, ax = plt.subplots(figsize=(14, 4))
for ch in range(2):
    ax.plot(beat_no, 1000 * np.asarray(fid["QT_ML"][ch])[match[ch]], "o-", ms=5, label=f"lead {ch + 1} (estimator)")
ax.plot(beat_no, exp_qt, "k--", marker="s", ms=4, label="expert QT")
ax.set_xlabel("annotated beat")
ax.set_ylabel("QT (ms)")
ax.set_xlim(0.5, len(r_ann) + 0.5)
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
ax.grid(True)
ax.set_title("QT of every annotated beat (ML fits, beta = 3): lead 1 steadily too long, lead 2 scattered")
fig.tight_layout()
plt.show()

# %% [markdown]
# Gaps in lead 2 are beats whose QT fell outside 0.2 to 0.6 s.
#
# ## Inside one beat: the kernels behind the boundaries
# The same fits, made visible: `qt_params_gaus_fit_cl` (the fit inside the estimator) on the
# baseline-removed segment, at the R-peaks the estimator detected, returns the kernel parameters of every
# beat. The figure shows annotated beat 3 of each lead, the Q and T kernels (each added back to the level it
# was fitted from), the derived Q onset and T offset (kernel center -/+ 3 widths, red dashed) and the expert
# QRS onset and T offset (black dashed).
#
# What to look for: in lead 1 the Q wave is tiny; the Q kernel fits a shallow dip before the R wave, and its
# onset, 3 widths before its center, falls about 60 ms before the expert QRS onset. The inverted T
# wave is fitted well, but center + 3 widths ends after the expert T end. In lead 2 the fits of the low,
# biphasic T wave and of the Q segment are ill-posed: the fits are unbounded (see the help of
# `qt_params_gaus_fit`), and on many beats a kernel drifts outside its segment, with an absurd amplitude.
# %%
win_med, win_mean = round(0.75 * fs), round(0.9 * fs)  # samples, the estimator's baseline windows
y60 = seg60 - baseline_sliding_window(baseline_sliding_window(seg60, win_med, "md"), win_mean, "mn")
soi_est = {"q": [-0.08, -0.02], "t": [0.1, 0.5]}  # s, the estimator's segments of interest
fits = [qt_params_gaus_fit_cl(y60[ch], fs, fid["R_peaks"][ch], None, soi_est, None, None, beta)
        for ch in range(2)]
show_beat = 2  # annotated beat 3 (0-based 2)
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
for ch, ax in enumerate(axs):
    g = fits[ch][0]
    i = match[ch][show_beat]
    rk = int(fid["R_peaks"][ch][i])
    tw = np.arange(round(-0.3 * fs), round(0.6 * fs) + 1)  # samples from the R-peak
    ax.plot(1000 * tw / fs, y60[ch, rk + tw], "k", lw=1, label="ECG (baseline removed)")
    q_on = int(np.floor(soi_est["q"][0] * fs))
    lev_q = np.mean(y60[ch, rk + np.arange(q_on - int(np.floor(0.04 * fs)), q_on + 1)])  # isoelectric level
    lev_t = np.mean(y60[ch, rk + np.arange(int(np.floor(0.04 * fs)), int(np.floor(0.1 * fs)) + 1)])  # ST level
    tq = np.arange(soi_est["q"][0], soi_est["q"][1] + 0.5 / fs, 1 / fs)
    tt = np.arange(soi_est["t"][0], soi_est["t"][1] + 0.5 / fs, 1 / fs)
    ax.plot(1000 * tq, lev_q + gaus_val(tq, g["q"][:, i]), color="tab:blue", lw=2, label="Q kernel")
    ax.plot(1000 * tt, lev_t + gaus_val(tt, g["t"][:, i]), color="tab:orange", lw=2, label="T kernel")
    q_est = 1000 * (g["q"][2, i] - beta * g["q"][1, i])
    t_est = 1000 * (g["t"][2, i] + beta * g["t"][1, i])
    for v, lab in ((q_est, "Q onset / T offset (kernels)"), (t_est, None)):
        if -300 <= v <= 600:
            ax.axvline(v, color="r", ls="--", label=lab)
    ax.axvline(exp_q[show_beat], color="k", ls="--", label="expert QRS onset / T offset")
    ax.axvline(exp_t[show_beat], color="k", ls="--")
    lo, hi = np.percentile(y60[ch, rk + tw], [0, 100])
    ax.set_ylim(lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo))
    ax.set_xlabel("ms from the R-peak")
    ax.set_ylabel(f"lead {ch + 1} (mV)")
    ax.set_title(f"Lead {ch + 1}, annotated beat {show_beat + 1}: kernel Q onset {q_est:.0f} ms, "
                 f"T offset {t_est:.0f} ms")
    ax.grid(True, alpha=0.3)
axs[1].legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=9)
fig.tight_layout()
plt.show()
for ch in range(2):
    a = np.abs(fits[ch][0]["q"][0, match[ch]])
    print(f"lead {ch + 1}: {int(np.sum(a > 10))} of 30 Q kernels with |amplitude| > 10 mV (diverged fits)")

# %% [markdown]
# The expert marks are those of the annotated beat; the kernel boundaries lie off the plotted window when
# the fit diverged.
#
# ## How many widths? A sweep of beta
# The boundary factor beta only moves the boundaries of the fitted kernels (onset = center - beta widths,
# offset = center + beta widths), so the fits above give the QT of every beta. The figure shows the median
# error (estimate - expert) of the Q onset, the T offset and the QT of the 30 annotated beats, for beta =
# 2, 2.5 and 3 (QTs outside 0.2 to 0.6 s left out, as in the estimator).
#
# What to look for: in lead 1, beta = 2 puts the T offset within 10 ms of the expert, but the Q onset stays
# about 40 ms early because there is no Q wave to fit; a smaller beta shortens the QT. In lead 2 no beta
# fixes diverged fits. The 3-width rule holds 99.7 % of a Gaussian's mass, not the point where a cardiologist
# sees the wave end; the right factor depends on the lead and the wave shape. The kernel depends on its width
# only through the width squared, so a fit can return a negative width, which swaps the onset and the offset
# of that wave (see the help of `qt_params_gaus_fit`); Python and MATLAB can land on opposite signs for the
# same beat, so these medians differ by 10 to 25 ms between the two languages.
# %%
betas = [2.0, 2.5, 3.0]
err = np.zeros((2, 3, len(betas)))  # lead x (Q onset, T offset, QT) x beta, ms
for ch in range(2):
    g = fits[ch][0]
    i = match[ch]
    for kb, b in enumerate(betas):
        qon = 1000 * (g["q"][2, i] - b * g["q"][1, i])
        toff = 1000 * (g["t"][2, i] + b * g["t"][1, i])
        qt_b = toff - qon
        ok = (qt_b > 200) & (qt_b < 600)  # ms, the estimator's QT range
        err[ch, :, kb] = [np.median(qon - exp_q), np.median(toff - exp_t), np.median(qt_b[ok] - exp_qt[ok])]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
for ch, ax in enumerate(axs):
    for kk, (lab, mk) in enumerate((("Q onset", "o"), ("T offset", "s"), ("QT", "D"))):
        ax.plot(betas, err[ch, kk], marker=mk, label=lab)
    ax.axhline(0, color="k", lw=1)
    ax.set_xticks(betas)
    ax.set_xlabel("beta (kernel widths)")
    ax.set_title(f"Lead {ch + 1}: median error against the expert")
    ax.grid(True, alpha=0.3)
axs[0].set_ylabel("estimate - expert (ms)")
axs[1].legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
fig.tight_layout()
plt.show()
for ch in range(2):
    print(f"lead {ch + 1}: QT error " + ", ".join(f"{err[ch, 2, kb]:.0f} ms (beta {b:g})" for kb, b in enumerate(betas)))

# %% [markdown]
# ## Segments of interest and bounded fits of raw segments
# Lead II of the PTB record ecg_0010 (1 kHz), 10 s from 10 s on, in mV (the ADC zero subtracted and divided by the
# ADC gain), its baseline removed by a 750 ms median filter then a 900 ms moving average. The R-peaks are detected
# by `peak_det_likelihood` on all 15 leads (the consensus peaks): on lead II alone its large T waves can be
# taken for R-peaks. `ecg_waves_soi_rrt` and `ecg_waves_soi_crr` give the Q and T
# segments of every beat (first and last columns: segment start and end, ms from the R-peak).
#
# What to look for in the first two panels: 3 s of lead II with the Q (blue) and T (red) segments of both
# finders: `ecg_waves_soi_crr` narrows the Q segment to the Q wave and starts the T segment later, after the S
# wave.
#
# `qt_params_gaus_fit` then fits fixed segments (Q: 80 to 20 ms before the R-peak; T: 100 to 500 ms after it)
# without referring them to the isoelectric level, within bounds: amplitudes within +/-10 mV (more than any ECG
# wave), Q widths of 1 to 50 ms, T widths of 5 to 200 ms, and centers inside the segments. The third panel shows
# the fitted kernels of every beat on the ECG, with the Q onset and T offset they give (center -/+ 3 widths). The
# Q kernel fits the Q dip, about 22 ms wide, so its onset lies 3 widths (about 65 ms) before its center, well
# before the start of the QRS: the QT is the T offset minus that early Q onset (the printed medians add up), and
# it is longer than the QT a cardiologist would read.
# %%
ptb = load_sample("ecg_0010")
fs_p = ptb["fs"]
i0, i1 = round(10 * fs_p), round(20 * fs_p)  # 10 s from 10 s on
ecg_p = (ptb["data"][:, i0:i1] - ptb["adc_zero"].T) / ptb["adc_gain"].T  # mV
ecg_p = ecg_p - baseline_sliding_window(baseline_sliding_window(ecg_p, round(0.75 * fs_p), "md"),
                                        round(0.9 * fs_p), "mn")
x2 = ecg_p[1]  # lead II
rp = np.asarray(peak_det_likelihood(ecg_p, fs_p)[2], dtype=int)  # consensus R-peaks of all 15 leads (0-based)
print(len(rp), "beats in lead II")
print(f"{'':5s} {'Q segment (ms)':>18s} {'T segment (ms)':>18s}   (medians, from the R-peak)")
t2 = np.arange(len(x2)) / fs_p  # s
show_s = (1.0, 4.0)  # s: 3 s of lead II
soi = {"q": [-0.08, -0.02], "t": [0.1, 0.5]}  # s from the R-peak
lb = {"q": [-10, 0.001, -0.08], "t": [-10, 0.005, 0.1]}  # [amplitude (mV), width (s), center (s)]
ub = {"q": [10, 0.05, -0.02], "t": [10, 0.2, 0.5]}
g_raw, _, _, wave_raw, qt_raw = qt_params_gaus_fit(x2, fs_p, rp, None, soi, lb, ub)
fig, axs = plt.subplots(3, 1, figsize=(14, 8), sharex=True)
for ax, (name, finder) in zip(axs[:2], (("rrt", lambda: ecg_waves_soi_rrt(x2, rp, fs_p, True)),
                                        ("crr", lambda: ecg_waves_soi_crr(x2, rp, True)))):
    P, Q, R, S, T = finder()
    q = 1000 * np.nanmedian(Q[:, [0, 2]], axis=0) / fs_p
    t = 1000 * np.nanmedian(T[:, [0, 2]], axis=0) / fs_p
    print(f"{name:5s} {q[0]:8.0f} {q[1]:8.0f}   {t[0]:8.0f} {t[1]:8.0f}")
    ax.plot(t2, x2, "k", lw=0.8)
    for j, r_j in enumerate(rp):
        for W, col in ((Q, "b"), (T, "r")):
            if np.all(np.isfinite(W[j, [0, 2]])):
                ax.axvspan((r_j + W[j, 0]) / fs_p, (r_j + W[j, 2]) / fs_p, color=col, alpha=0.2, lw=0)
    ax.set_ylabel("lead II (mV)")
    ax.set_title(f"ecg_waves_soi_{name}: Q segments (blue) and T segments (red)")
axs[2].plot(t2, x2, "k", lw=0.8, label="lead II")
for j, r_j in enumerate(rp):
    for w, col, lab in (("q", "tab:blue", "Q kernel"), ("t", "tab:orange", "T kernel")):
        tk_j = np.arange(soi[w][0], soi[w][1] + 0.5 / fs_p, 1 / fs_p)
        if np.all(np.isfinite(g_raw[w][:, j])):
            axs[2].plot(r_j / fs_p + tk_j, gaus_val(tk_j, g_raw[w][:, j]), color=col, lw=2,
                        label=lab if j == 0 else None)
    for v, lab in ((wave_raw["q"][0, j], "Q onset / T offset"), (wave_raw["t"][1, j], None)):
        if np.isfinite(v):
            axs[2].axvline(r_j / fs_p + v, color="r", ls="--", lw=1, label=lab if j == 0 else None)
axs[2].set_ylabel("lead II (mV)")
axs[2].set_title("qt_params_gaus_fit (raw segments, bounded): 3 widths before the narrow Q kernel, "
                 "the Q onset is early")
axs[2].legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=9)
axs[-1].set_xlim(show_s)
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()
qm, tm = np.median(g_raw["q"], axis=1), np.median(g_raw["t"], axis=1)
print(f"Q kernel (median): amplitude {qm[0]:.3f} mV, width {1000 * qm[1]:.1f} ms, center {1000 * qm[2]:.1f} ms")
print(f"T kernel (median): amplitude {tm[0]:.3f} mV, width {1000 * tm[1]:.1f} ms, center {1000 * tm[2]:.1f} ms")
print(f"median Q onset {1000 * np.nanmedian(wave_raw['q'][0]):.1f} ms, median T offset "
      f"{1000 * np.nanmedian(wave_raw['t'][1]):.1f} ms, median QT {1000 * np.nanmedian(qt_raw):.1f} ms")

# %% [markdown]
# The bounds keep every kernel inside its segment, but they cannot make one Gaussian describe a segment that
# holds more than one wave.
#
# %% [markdown]
# ## The QT/RR prior of clean beats
# `compute_qt_rr_prior` (part of the long-record LSIM delineator) selects the clean, slow beats of each morphology
# cluster and returns their QT and RR statistics (ms). Here the annotated beats of ecg_0005 form one cluster, all
# of good quality (quality 1); the smoothed RR intervals come from `hr_smoother_conditional_z_score` (samples),
# and the T-offset features use a 40 ms window. The prior finds its own T offsets (where a slope-and-activity
# feature after the T peak falls below 20 % of its peak), not the expert ones, so its median QT can differ from
# the expert QT.
#
# What to look for in the figure: the QT and RR intervals of the clean beats and their medians, the prior (the
# values are multiples of 4 ms, the sampling period at 250 Hz), against the expert median QT of the same
# record: the prior's T offset is about 25 ms later than the expert's on this record.
# %%
r_idx = rec["ann_r"].ravel().astype(int) - 1  # 0-based
qrs_on = rec["ann_qrs_on"].ravel().astype(int) - 1
qrs_off = rec["ann_qrs_off"].ravel().astype(int) - 1
nb = len(r_idx)
rr = np.r_[np.diff(r_idx), np.diff(r_idx)[-1]].astype(float)  # samples; the last RR repeated
avg_rr = hr_smoother_conditional_z_score(np.r_[r_idx, r_idx[-1] + rr[-1]].astype(float))
clusters = np.column_stack([np.arange(nb - 2), np.ones(nb - 2)])  # [inner beat (0-based), cluster 1]
win_T = round(0.04 * fs)  # samples
prior = compute_qt_rr_prior(x, r_idx, qrs_on, qrs_off, np.ones(nb), avg_rr, rr, clusters, [1], fs, win_T)
c = prior[0]
print(f"smoothed RR: median {1000 * np.median(avg_rr) / fs:.1f} ms")
print(f"prior: {c['num_beats']} clean beats, median QT {c['median_QT']:.1f} ms, median RR {c['median_RR']:.1f} ms")
plt.figure(figsize=(7, 5))
plt.plot(c["RR"], c["QT"], "o", label="clean beats")
plt.plot(c["median_RR"], c["median_QT"], "rx", ms=12, mew=2, label="prior (medians)")
plt.axhline(np.median(exp_qt), color="k", ls="--", label=f"expert median QT ({np.median(exp_qt):.0f} ms)")
plt.xlabel("RR (ms)")
plt.ylabel("QT (ms)")
plt.legend()
plt.title(f"QT/RR prior from {c['num_beats']} clean beats of ecg_0005: its QT is longer than the expert's")
plt.tight_layout()
plt.show()
