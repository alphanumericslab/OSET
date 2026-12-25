"""LSIM-based ECG delineation (ecg_delineate_lsim) of sample record ecg_0005 (QT Database), compared
with the expert annotations of 30 beats.

ECG delineation finds the fiducial points of each beat: the onsets, peaks and offsets of the P wave,
the QRS complex and the T wave. `ecg_delineate_lsim` (LSIM-Deli) models the beats with a latent
structure influence model (LSIM, a network of coupled hidden Markov models) fitted to features of
the ECG around each R-peak, and refines the fiducials with RR-interval priors.

This example delineates sample record ecg_0005 (QT Database) and compares the results with the expert
annotations of 30 beats.

What to look for: the LSIM fiducials (solid lines) next to the expert annotations (dashed) on three
beats; the signed errors of every fiducial (the experts annotated the P wave too) against the CSE
tolerances; and the beat with the largest T-wave offset error.

References: the QT Database: P. Laguna, R. G. Mark, A. Goldberger and G. B. Moody, "A database for
evaluation of algorithms for measurement of QT and other waveform intervals in the ECG," Computers in
Cardiology 1997, 24:673-676, doi:10.1109/CIC.1997.648140. The LSIM model: S. Karimi and M. B.
Shamsollahi, "Tractable maximum likelihood estimation for latent structure influence models with
applications to EEG & ECoG processing," IEEE Trans. Pattern Anal. Mach. Intell., 45(8):10466-10477,
2023, doi:10.1109/TPAMI.2023.3244130. The tolerances: CSE Working Party, "Recommendations for
measurement standards in quantitative electrocardiography," Eur. Heart J., 6:815-825, 1985,
doi:10.1093/oxfordjournals.eurheartj.a061766, as tabulated by J. P. Martinez et al., "A wavelet-based
ECG delineator: evaluation on standard databases," IEEE Trans. Biomed. Eng., 51(4):570-581, 2004,
doi:10.1109/TBME.2003.821031.

Python counterpart of matlab/examples/ecg/example_ecg_delineation.m.
"""
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import filtfilt, iirnotch, movmean, movmedian
from oset.ecg.delineation import ecg_delineate_lsim
from oset.ecg.peak_detection import peak_det_likelihood_long_recs
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround

# The LSIM training (em_lsim) divides by the filtered probabilities of the states, some of which are
# zero on some beats (0/0); numpy's RuntimeWarnings of these divisions are not shown here.
warnings.filterwarnings("ignore", "invalid value encountered in divide", RuntimeWarning,
                        r"oset\.generic\.machine_learning\.em_lsim")

# %% [markdown]
# ## Data and expert annotations
# The annotated stretch of sample record ecg_0005 (QT Database, 250 Hz, in mV), with 2 s of margin.
# The experts annotated 30 beats: the onset, peak and offset of the P wave, the QRS onset, R peak and
# QRS offset, and the onset, peak and offset of the T wave.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]
n0 = int(rec["ann_p_on"].min() - 2 * fs)
n1 = int(rec["ann_t_off"].max() + 2 * fs)  # annotated stretch
ecg = rec["data"][0, n0:n1]
t_second = np.arange(len(ecg)) / fs
names = {"Pon": "ann_p_on", "P": "ann_p", "Poff": "ann_p_off", "QRSon": "ann_qrs_on", "R": "ann_r",
         "QRSoff": "ann_qrs_off", "Ton": "ann_t_on", "T": "ann_t", "Toff": "ann_t_off"}
true_position = {k: rec[v].ravel() - 1 - n0 for k, v in names.items()}  # 0-based

# %% [markdown]
# ## Preprocessing
# A 50 Hz notch filter, baseline removal (moving median then moving mean) and a 30 Hz lowpass filter.
# %%
# ECG preprocessing: powerline notch, baseline removal and low-pass filtering
Wo = 50.0 / (fs / 2)
b, a = iirnotch(Wo, Wo / 45)
ecg_denoised = filtfilt(b, a, ecg)
w3, w15 = mround(0.3 * fs), mround(0.15 * fs)
ecg_denoised = ecg_denoised - movmean(movmedian(ecg_denoised, [w3, w3]), [w15, w15])
ecg_denoised = lp_filter_zero_phase(ecg_denoised, 30 / fs)

# %% [markdown]
# ## R-peak detection
# `peak_det_likelihood_long_recs` processes the record in 10-s segments with 1-s overlaps.
# %%
# R-peak detection
params = {"RETURN_SIGNAL_PEAKS": True, "PLOT_RESULTS": False, "PLOT_DIAGNOSTIC": False,
          "verbose": False, "REFINE_PEAKS": True}
ecg_rpeaks_index = peak_det_likelihood_long_recs(ecg_denoised, fs, 10.0, 1.0, params)[2]

# %% [markdown]
# ## Delineation
# Post-processing with the RR-interval priors is on; the other parameters take their defaults.
# %%
# LSIM-Deli (post-processing on, other parameters at their defaults)
lsim_positions, EXITFLAG = ecg_delineate_lsim(ecg_denoised, fs, ecg_rpeaks_index, 1, 0, None, None, None,
                                              None, "none", "disabled")
print(EXITFLAG["status"])
QRSon, Toff, P = (lsim_positions[k] + 1 for k in ("QRSon", "Toff", "P"))  # 1-based, as MATLAB

# %% [markdown]
# ## Errors against the expert annotations
# For each annotated point, the nearest detected point (within 150 ms) gives the error. The mean
# absolute errors of the QRS and T fiducials are printed first, then the signed errors (LSIM minus
# expert) of all the fiducials, P wave included, are collected for the figures.
# %%
mae = []
for fn in ("QRSon", "QRSoff", "Ton", "T", "Toff"):
    ref = true_position[fn]
    det = lsim_positions[fn][~np.isnan(lsim_positions[fn])]
    err_ms = 1000 * np.min(np.abs(ref[:, None] - det[None, :]), axis=1) / fs
    err_ms = err_ms[err_ms <= 150]
    mae.append(err_ms.mean())
    print(f"   {fn:7s} MAE = {mae[-1]:6.2f} ms  ({len(err_ms)} / {len(ref)} matched)")
mae = np.array(mae)

signed_err = {}  # LSIM minus expert (ms), per annotated beat (NaN: no LSIM point within 150 ms)
for fn in ("Pon", "P", "Poff", "QRSon", "QRSoff", "Ton", "T", "Toff"):
    ref = true_position[fn]
    det = lsim_positions[fn][~np.isnan(lsim_positions[fn])]
    e = 1000 * (det[np.argmin(np.abs(ref[:, None] - det[None, :]), axis=1)] - ref) / fs
    e[np.abs(e) > 150] = np.nan
    signed_err[fn] = e
cse_tol = {"Pon": 10.2, "Poff": 12.7, "QRSon": 6.5, "QRSoff": 11.6, "Toff": 30.6}  # 2 s_CSE (ms)
print("fiducial  mean (ms)  SD (ms)  within the CSE tolerance")
for fn, e in signed_err.items():
    tol = f"{100 * np.nanmean(np.abs(e) <= cse_tol[fn]):5.1f} % (+/-{cse_tol[fn]} ms)" if fn in cse_tol else "  (none)"
    print(f"{fn:8s} {np.nanmean(e):9.1f} {np.nanstd(e):8.1f}   {tol}")

# %% [markdown]
# ## Three beats: LSIM against the experts
# Three annotated beats (the 10th to the 12th), with the LSIM fiducials (solid lines) and the expert
# annotations (dashed lines), coloured by wave: P (blue), QRS (red) and T (magenta); the peaks are
# marked by dots (LSIM) and circles (experts).
#
# What to look for: in this lead the T wave is negative; the QRS onsets, the P peaks and the T peaks
# coincide within a few milliseconds, the LSIM T offsets (solid magenta, right of each T wave) come
# before the expert ones, and the LSIM QRS offsets slightly before the expert ones. The expert R marks
# fall a few milliseconds after the maximum of the preprocessed ECG (the experts annotated the
# original record).
# %%
wave_color = {"P": "b", "QRS": "r", "T": "m", "R": "r"}
bounds = {"Pon": "P", "Poff": "P", "QRSon": "QRS", "QRSoff": "QRS", "Ton": "T", "Toff": "T"}
peaks = {"P": "P", "R": "R", "T": "T"}
r_ann = true_position["R"]
w0, w1 = (r_ann[9] - 0.45 * fs) / fs, (r_ann[11] + 0.6 * fs) / fs
win = (t_second >= w0) & (t_second <= w1)
fig, ax = plt.subplots(figsize=(14, 5.5), layout="constrained")
ax.plot(t_second[win], ecg_denoised[win], "k", lw=1.2, label="ECG (preprocessed)")
for fn, wave in bounds.items():
    for pos, ls in ((lsim_positions[fn], "-"), (true_position[fn], "--")):
        for v in pos[~np.isnan(pos)] / fs:
            if w0 <= v <= w1:
                ax.axvline(v, color=wave_color[wave], ls=ls, lw=1.2)
for fn, wave in peaks.items():
    for pos, mk in ((lsim_positions[fn], "o"), (true_position[fn], "o")):
        idx = pos[~np.isnan(pos)].astype(int)
        idx = idx[(t_second[idx] >= w0) & (t_second[idx] <= w1)]
        ax.plot(t_second[idx], ecg_denoised[idx], mk, color=wave_color[wave], ms=8 if pos is true_position[fn] else 5,
                mfc="none" if pos is true_position[fn] else wave_color[wave], mew=1.5)
for lbl, c, ls in (("P wave", "b", "-"), ("QRS complex", "r", "-"), ("T wave", "m", "-"), ("LSIM (solid)", "0.3", "-"),
                   ("expert (dashed)", "0.3", "--")):
    ax.plot([], [], color=c, ls=ls, lw=1.5, label=lbl)
ax.grid(True)
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title("Three beats of ecg_0005: LSIM fiducials (solid) and expert annotations (dashed)")
ax.legend(loc="lower left", bbox_to_anchor=(0, 1.06), ncol=6, frameon=False)
ax.margins(x=0)

# %% [markdown]
# ## Errors of all the fiducials
# Box plots of the signed errors (LSIM minus expert, ms) over the 30 annotated beats, with the CSE
# tolerances (twice the standard deviation of the CSE experts' own annotations, gray bands) of the
# fiducials that have one.
#
# What to look for: the QRS onset and the P and T peaks are within a few milliseconds of the experts;
# the P and QRS offsets are early by about 8 ms on average, and the T onset scatters by about 12 ms;
# the T offset is early by 25 ms on average with the widest spread (printed above: 63 % of the beats
# within its 30.6 ms tolerance, which is wide because the T wave ends slowly and experts disagree on
# it too).
# %%
fns = list(signed_err)
fig, ax = plt.subplots(figsize=(12, 5), layout="constrained")
for k, fn in enumerate(fns):
    if fn in cse_tol:
        ax.add_patch(plt.Rectangle((k + 1 - 0.4, -cse_tol[fn]), 0.8, 2 * cse_tol[fn], color="0.85", zorder=0))
data_box = [signed_err[fn][~np.isnan(signed_err[fn])] for fn in fns]
ax.boxplot(data_box, widths=0.5)
ax.set_xticks(np.arange(1, len(fns) + 1), fns)
for k, e in enumerate(data_box):
    ax.plot(np.full(len(e), k + 1) + 0.12 * (np.arange(len(e)) % 3 - 1), e, ".", color="C0", ms=4, alpha=0.6)
ax.axhline(0, color="k", lw=0.8)
ax.add_patch(plt.Rectangle((0, 0), 0, 0, color="0.85", label=r"CSE tolerance ($\pm 2 s_{CSE}$)"))
ax.legend(loc="upper left")
ax.grid(True, axis="y")
ax.set_ylabel("LSIM minus expert (ms)")
ax.set_title("Signed errors of the LSIM fiducials over the 30 annotated beats")

# %% [markdown]
# ## The worst T-wave offset
# The annotated beat with the largest T-offset error, from 0.3 s before its R peak to 0.6 s after.
#
# What to look for: the (negative) T wave returns to the baseline slowly; LSIM places its offset on
# the rising slope, the expert about 50 ms later, where the slope reaches the baseline. The error is
# a disagreement on where a gradual slope ends, not a missed wave.
# %%
k_worst = int(np.nanargmax(np.abs(signed_err["Toff"])))
print(f"largest T-offset error: beat {k_worst + 1} of 30, {signed_err['Toff'][k_worst]:+.1f} ms")
bw = (t_second >= (r_ann[k_worst] - 0.3 * fs) / fs) & (t_second <= (r_ann[k_worst] + 0.6 * fs) / fs)
toff_lsim = lsim_positions["Toff"][~np.isnan(lsim_positions["Toff"])]
toff_lsim = toff_lsim[np.argmin(np.abs(toff_lsim - true_position["Toff"][k_worst]))]
fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
ax.plot(t_second[bw], ecg_denoised[bw], "k", lw=1.2, label="ECG (preprocessed)")
ax.axvline(toff_lsim / fs, color="m", lw=1.5, label="T offset, LSIM")
ax.axvline(true_position["Toff"][k_worst] / fs, color="m", ls="--", lw=1.5, label="T offset, expert")
ax.grid(True)
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title(f"The worst T-offset error ({signed_err['Toff'][k_worst]:+.0f} ms): where does the T wave end?")
ax.legend(loc="upper right")
plt.show()
