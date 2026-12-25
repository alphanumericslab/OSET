"""Automatic Gaussian-kernel fits of the mean ECG beat: segment-based placement and 'min error'.

`ecg_beat_fitter_gmm_auto` fits the Gaussian-kernel model (McSharry et al., 2003; Sameni et al.,
2007) to a mean ECG beat without user interaction. It can place the initial kernels by rules on the
segments of the beat (`ecg_beat_fitter_gmm_auto_segments`), or search for the kernel positions that
minimize the model error over candidate sets ('min error'). This example compares the automatic
fits of two leads of a 15-lead ECG and the 'min error' search on one of them; it then compares the
'min error' fits started from the significant points of the 2026 rule (default) and of the legacy
rule of ECGBeatFitterAuto (legacy=True), and shows a fit whose kernels are ill-conditioned.

What to look for: the mean beats, the fitted models and their errors. The errors of both fitters are
percentages of the energy of a *smoothed* copy of the beat (see `example_ecg_beat_fitter_gmm` and the
helps), so a model can miss a few percent of a sharp R-peak and still report an error well below
1%. The legacy rule stores the first candidate twice when its single sample holds more than
energyth of the beat energy (two identical initial kernels) and, after skipped peaks, can start a
segment before the last kept peak (counting its energy again), so it can keep peaks that the 2026
rule (each segment measured from the last kept point) does not.

References: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
generating synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
doi:10.1109/TBME.2003.808805. R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A
nonlinear Bayesian filtering framework for ECG denoising," IEEE Trans. Biomed. Eng.,
54(12):2172-2185, 2007, doi:10.1109/TBME.2007.897817.

Python twin of matlab/examples/ecg/example_ecg_beat_fitter_gmm_auto.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import (
    avg_beat_calculator_phase_domain,
    ecg_beat_fitter_gmm_auto,
    ecg_beat_fitter_gmm_auto_segments,
    ecg_gen_from_phase,
    peak_det_likelihood,
    phase_calculator,
    phase_shifter,
)
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng


def mean_beat(rec, ch, bins):
    """Mean beat (mV) and its phase (rad) of MATLAB channel ch over the first 15 s: baseline removed
    (0.7 Hz zero-phase lowpass subtracted), R-peaks of peak_det_likelihood, bins phase bins."""
    fs = rec["fs"]
    data = rec["data"][ch - 1, :int(15 * fs)]
    x = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline wander removal
    peaks = np.zeros(len(x))
    peaks[np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)] = 1  # consensus R-peaks
    pphase = phase_shifter(phase_calculator(peaks)[0], 0)
    ecg_mean, _, mphase, *_ = avg_beat_calculator_phase_domain(x, pphase, bins, 1)
    return ecg_mean, mphase


# %% [markdown]
# ## Mean beats and automatic fits
# Leads V1 and I (MATLAB channels 7 and 1) of a 15-lead ECG (sample record ecg_0011, 1 kHz, in mV),
# first 15 s, baseline removed; R-peaks by `peak_det_likelihood`; mean beats over 500 phase bins.
# Each beat is fitted by `ecg_beat_fitter_gmm_auto_segments` (best of six kernel placement rules),
# and lead I also by the 'min error' search of `ecg_beat_fitter_gmm_auto` (target 5% error, 10
# divisions, 2 random trials).
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
names = [n.upper() if n[0] != "a" else "a" + n[1:].upper() for n in rec["channel_names"]]  # lead names
bins = 500   # number of phase bins
channels = [7, 1]  # MATLAB channel numbers (V1, I)
models = []
for ch in channels:
    ECGmean, meanphase = mean_beat(rec, ch, bins)
    params, model, error_pct, approach = ecg_beat_fitter_gmm_auto_segments(ECGmean, meanphase)
    models.append({"mean": ECGmean, "phase": meanphase, "model": model, "error": error_pct, "approach": approach,
                   "L": len(params) // 3})
model_ch7, error_ch7 = models[0]["model"], models[0]["error"]
model_ch1, error_ch1 = models[1]["model"], models[1]["error"]

# the 'min error' search on channel 1 (lead I)
params2, model2, error2, indexes2, method2 = ecg_beat_fitter_gmm_auto(models[1]["mean"], models[1]["phase"],
                                                                      "min error", 5, 10, 2)
for m, ch in zip(models, channels):
    print(f"lead {names[ch - 1]}: segments rule {m['approach']}, {m['L']} kernels, error {m['error']:.2f} %")
print(f"lead I, 'min error': {len(params2) // 3} kernels, error {error2:.2f} % (candidate set {method2})")

# %% [markdown]
# What to look for: in both leads the models lie on the mean beats except at the sharpest extrema
# (the S wave of V1, the R-peak of I), where the smoothed beat that is fitted is lower than the mean
# beat; the 'min error' search reaches a similar fit of lead I with fewer kernels.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(10, 7), layout="constrained")
for a, m, ch in zip(ax, models, channels):
    a.plot(m["phase"], m["mean"], "k", linewidth=2, label="mean beat")
    a.plot(m["phase"], m["model"], "r", label=f"segments: rule {m['approach']}, {m['L']} kernels, {m['error']:.2f} %")
    a.set_ylabel("amplitude (mV)")
    a.set_title(f"({'ab'[channels.index(ch)]}) Lead {names[ch - 1]}")
    a.grid(True)
ax[1].plot(models[1]["phase"], model2, "g--", label=f"min error: {len(params2) // 3} kernels, {error2:.2f} %")
for a in ax:
    a.legend(loc="upper left", fontsize=9)
    a.set_ylim(a.get_ylim()[0], a.get_ylim()[1] + 0.35 * np.ptp(a.get_ylim()))  # room for the legend
ax[1].set_xlabel("cardiac phase (rad)")
fig.suptitle("Automatic Gaussian-kernel fits of two mean beats (errors: % of the smoothed beat energy)",
             fontsize=12)

# %% [markdown]
# ## Significant points: the 2026 rule and the legacy rule
# The significant peaks of each rule are the first candidate set of the search: with stopth = inf the
# search stops there (method 0) and returns them as the initial kernel positions. The 'min error'
# search (target 1% error, 10 divisions, 2 random trials) is then run with each rule from the same
# random state (rng(1)), so the two fits differ only by the rule. Lead Vz (MATLAB channel 15) is the
# lead of this record on which the two rules keep different peaks, with the R-peaks of
# `peak_det_likelihood` (on the other leads they keep the same ones and give the same fit).
# %%
compare_channel = 15  # MATLAB channel number (Vz)
ECGmean, meanphase = mean_beat(rec, compare_channel, bins)
cmp = {}
for legacy in (True, False):
    sig_points = ecg_beat_fitter_gmm_auto(ECGmean, meanphase, "min error", np.inf, 10, 2, legacy=legacy)[3]
    rng(1)
    p, model, er, idx, method = ecg_beat_fitter_gmm_auto(ECGmean, meanphase, "min error", 1, 10, 2, legacy=legacy)
    cmp[legacy] = {"sig_points": sig_points, "params": p, "model": model, "error": er, "method": method}
error_legacy_ch15, error_new_ch15 = cmp[True]["error"], cmp[False]["error"]
for legacy, name in ((False, "2026 rule"), (True, "legacy rule")):
    s = cmp[legacy]
    print(f"lead Vz, {name}: {len(s['sig_points'])} significant points, {len(s['params']) // 3} kernels, "
          f"error {s['error']:.3f} %")


def draw_fit(a, beat, phase, s, title):
    """Mean beat, sum of Gaussians, its kernels and the significant points of one fit."""
    a.plot(phase, beat, "k", linewidth=1.5, label="mean beat")
    a.plot(phase, s["model"], "r", linewidth=1.5, label="sum of Gaussians")
    L = len(s["params"]) // 3
    for k in range(L):
        a.plot(phase, ecg_gen_from_phase(s["params"][[k, L + k, 2 * L + k]], phase), "b:",
               label="kernels" if k == 0 else None)
    sp = s["sig_points"]
    a.plot(phase[sp], beat[sp], "go", markerfacecolor="none", markeredgewidth=2, markersize=7,
           label="significant points")
    dup = sp[1:][np.diff(sp) == 0]
    a.plot(phase[dup], beat[dup], "ms", markerfacecolor="none", markeredgewidth=2, markersize=12,
           label="duplicate point" if len(dup) else None)
    a.grid(True)
    a.set_title(title, fontsize=10)
    a.set_xlabel("cardiac phase (rad)")
    a.set_ylabel("amplitude (mV)")


# %% [markdown]
# ## Side-by-side fits of lead Vz
# Each panel: the mean beat referred to its initial isoelectric level (the fitted signal is its
# smoothed version), the significant points of the rule (circles; a duplicate would be marked by a
# square), the fitted sum of Gaussians and its kernels (dotted).
#
# What to look for: the legacy rule keeps one more point on the PR segment, before the QRS complex,
# which gives one more kernel and the smaller error here; the 2026 rule fits the same beat with one
# kernel less. In the legacy fit the two QRS kernels overshoot the waves (about 0.7 and -0.75 mV for
# waves of about 0.55 and -0.5 mV) and partly cancel each other, a milder case of the ill-conditioned
# fit shown next. Neither rule is better on every lead.
# %%
N = len(ECGmean)
beat = ECGmean - np.median(ECGmean[:int(np.ceil(N / 10))])
fig, ax = plt.subplots(1, 2, sharey=True, figsize=(14, 5.5), layout="constrained")
for a, (legacy, name) in zip(ax, ((False, "2026 rule"), (True, "legacy rule"))):
    s = cmp[legacy]
    draw_fit(a, beat, meanphase, s, f"({'ab'[int(legacy)]}) Lead Vz, {name}: error {s['error']:.3f} %, "
             f"{len(s['params']) // 3} kernels (method {s['method']})")
ax[0].legend(loc="lower left")
winner = "legacy" if error_legacy_ch15 < error_new_ch15 else "2026"
fig.suptitle(f"Lead Vz: the two significant-point rules (the {winner} rule gives the smaller error here)",
             fontsize=12)

# %% [markdown]
# ## Ill-conditioned kernels
# Lead V3 (MATLAB channel 9), 'min error' search with the 2026 rule (both rules keep the same points
# on this lead). The fit reaches a small error, but two of its kernels are wide (widths above 0.5
# rad), nearly opposite in amplitude (larger than the R wave) and almost at the same center: their
# sum (thick green) is a small wave, the difference of two large ones. Such a pair is
# ill-conditioned: many combinations of the two amplitudes give nearly the same sum, so their values
# are not physiological and can change with small changes of the beat or of the linear-algebra
# library, while the sum (and the model) stays the same.
#
# What to look for: the two large opposite kernels (dash-dotted), centered on the QRS complex and
# spanning most of the beat, and their small sum (about 0.2 mV, in the ST-T segment).
# %%
ill_channel = 9  # MATLAB channel number (V3)
ECGmean9, meanphase9 = mean_beat(rec, ill_channel, bins)
rng(1)
p9, model9, er9, idx9, method9 = ecg_beat_fitter_gmm_auto(ECGmean9, meanphase9, "min error", 1, 10, 2)
sig9 = ecg_beat_fitter_gmm_auto(ECGmean9, meanphase9, "min error", np.inf, 10, 2)[3]
L9 = len(p9) // 3
area = np.abs(p9[:L9]) * p9[L9:2 * L9]  # |amplitude| x width of each kernel
pair = np.sort(np.argsort(area)[-2:])  # the two kernels of largest |amplitude| x width
pair_sum = ecg_gen_from_phase(p9[np.r_[pair, L9 + pair, 2 * L9 + pair]], meanphase9)
print(f"lead V3: {L9} kernels, error {er9:.3f} %")
for k in pair:
    print(f"  kernel {k + 1}: alpha {p9[k]:6.2f} mV, b {p9[L9 + k]:.2f} rad, theta {p9[2 * L9 + k]:5.2f} rad")
print(f"  largest |sum| of the pair: {np.abs(pair_sum).max():.2f} mV")

N9 = len(ECGmean9)
beat9 = ECGmean9 - np.median(ECGmean9[:int(np.ceil(N9 / 10))])
fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
draw_fit(ax, beat9, meanphase9, {"sig_points": sig9, "params": p9, "model": model9},
         f"Lead V3: error {er9:.3f} %, {L9} kernels (method {method9})")
for k, c in zip(pair, ("C1", "C4")):
    ax.plot(meanphase9, ecg_gen_from_phase(p9[[k, L9 + k, 2 * L9 + k]], meanphase9), color=c, ls="-.", lw=2,
            label=f"kernel {k + 1}: alpha {p9[k]:.2f} mV, b {p9[L9 + k]:.2f} rad")
ax.plot(meanphase9, pair_sum, "g", lw=3, label="sum of the two")
ax.legend(loc="lower left", fontsize=9)
fig.suptitle("Two large opposite kernels cancel each other: an ill-conditioned fit", fontsize=12)
plt.show()

# %% [markdown]
# A smaller number of kernels, or bounds on the kernel widths, avoids such pairs; the interactive
# fitter (`ecg_beat_fitter_gmm_gui`) lets the user remove one of them and refit.
