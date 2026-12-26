"""Wave boundaries on the 12-lead average beat: half Gaussians, the tangent method, the ST level, NSCA and wavedet.

The waves of a 12-lead ECG are measured on its average beat, where the noise is low. Beyond the delineator of the
average beat (`ecg_delineate_avg_beat`), OSET has the tools it is built from, which can be used on their own:

- `half_gaussian_bounds` refines a wave's onset and offset by fitting half Gaussians to its two sides (the boundary
  is the center -/+ 3 widths, as in the QT estimators);
- the tangent method (`tangent_baseline_bound`; Lepeschkin and Surawicz, Circulation 1952;6(3):378-388,
  doi:10.1161/01.CIR.6.3.378): the T end is where the tangent at the steepest descent of the T wave meets the
  baseline, given as a level, as a straight line (`segment_line`, a line fitted to a segment) or computed on a smooth
  model of the wave's side (`model_curve`); `envelope_poly_peak` finds the peak of a wave's envelope by a polynomial
  fit;
- `st_level_model` measures the ST level at J + 80 ms with a sample, a line or a quadratic model;
- `ecg_wave_components_nsca` extracts one component per wave with nonstationary component analysis (NSCA; Sameni,
  Jutten and Shamsollahi, IEEE Trans. Signal Process. 2010;58(4):2363-2374, doi:10.1109/TSP.2009.2037353): the
  combination of the leads that maximizes the energy of the wave against the rest of the record;
- `ecg_delineate_wavedet` is the port of the wavelet delineator wavedet of ecg-kit (Martinez et al., IEEE Trans.
  Biomed. Eng. 2004;51(4):570-581, doi:10.1109/TBME.2003.821031), which delineates every beat of every lead (in
  third_party/wavedet).

Data: sample record ecg_0006, a PTB-XL 12-lead ECG (10 s, 500 Hz); the samples are ADC counts, 1000 per mV
(description field of the record), converted here to uV. The chain of `ecg_delineate_12lead` (filters, R peaks,
dominant beats, median beat) gives the average beat.

What to look for: the tangents of the T wave and where they cross the baseline (before the half-Gaussian end, which
follows the slow tail of the wave); the three ST readings at J + 80 ms and the references they subtract; the NSCA
components averaged over the beats (a clear QRS and T, a weak P); why wavedet's multilead QRS is longer than that of
the average beat. What to try: `params={"shape": "sigmoid"}` in `half_gaussian_bounds`, the ST level at J + 60 ms,
or wavedet with `params={"faithful": True}`.

The points are sample indexes (0-based in Python, 1-based in MATLAB); they are printed in ms from the R peak of the
average beat, the same in both languages.

Python twin of matlab/examples/ecg/example_avg_beat_wave_bounds.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.delineation import (
    ecg_delineate_12lead,
    ecg_delineate_avg_beat,
    ecg_delineate_wavedet,
    ecg_wave_components_nsca,
    envelope_poly_peak,
    half_gaussian_bounds,
    model_curve,
    segment_line,
    tangent_baseline_bound,
)
from oset.ecg.features import st_level_model

# %% [markdown]
# ## The average beat and its points
# `ecg_delineate_12lead` (with the points of the average beat only: fiducial_source "average") filters the leads,
# detects the R peaks, selects the dominant beats and computes their median beat; `ecg_delineate_avg_beat` then
# delineates that beat over the eight independent leads (I, II, V1-V6, so that the limb leads do not count twice),
# with the median RR interval as the limit of the T search. What to look for in the figure: one set of points for
# all the leads (onsets solid, ends dashed), the same in leads II and V2.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]
ecg = 1000 * (rec["data"] - rec["adc_zero"].T) / rec["adc_gain"].T  # uV
leads = rec["channel_names"]
out = ecg_delineate_12lead(ecg, fs, leads, fiducial_source="average")
avg, center = out["avg_beat"], out["avg_center"]
sv = [leads.index(name) for name in ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")]
rr = out["info"]["rr_ms"]
dl = ecg_delineate_avg_beat(avg, fs, center, rr, None, sv, out["info"]["rr_next_ms"])
g = dl["global"]


def ms(k):
    """ms from the R peak of the average beat."""
    return (k - center) * 1000.0 / fs


print(f"{len(out['r_peaks'])} beats, {int(out['dominant'].sum())} dominant, median RR {rr:.0f} ms")
print("average-beat points (ms from the R peak):",
      ", ".join(f"{k} {ms(v):.0f}" for k, v in g.items() if v is not None))
tb = ms(np.arange(avg.shape[1]))  # ms from the R peak
colors = {"p": "g", "qrs": "b", "t": "r"}
fig, axs = plt.subplots(2, 1, figsize=(14, 5.5), sharex=True)
for ax, lead in zip(axs, ("II", "V2")):
    ax.plot(tb, avg[leads.index(lead)], "k", lw=1, label="median beat")
    for w, col in colors.items():
        ax.axvline(ms(g[w + "_onset"]), color=col, lw=1.2, label=f"{w.upper()} onset")
        ax.axvline(ms(g[w + "_offset"]), color=col, lw=1.2, ls="--", label=f"{w.upper()} end")
    ax.set_ylabel(f"lead {lead} (uV)")
    ax.grid(True, alpha=0.3)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9)
axs[0].set_title("One set of global points for all the leads: the median beat of leads II and V2")
axs[-1].set_xlabel("ms from the R peak")
fig.tight_layout()

# %% [markdown]
# The points are common to the leads: each wave starts at its earliest lead and ends at its latest. 0 ms is the R
# peak of the average beat (the point the beats are aligned on), not the peak of each lead: lead II peaks about 20 ms
# earlier, V2 has its deep S wave there.
#
# ## Half-Gaussian bounds of the T wave, and the ST level
# On lead II, the T peak is the largest deviation from the T onset level; the search range extends half the T
# duration on both sides (but not before the QRS end). `st_level_model` reads the ST level at J + 80 ms (the usual
# reading point; J is the QRS end) in three ways: the sample at J + 80 ms against the mean of the 10 ms before the QRS
# onset; a straight line fitted to the ST segment (J to the T onset) against the PR line (a line fitted to the PR
# segment, P end to QRS onset, read at the QRS onset); a quadratic fitted to the ST segment against the mean. What to
# look for in the figure: (top) the whole median beat of lead II, with the two zoomed spans shaded; (bottom) the
# reference levels (left, PR segment) and the ST models (right, ST segment) whose difference at J + 80 ms is the ST
# level.
# %%
y = avg[leads.index("II")]
a, b = g["t_onset"], g["t_offset"]
pk = a + int(np.argmax(np.abs(y[a:b + 1] - y[a])))
half = (b - a) // 2  # samples: half the T duration
lo, hi = max(g["qrs_offset"], a - half), min(len(y) - 1, b + half)
pol = 1 if y[pk] >= y[a] else -1  # polarity of the T wave
hg = half_gaussian_bounds(y, fs, pk, lo, hi, pol=pol)
print(f"T wave, lead II: onset {ms(a):.0f} ms, peak {ms(pk):.0f} ms, end {ms(b):.0f} ms (average beat); "
      f"half-Gaussian onset {ms(hg['onset']):.1f} ms, end {ms(hg['offset']):.1f} ms")
at_ms = 80.0  # ms after the J point (QRS end)
ref_ms = 10.0  # ms: window of the "mean" reference before the QRS onset
st_models = (("sample", "mean"), ("line", "pr_line"), ("quad", "mean"))
st = {}
for model, ref in st_models:
    st[model] = st_level_model(y, fs, g["qrs_onset"], g["qrs_offset"], g["t_onset"], g["p_offset"], at_ms, model, ref,
                               ref_ms)
    print(f"ST level at J + {at_ms:.0f} ms, {model} model, {ref} reference: {st[model]:.1f} uV")
# The fits st_level_model reads, drawn: the PR line and the ST line and quadratic (least squares, as in the function)
on, j_pt, t_on, p_off = g["qrs_onset"], g["qrs_offset"], g["t_onset"], g["p_offset"]
at = j_pt + round(at_ms * fs / 1000)  # the reading point (sample)
ref_mean = np.mean(y[on - round(ref_ms * fs / 1000):on + 1])
i_pr = np.arange(p_off, on + 1)
pr_fit = np.polyfit(i_pr - p_off, y[i_pr], 1)
i_st = np.arange(j_pt, t_on + 1)
st_fit = {m: np.polyfit(i_st - j_pt, y[i_st], k) for m, k in (("line", 1), ("quad", 2))}
ref_pr = np.polyval(pr_fit, on - p_off)
print(f"references: mean of the {ref_ms:.0f} ms before the QRS onset {ref_mean:.1f} uV, PR line at the QRS onset "
      f"{ref_pr:.1f} uV")
pr_view, st_view = (ms(p_off) - 30, ms(on) + 20), (ms(j_pt) - 20, ms(t_on) + 30)  # ms: the zoomed spans
fig, axd = plt.subplot_mosaic([["beat", "beat"], ["pr", "st"]], figsize=(14, 8), height_ratios=[1, 1.4])
axd["beat"].plot(tb, y, "k", lw=1.2)
axd["beat"].axvspan(*pr_view, color="m", alpha=0.12, lw=0, label="PR segment (zoom, bottom left)")
axd["beat"].axvspan(*st_view, color="C1", alpha=0.15, lw=0, label="ST segment (zoom, bottom right)")
axd["beat"].set_title("The median beat of lead II (shaded: the two zooms)")
axs = [axd["pr"], axd["st"]]
axs[0].plot(tb, y, "k", lw=1.2, label="lead II, median beat")
axs[0].plot(tb[i_pr], np.polyval(pr_fit, i_pr - p_off), "m", lw=2.5, label="PR line (P end to QRS onset)")
axs[0].plot(ms(on), ref_pr, "ms", ms=8, label="PR line at the QRS onset")
axs[0].hlines(ref_mean, ms(on) - ref_ms, ms(on), color="c", lw=4, label=f"mean of the {ref_ms:.0f} ms before the QRS")
axs[0].axvline(ms(on), color="b", lw=1, label="QRS onset")
axs[0].set_xlim(pr_view)
axs[0].set_title("References: the PR line and the mean before the QRS onset")
axs[1].plot(tb, y, "k", lw=1.2, label="lead II, median beat")
axs[1].plot(tb[i_st], np.polyval(st_fit["line"], i_st - j_pt), "C1", lw=2, label="ST line (J to T onset)")
axs[1].plot(tb[i_st], np.polyval(st_fit["quad"], i_st - j_pt), "C2", lw=2, label="ST quadratic (J to T onset)")
axs[1].plot(ms(at), y[at], "ko", ms=8, label="sample at J + 80 ms")
axs[1].axhline(ref_mean, color="c", ls=":", lw=1.5, label="mean reference")
axs[1].axhline(ref_pr, color="m", ls=":", lw=1.5, label="PR-line reference")
axs[1].axvline(ms(j_pt), color="b", lw=1, ls="--", label="J point (QRS end)")
axs[1].axvline(ms(at), color="k", lw=1, ls="--", label="J + 80 ms")
axs[1].set_xlim(st_view)
axs[1].set_title("ST models: " + ", ".join(f"{m} {st[m]:.1f} uV" for m, _ in st_models))
for ax in axd.values():
    ax.set_xlabel("ms from the R peak")
    ax.set_ylabel("uV")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
axd["beat"].legend(fontsize=9, loc="upper right")
y_win = np.r_[y[p_off:on + 1], y[j_pt:t_on + 1]]  # the PR and ST segments
for ax in axs:
    ax.set_ylim(y_win.min() - 30, y_win.max() + 30)
fig.suptitle("ST level of lead II at J + 80 ms: an ST reading minus a reference level")
fig.tight_layout()

# %% [markdown]
# The two references agree within 1 uV here (the PR segment is flat), so the three ST levels differ by their ST
# reading: the sample at J + 80 ms falls on a dip of the residual noise of the median beat (14 uV); the line and the
# quadratic, fitted over the whole ST segment, average that noise (20 to 24 uV); the line, which cannot bend with the
# segment rising into the T wave, reads highest. All three are far below the 100 uV (0.1 mV) of the usual ST
# elevation thresholds.
#
# ## The tangent method: envelope peak, baseline line, model and tangent
# The T end where the tangent at the steepest descent meets the baseline: from the recorded samples with the
# right level of the half-Gaussian fit, from the half-Gaussian model of the right side (`model_curve`), and with
# the straight TP baseline fitted to the 60 ms after the T end (`segment_line`). `envelope_poly_peak` gives the
# peak of the T envelope (the RMS curve of the leads) by a fourth-order polynomial fit. What to look for in the
# figure (left, the whole median beat of lead II with the zoom shaded; right, the end of its T wave): the
# tangents (thin lines, drawn as `tangent_baseline_bound`
# computes them, at the steepest point of the samples or of the model) meet the baseline where the steep descent
# ends, before the half-Gaussian end and the end of the average-beat delineator, which follow the slow tail.
# %%
t_env_peak = envelope_poly_peak(dl["curves"]["t_rms"], a, b)
tp = segment_line(y, b, b + round(0.06 * fs))  # the 60 ms after the T end
model = model_curve(y, len(y), hg=hg, side="right")
ends = {"samples": tangent_baseline_bound(y, fs, pk, lo, hi, pol, "right", hg["level_right"]),
        "model": tangent_baseline_bound(y, fs, pk, pk, hi, pol, "right", hg["level_right"], curve=model),
        "TP line": tangent_baseline_bound(y, fs, pk, lo, hi, pol, "right", None, tp)}
print(f"T peak: lead II {ms(pk):.0f} ms, envelope polynomial {ms(t_env_peak):.1f} ms")
print(f"TP baseline slope: {tp[0] * fs / 1000:.3f} uV/ms")
print("T end by the tangent (ms):", ", ".join(f"{k} {ms(v):.1f}" for k, v in ends.items()))
i_tp = np.arange(b, b + round(0.06 * fs) + 1)  # the TP segment of segment_line


def tangent(src):
    """Steepest point (sample) and slope (uV per sample) of the descent of `src` after the T peak."""
    d = np.gradient(pol * src)
    i = pk + int(np.nanargmin(d[pk:hi + 1]))
    return i, pol * d[i]


t_view = (ms(pk) - 20, ms(hi) + 20)  # ms: the zoomed span
fig, axs = plt.subplots(1, 2, figsize=(15, 5), gridspec_kw={"width_ratios": [1, 1.5]})
axs[0].plot(tb, y, "k", lw=1.2)
axs[0].axvspan(*t_view, color="tab:blue", alpha=0.12, lw=0)
axs[0].set_title("The median beat of lead II (shaded: the zoom)")
axs[0].set_xlabel("ms from the R peak")
axs[0].set_ylabel("uV")
axs[0].grid(True, alpha=0.3)
plt.sca(axs[1])
plt.plot(tb, y, "k", lw=1.2, label="lead II, median beat")
plt.plot(tb, model, "g", lw=1, label="half-Gaussian model (right side)")
plt.axhline(hg["level_right"], color="g", ls=":", lw=1, label="baseline level of the fit")
plt.plot(tb[i_tp], tp[0] * i_tp + tp[1], "m", lw=2.5, label="TP line (segment_line)")
for name, src, col in (("samples", y, "C0"), ("model", model, "C1")):
    i, slope = tangent(src)
    end_k = ends[name]
    kk = np.linspace(i - 0.02 * fs, end_k + 0.01 * fs, 50)
    plt.plot(ms(kk), src[i] + slope * (kk - i), color=col, lw=1, label=f"tangent at the steepest point ({name})")
    plt.plot(ms(i), src[i], "o", color=col, ms=6)
for (k, v), col in zip(ends.items(), ("C0", "C1", "m")):
    plt.axvline(ms(v), color=col, lw=1, ls="--", label=f"T end, tangent ({k})")
plt.axvline(ms(hg["offset"]), color="g", lw=1, ls="-.", label="T end, half-Gaussian")
plt.axvline(ms(b), color="r", lw=1, ls="-.", label="T end, average-beat delineator")
plt.xlim(t_view)
win_y = y[pk - round(0.02 * fs):hi + 1]
plt.ylim(win_y.min() - 0.1 * np.ptp(win_y), win_y.max() + 0.1 * np.ptp(win_y))
plt.xlabel("ms from the R peak")
plt.ylabel("uV")
plt.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
plt.title("Zoom on the T end")
plt.grid(True, alpha=0.3)
fig.suptitle("T end of lead II: the tangents reach the baseline before the half-Gaussian and average-beat ends")
plt.tight_layout()

# %% [markdown]
# The samples and the TP line share the tangent of the recorded beat (they differ only in the baseline it meets);
# the model's tangent is a little less steep, so its T end is later. The spread of the T ends (about 45 ms between
# the tangent and the half-Gaussian end) is the spread of the T-end definitions, not a measurement error.
#
# ## NSCA components of the waves
# One component per wave from the eight independent leads, over the dominant beats; the window of each wave is that
# of the average beat (samples from the R peak). The first generalized eigenvalue is the ratio maximized by NSCA:
# the power of the component inside the wave windows relative to its power over the whole record (1: no
# concentration in the windows). What to look for in the first figure (3 s of the three components, in uV, scaled
# to their largest lead, with the windows of their wave shaded): the QRS component, with the largest eigenvalue, is
# large only inside its windows; the T component shows its T waves above the noise; the P component, with an
# eigenvalue of about 2, is mostly noise beat by beat.
# %%
pos = (out["r_peaks"] + out["beat_lags"])[out["dominant"]]
win = {w: [g[w + "_onset"] - center, g[w + "_offset"] - center] for w in ("p", "qrs", "t")}
comp = ecg_wave_components_nsca(out["ecg_filtered"][sv], pos, win)
for w, c in comp.items():
    print(f"{w:4s} component: window {1000 * win[w][0] / fs:.0f} to {1000 * win[w][1] / fs:.0f} ms, "
          f"first eigenvalue {c['eig'][0]:.2f}")
t = np.arange(ecg.shape[1]) / fs  # s
show_s = (0.5, 3.5)  # s: 3 s, three beats
fig, axs = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True)
for ax, (w, c) in zip(axs, comp.items()):
    for k in pos:
        ax.axvspan((k + win[w][0]) / fs, (k + win[w][1]) / fs, color=colors[w], alpha=0.15, lw=0)
    ax.plot(t, c["y"], color=colors[w], lw=0.8)
    ax.set_ylabel("uV")
    ax.set_title(f"{w.upper()} component (first eigenvalue {c['eig'][0]:.2f}); shaded: the {w.upper()} windows")
axs[-1].set_xlim(show_s)
axs[-1].set_xlabel("time (s)")
fig.suptitle("NSCA components beat by beat: the QRS and T components stand out, the P component is noisy")
fig.tight_layout()

# %% [markdown]
# A wave hidden in the noise of single beats can still be found by averaging. What to look for in the second figure
# (each component cut around every dominant beat that has 300 ms before and 500 ms after its R peak in the record;
# the mean and the +/- 1 SD band over those beats): each component has its wave inside its own window.
# %%
seg_ms = (-300.0, 500.0)  # ms around the R peak
ks = np.arange(round(seg_ms[0] * fs / 1000), round(seg_ms[1] * fs / 1000) + 1)
in_rec = pos[(pos + ks[0] >= 0) & (pos + ks[-1] < ecg.shape[1])]
fig, axs = plt.subplots(1, 3, figsize=(14, 4))
for ax, (w, c) in zip(axs, comp.items()):
    beats = np.array([c["y"][k + ks] for k in in_rec])
    mu, sd = beats.mean(axis=0), beats.std(axis=0, ddof=1)
    tk = 1000 * ks / fs
    ax.axvspan(1000 * win[w][0] / fs, 1000 * win[w][1] / fs, color=colors[w], alpha=0.15, lw=0,
               label=f"{w.upper()} window")
    ax.fill_between(tk, mu - sd, mu + sd, color=colors[w], alpha=0.3, lw=0, label="+/- 1 SD over the beats")
    ax.plot(tk, mu, color=colors[w], lw=1.5, label=f"mean of {len(in_rec)} beats")
    ax.set_xlabel("ms from the R peak")
    ax.set_title(f"{w.upper()} component, beat-synchronous average")
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(True, alpha=0.3)
axs[0].set_ylabel("uV")
fig.tight_layout()

# %% [markdown]
# Averaged, the P component does carry the P wave (a deflection of about 50 uV in the P window, against about
# +/- 20 uV of noise elsewhere): NSCA found the combination of the leads where the P wave is largest, but beat by beat
# that wave is about as large as the noise, hence the first figure and the low eigenvalue. The QRS component is clean
# (narrow band, eigenvalue 9); the T component holds the inverted T wave and a small spike at the R peak, where a
# little of the QRS leaks into it.
#
# ## wavedet (ecg-kit)
# The wavelet delineator delineates every beat of every lead of the filtered ECG, at the R peaks of the chain, and
# combines the leads into multilead marks; its median QRS duration is compared with that of the average beat. What
# to look for in the figure (3 s of lead II with the wavedet marks of every beat): the multilead marks are placed
# beat by beat; the QRS onset and end marks enclose the whole QRS of lead II, with some margin.
# %%
wd = ecg_delineate_wavedet(out["ecg_filtered"], fs, out["r_peaks"])
qrs_wd = (wd["QRSoff"] - wd["QRSon"]) * 1000.0 / fs
print(f"QRS duration: wavedet median {np.nanmedian(qrs_wd):.0f} ms, "
      f"average beat {(g['qrs_offset'] - g['qrs_onset']) * 1000.0 / fs:.0f} ms")
qt_wd = (wd["Toff"] - wd["QRSon"]) * 1000.0 / fs
print(f"QT interval: wavedet median {np.nanmedian(qt_wd):.0f} ms, "
      f"average beat {(g['t_offset'] - g['qrs_onset']) * 1000.0 / fs:.0f} ms")
x_ii = out["ecg_filtered"][leads.index("II")]
plt.figure(figsize=(14, 3.8))
plt.plot(t, x_ii, "k", lw=0.8, label="lead II (filtered)")
for key, mark, lab in (("Pon", "g>", "P onset"), ("QRSon", "b>", "QRS onset"), ("QRSoff", "b<", "QRS end"),
                       ("Toff", "r<", "T end")):
    v = wd[key][np.isfinite(wd[key])].astype(int)
    plt.plot(t[v], x_ii[v], mark, label=lab)
plt.xlim(show_s)
plt.xlabel("time (s)")
plt.ylabel("uV")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0))
plt.title("wavedet multilead marks of every beat on lead II")
plt.tight_layout()

# %% [markdown]
# Why is wavedet's QRS (about 110 ms) longer than that of the average beat (92 ms)? wavedet delineates each lead of
# each beat, then its multilead rule keeps, beat by beat, about the earliest QRS onset and the latest QRS end of the
# leads. What to look for in the figure: left, the 12 leads of the whole median beat, with the zoom shaded; middle,
# the zoom around the QRS with both sets of QRS bounds; right, the median QRS of each lead by wavedet (onset to
# end, over the beats) against the multilead and
# average-beat bounds. The multilead onset (-60 ms) is at or before the earliest leads (III and aVF, -58 ms), the
# multilead end (52 ms) is later than most leads (36 to 48 ms), toward aVF (62 ms); the average-beat delineator reads the eight independent leads of one low-noise median beat, so its bounds
# fall inside the spread of the per-lead wavedet bounds. Both are valid conventions; durations measured by different
# delineators should not be mixed.
# %%
r = out["r_peaks"]
lead_on = np.array([np.nanmedian(np.asarray(d["QRSon"], dtype=float) - r) for d in wd["per_lead"]]) * 1000 / fs
lead_off = np.array([np.nanmedian(np.asarray(d["QRSoff"], dtype=float) - r) for d in wd["per_lead"]]) * 1000 / fs
ml_on, ml_off = np.nanmedian(wd["QRSon"] - r) * 1000 / fs, np.nanmedian(wd["QRSoff"] - r) * 1000 / fs
print("wavedet per-lead median QRS (ms from the R peak):",
      ", ".join(f"{name} {a_:.0f} to {b_:.0f}" for name, a_, b_ in zip(leads, lead_on, lead_off)))
print(f"wavedet multilead median QRS: {ml_on:.0f} to {ml_off:.0f} ms; average beat: {ms(g['qrs_onset']):.0f} to "
      f"{ms(g['qrs_offset']):.0f} ms")
qrs_view = (-120, 120)  # ms: the zoomed span
fig, (ax_beat, *axs) = plt.subplots(1, 3, figsize=(16, 5), gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
for i in range(len(leads)):
    for ax in (ax_beat, axs[0]):
        ax.plot(tb, avg[i], lw=0.9, color="0.2" if i in sv else "0.6")
ax_beat.axvspan(*qrs_view, color="tab:blue", alpha=0.12, lw=0)
ax_beat.set_title("The 12 leads of the median beat (shaded: the zoom)")
ax_beat.set_xlabel("ms from the R peak")
ax_beat.set_ylabel("uV")
ax_beat.grid(True, alpha=0.3)
for ax in axs:
    ax.axvline(ml_on, color="b", lw=1.5, label="wavedet multilead (median)")
    ax.axvline(ml_off, color="b", lw=1.5)
    ax.axvline(ms(g["qrs_onset"]), color="c", lw=1.5, ls="--", label="average-beat delineator")
    ax.axvline(ms(g["qrs_offset"]), color="c", lw=1.5, ls="--")
    ax.set_xlim(qrs_view)
    ax.set_xlabel("ms from the R peak")
    ax.grid(True, alpha=0.3)
axs[0].set_title("Zoom on the QRS (dark: the 8 independent leads)")
axs[0].legend(loc="lower left", fontsize=9)
yk = np.arange(len(leads))
axs[1].hlines(yk, lead_on, lead_off, color="k", lw=4)
axs[1].set_yticks(yk)
axs[1].set_yticklabels(leads)
axs[1].invert_yaxis()
axs[1].set_title("wavedet QRS of each lead (median over the beats)", fontsize=10)
fig.suptitle(f"wavedet QRS {np.nanmedian(qrs_wd):.0f} ms (multilead) against "
             f"{ms(g['qrs_offset']) - ms(g['qrs_onset']):.0f} ms (average beat): earliest onset and latest end of "
             "the leads")
fig.tight_layout()
plt.show()
