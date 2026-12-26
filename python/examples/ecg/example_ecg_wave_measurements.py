"""Measuring the waves of one ECG beat: levels, amplitudes, areas, slopes, timings, QRS labels and axis.

Once a beat is delineated (P, QRS and T onsets, peaks and offsets), the clinical ECG measurements are
simple operations on the samples between those points: a reference level (the PR segment), an amplitude
against it (ST elevation at J + 80 ms, the QRS peak-to-peak), an area (in uV ms, 4000 uV ms = 1 Ashman
unit, a 1 mm x 1 mm square of ECG paper), a slope (uV/ms, or degrees on paper), a time between two points
(PR, QT in ms) and its heart-rate correction (QTc). The QRS complex is cut into its waves (Q, R, S, R',
named by sign and order) and the frontal QRS axis follows from the net QRS areas of two limb leads.

The record is the PTB-XL 12-lead ECG ecg_0006 (500 Hz, stored as integers of 1 uV, i.e. 1000 per mV). The
beat measured is its median beat, delineated by `ecg_delineate_avg_beat`: the same chain (prefilter,
R-peaks of `peak_det_likelihood`, dominant beats, median beat) as the other 12-lead examples of this
record, so the QRS duration and the QT agree with theirs. Fractional points are allowed: the
measurements interpolate between samples.

What to look for: the PR level used by all the measurements, the rS pattern of V1, the small terminal s
wave of V5 that rule 5 of `ecg_qrs_wave_labels` removes, the QTc of the four correction formulas (they
agree at RR = 1000 ms and part at faster and slower rates) and the QRS axis inside the normal range.
Try other leads.

References: H. C. Bazett, Heart 1920;7:353-370, reprinted in Ann Noninvasive Electrocardiol 1997;2:177-194,
doi:10.1111/j.1542-474X.1997.tb00325.x; L. S. Fridericia, Acta Med Scand 1920;53:469-486, English
translation in Ann Noninvasive Electrocardiol 2003;8:343-351, doi:10.1046/j.1542-474X.2003.08413.x;
A. Sagie et al. (Framingham), Am J Cardiol 1992;70:797-801, doi:10.1016/0002-9149(92)90562-D; M. Hodges et
al., J Am Coll Cardiol 1983;1:694 (abstract); P. Kligfield et al., Circulation 2007;115:1306-1324,
doi:10.1161/CIRCULATIONAHA.106.180200 (hexaxial reference system); B. Surawicz et al., J Am Coll Cardiol
2009;53:976-981, doi:10.1016/j.jacc.2008.12.013 (axis deviation beyond -30 and +90 degrees).

Python twin of matlab/examples/ecg/example_ecg_wave_measurements.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import avg_beat_multilead, beat_clustering_correlation
from oset.ecg.delineation import ecg_delineate_avg_beat
from oset.ecg.denoising import ecg_prefilter_diagnostic
from oset.ecg.features import (
    ecg_axis_angle,
    ecg_frontal_axis,
    ecg_qrs_wave_labels,
    ecg_reference_level,
    ecg_wave_amplitude,
    ecg_wave_area,
    ecg_wave_peaks,
    ecg_wave_point,
    ecg_wave_slope,
    ecg_wave_timing,
    qt_correction,
)
from oset.ecg.peak_detection import peak_det_likelihood, peak_det_refine_multilead

# %% [markdown]
# ## Data, median beat and the points of the beat
# The prefilter (its defaults: 0.5 Hz zero-phase high-pass, automatic mains notch) removes the baseline;
# the R-peaks of `peak_det_likelihood` are refined on all leads, the beats are clustered and the dominant
# ones averaged into a median beat (500 ms before to 700 ms after the R-peak). `ecg_delineate_avg_beat`
# gives its P, QRS and T points, which are sample indexes of the median beat (0-based in Python, 1-based
# in MATLAB: the MATLAB values are one larger; the R-peak is sample 250 in Python, 251 in MATLAB). The
# median RR interval is the RR of the beat. Leads I, II, aVF, V1 and V5 are used below (uV).
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]  # Hz
ecg, _ = ecg_prefilter_diagnostic(rec["data"].astype(float), fs)  # uV
r, _ = peak_det_refine_multilead(ecg, fs, np.asarray(peak_det_likelihood(ecg, fs)[2], dtype=int))
labels, lags, _ = beat_clustering_correlation(ecg, fs, r)
pos = (r + lags)[labels == 0]  # alignment samples of the dominant beats
pre, post = round(0.5 * fs), round(0.7 * fs)  # samples: 500 ms before and 700 ms after the R-peak
use = pos[(pos - pre >= 0) & (pos + post < ecg.shape[1])]
avg, _ = avg_beat_multilead(ecg, use, pre, post, "median")
rr_ms = float(np.median(np.diff(r))) * 1000.0 / fs  # ms
g = ecg_delineate_avg_beat(avg, fs, pre, rr_ms)["global"]
p = {"pon": float(g["p_onset"]), "poff": float(g["p_offset"]), "qrson": float(g["qrs_onset"]), "r": float(pre),
     "qrsoff": float(g["qrs_offset"]), "ton": float(g["t_onset"]), "toff": float(g["t_offset"])}
leads = {"I": avg[0], "II": avg[1], "aVF": avg[5], "V1": avg[6], "V5": avg[10]}  # uV
print(f"{len(use)} beats averaged, median RR {rr_ms:.0f} ms")
print("points (samples of the median beat):", ", ".join(f"{k} {v:g}" for k, v in p.items()))
print(f"QRS duration {ecg_wave_timing(fs, p['qrson'], p['qrsoff']):.0f} ms")
x = leads["V1"]

# %% [markdown]
# ## Reference level
# The isoelectric reference is the PR segment (P offset to QRS onset): its mean, median or the line
# through its two ends (value v0 at sample t0 and slope, a baseline that follows a drift), or the sample at the
# QRS onset. The mean is used below.
# %%
for k in ("mean", "median"):
    print(f"PR level {k:6s} {ecg_reference_level(x, fs, p['poff'], p['qrson'], kind=k):8.2f} uV")
v0, t0, slope = ecg_reference_level(x, fs, p["poff"], p["qrson"], kind="line")
print(f"PR line: {v0:.2f} uV at sample {t0:.0f}, slope {slope:.3f} uV/sample")
print(f"QRS onset    {ecg_reference_level(x, fs, p['qrson'], kind='point'):8.2f} uV")
pr = ecg_reference_level(x, fs, p["poff"], p["qrson"], kind="mean")

# %% [markdown]
# ## Amplitudes, areas and slopes
# The ST level 80 ms after the J point (the QRS offset), the QRS extreme and peak-to-peak amplitudes,
# the QRS areas (signed and absolute, in Ashman units of 4000 uV ms) and the ST slope (uV/ms, and its
# angle on paper at 10 mm/mV and 25 mm/s, the standard ECG paper; the amplitudes are in uV, 1000 per mV).
# %%
st_offset_ms = 80.0  # ms after the J point: the usual ST measurement point
ashman = 4000.0  # uV ms per Ashman unit
print(f"ST at J + 80 ms   {ecg_wave_amplitude(x, fs, p['qrsoff'], kind='value', ref=pr, offset_ms=st_offset_ms):8.1f} uV")
print(f"QRS extreme       {ecg_wave_amplitude(x, fs, p['qrson'], p['qrsoff'], kind='extreme', ref=pr):8.1f} uV")
print(f"QRS peak-to-peak  {ecg_wave_amplitude(x, fs, p['qrson'], p['qrsoff'], kind='peak_to_peak'):8.1f} uV")
for m in ("signed", "absolute"):
    print(f"QRS area {m:8s} {ecg_wave_area(x, fs, p['qrson'], p['qrsoff'], mode=m, ref=pr) / ashman:8.2f} Ashman")
print(f"ST slope          {ecg_wave_slope(x, fs, p['qrsoff'], p['ton']):8.3f} uV/ms")
print(f"ST slope on paper {ecg_wave_slope(x, fs, p['qrsoff'], p['ton'], kind='angle', mm_per_mv=10.0, mm_per_s=25.0, amplitude_per_mv=1000.0):8.1f} deg")

# %% [markdown]
# ## The waves of the QRS complex
# The QRS complex of V1 is split at its crossings of the PR level into waves of at least 20 uV
# (smaller deflections are noise at this resolution). The "names" are the canonical labels (Q, R, S, R',
# upper case); the "pattern" writes the waves below 150 uV in lower case, the clinical notation (here rS:
# a small r and a deep S, the usual V1 of a normal heart). The negative peaks of the complex are counted
# separately (a dip of at least 30 uV separates two peaks).
#
# What to look for in the figure (the median beat of V1, ms from the R-peak): every measurement is read
# against the PR level (dashed), set by the PR segment (gray); the QRS waves are filled against it; the
# J point, the ST point at J + 80 ms and the T peak are marked.
# %%
min_amp_uv = 20.0  # uV, smallest wave
small_uv = 150.0  # uV, below which a wave is written in lower case in the pattern
min_dip_uv = 30.0  # uV, dip between two separate peaks
w = ecg_qrs_wave_labels(x, fs, p["qrson"], p["qrsoff"], ref=pr, min_amp=min_amp_uv, small_below=small_uv)
print(f"pattern {w['pattern']}  polarity code {w['polarity_code']:g}")
for name, a, d in zip(w["names"], w["amp"], w["dur"]):
    print(f"  {name:3s} amplitude {a:8.1f} uV, duration {d:5.1f} ms")
n_s, _, a_s = ecg_wave_peaks(x, fs, p["qrson"], p["qrsoff"], sign=-1, ref=pr, min_dip=min_dip_uv)
print(f"negative QRS peaks: {n_s:g}  amplitudes (uV):", np.round(a_s, 1))


def case(ww):
    """The label of every wave as written in the pattern: lower case below small_uv."""
    return [n.lower() if abs(a) < small_uv else n for n, a in zip(ww["names"], ww["amp"])]


def ms(k):
    """Sample index of the median beat -> ms from the R-peak."""
    return (np.asarray(k, dtype=float) - p["r"]) * 1000.0 / fs


win = np.arange(round(p["pon"]) - 20, round(p["toff"]) + 40)  # samples: before the P wave to after the T wave
j80 = ecg_wave_point(fs, p["qrsoff"], kind="shift", ms=st_offset_ms)
st80 = ecg_wave_amplitude(x, fs, p["qrsoff"], kind="value", ref=pr, offset_ms=st_offset_ms)
t_pk = ecg_wave_point(fs, p["ton"], p["toff"], kind="extreme_index", ecg=x, ref=pr, extreme="max")
plt.figure(figsize=(12, 4.5))
plt.axvspan(ms(p["poff"]), ms(p["qrson"]), color="0.85", label="PR segment (reference)")
plt.plot(ms(win), x[win], "k", lw=1, label="V1 (median beat)")
plt.axhline(pr, color="0.4", ls="--", lw=1, label=f"PR level ({pr:.1f} uV)")
for name, lab, on, off in zip(w["names"], case(w), w["onset"], w["offset"]):
    kk = np.arange(int(np.ceil(on)), int(np.floor(off)) + 1)
    plt.fill_between(ms(kk), pr, x[kk], alpha=0.4, label=f"QRS wave {lab} (name {name})")
plt.axvline(ms(p["qrsoff"]), color="tab:purple", ls=":", label="J point (QRS offset)")
plt.plot(ms(j80), pr + st80, "o", color="tab:purple", label=f"ST at J + 80 ms ({st80:.1f} uV)")
plt.plot(ms(t_pk), x[int(t_pk)], "v", color="tab:red", label="T peak")
plt.xlabel("time from the R-peak (ms)")
plt.ylabel("V1 (uV)")
plt.title(f"V1: an {w['pattern']} complex, every measurement read against the PR level")
plt.grid(True, alpha=0.3)
plt.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
plt.tight_layout()
plt.show()
print(f"In V1 the r wave ({w['amp'][0]:.0f} uV) is small and the S wave ({w['amp'][1]:.0f} uV) deep; "
      f"the ST point stands {st80:.0f} uV above the PR level.")

# %% [markdown]
# ## A terminal deflection that does not turn back (V5)
# In V5 the QRS window ends a little below the PR level and the signal stays there into the ST segment:
# split by the crossings alone, the complex reads Rs, with a small "s" that is the signal settling into
# a slightly low J point rather than a wave. Rule 5 of `ecg_qrs_wave_labels` (terminal_return) keeps a
# last wave only when its peak stands at least the given amplitude (here 50 uV) beyond the J level (the
# mean of the 20 ms after the QRS offset).
#
# What to look for in the figure (V5; left, the whole median beat with the zoom shaded; middle and right,
# the end of the QRS complex): the s piece hardly departs from the J
# level (dotted), so with terminal_return it joins the R wave and the pattern is R.
# %%
x6 = leads["V5"]
pr6 = ecg_reference_level(x6, fs, p["poff"], p["qrson"], kind="mean")
terminal_uv = 50.0  # uV, smallest return of a last wave beyond the J level
w6 = ecg_qrs_wave_labels(x6, fs, p["qrson"], p["qrsoff"], ref=pr6, min_amp=min_amp_uv, small_below=small_uv)
w6t = ecg_qrs_wave_labels(x6, fs, p["qrson"], p["qrsoff"], ref=pr6, min_amp=min_amp_uv, small_below=small_uv,
                          terminal_return=terminal_uv)
print(f"V5 pattern without rule 5: {w6['pattern']} (amplitudes {np.round(w6['amp'], 1)} uV); "
      f"with terminal_return = {terminal_uv:g} uV: {w6t['pattern']}")
j0 = round(p["qrsoff"])
j_level = float(np.mean(x6[j0:j0 + round(0.02 * fs) + 1]))  # uV, the mean of the 20 ms after the QRS offset
zw = np.arange(round(p["r"]) - 10, round(p["qrsoff"]) + 40)
fig, (ax_beat, *axs) = plt.subplots(1, 3, figsize=(16, 4.3), gridspec_kw={"width_ratios": [1.1, 1, 1]})
ax_beat.plot(ms(win), x6[win], "k", lw=1.2)
ax_beat.axhline(pr6, color="0.4", ls="--", lw=1)
ax_beat.axvspan(ms(zw[0]), ms(zw[-1]), color="tab:blue", alpha=0.12, lw=0)
ax_beat.set_title("V5, the median beat (shaded: the zoom)")
ax_beat.set_xlabel("time from the R-peak (ms)")
ax_beat.set_ylabel("V5 (uV)")
ax_beat.grid(True, alpha=0.3)
for ax, ww, ttl in ((axs[0], w6, "crossings only"), (axs[1], w6t, f"terminal_return = {terminal_uv:g} uV")):
    ax.plot(ms(zw), x6[zw], "k", lw=1.2, label="V5 (median beat)")
    ax.axhline(pr6, color="0.4", ls="--", lw=1, label="PR level")
    ax.axhline(j_level, color="tab:purple", ls=":", lw=1.2, label="J level (20 ms after J)")
    ax.axvline(ms(p["qrsoff"]), color="tab:purple", lw=0.8)
    for lab, on, off in zip(case(ww), ww["onset"], ww["offset"]):
        kk = np.arange(max(int(np.ceil(on)), int(zw[0])), int(np.floor(off)) + 1)
        ax.fill_between(ms(kk), pr6, x6[kk], alpha=0.4, label=f"wave {lab}")
    ax.set_ylim(pr6 - 120, pr6 + 250)
    ax.set_title(f"V5, {ttl}: pattern {ww['pattern']}")
    ax.set_xlabel("time from the R-peak (ms)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
plt.show()
print("The amplitude axis of the zooms is clipped to show the end of the R wave and the J point.")

# %% [markdown]
# ## Points, timings and the QT correction
# A point 80 ms after J, the midpoint of the ST segment, the T-wave peak (the largest sample against the
# PR level between T onset and offset), then the QT interval and its heart-rate corrections (ms): Bazett
# (QT / RR^(1/2), RR in s), Fridericia (QT / RR^(1/3)), Framingham (QT + 154 ms (1 - RR), Sagie et al.
# 1992) and Hodges (QT + 1.75 ms/bpm (HR - 60 bpm)).
#
# What to look for in the figure: the QTc that each formula would give for this QT at other RR intervals.
# All four equal the QT at RR = 1000 ms (60 bpm) and agree within a few ms at this beat's RR; at fast
# rates (short RR) Bazett corrects most.
# %%
print(f"J + 80 ms at sample {j80:g}")
print(f"ST midpoint at sample {ecg_wave_point(fs, p['qrsoff'], p['ton'], kind='fraction'):g}")
print(f"T peak at sample {t_pk:g}")
qt = ecg_wave_timing(fs, p["qrson"], p["toff"])
print(f"QT {qt:.1f} ms, PR {ecg_wave_timing(fs, p['pon'], p['qrson']):.1f} ms")
methods = ("bazett", "fridericia", "framingham", "hodges")
for m in methods:
    print(f"QTc {m:10s} {qt_correction(qt, rr_ms, m):6.1f} ms")
rr_grid = np.linspace(500.0, 1400.0, 181)  # ms, 43 to 120 bpm
plt.figure(figsize=(8, 5))
for m in methods:
    plt.plot(rr_grid, [qt_correction(qt, v, m) for v in rr_grid], lw=1.5, label=m.capitalize())
plt.axvline(rr_ms, color="k", ls="--", lw=1, label=f"RR of the beat ({rr_ms:.0f} ms)")
plt.axhline(qt, color="0.5", ls=":", lw=1, label=f"measured QT ({qt:.0f} ms)")
plt.xlabel("RR interval (ms)")
plt.ylabel("QTc (ms)")
plt.title(f"QTc of a QT of {qt:.0f} ms against the RR interval: four formulas")
plt.grid(True, alpha=0.3)
plt.legend(fontsize=9, loc="upper right")
plt.tight_layout()
plt.show()
print("The four curves cross at RR = 1000 ms; Bazett's rises most steeply at short RR intervals.")

# %% [markdown]
# ## Frontal QRS axis
# The net QRS areas of leads I and aVF (each against its PR level) give the frontal axis (degrees, in
# (-180, 180], clockwise positive as in the hexaxial reference system: I at 0, aVF at +90 degrees); leads
# I and II give it too. The normal adult axis lies between -30 and +90 degrees (left axis deviation below
# -30, right axis deviation beyond +90; Surawicz et al. 2009). ecg_axis_angle normalizes, compares and
# averages axis angles.
#
# What to look for in the hexaxial figure: the six limb-lead axes, the normal range (green) and the QRS
# axis of this beat (red arrow).
# %%
net = {ld: ecg_wave_area(leads[ld], fs, p["qrson"], p["qrsoff"],
                         ref=ecg_reference_level(leads[ld], fs, p["poff"], p["qrson"], kind="mean"))
       for ld in ("I", "II", "aVF")}
ax1 = ecg_frontal_axis(net["I"], net["aVF"])
ax2 = ecg_frontal_axis(net["I"], net["II"], lead_b="II")
print(f"net QRS areas (uV ms): I {net['I']:.0f}, II {net['II']:.0f}, aVF {net['aVF']:.0f}")
print(f"QRS axis from I and aVF {ax1:.1f} deg, from I and II {ax2:.1f} deg")
print(f"300 deg normalized: {ecg_axis_angle(300.0):.1f} deg; separation of 350 and 10 deg: "
      f"{ecg_axis_angle(350.0, 10.0, kind='separation'):.1f} deg; circular mean of the two axes: "
      f"{ecg_axis_angle(np.array([ax1, ax2]), kind='circular_mean'):.2f} deg")
lead_deg = {"I": 0, "II": 60, "aVF": 90, "III": 120, "aVR": -150, "aVL": -30}  # deg, hexaxial system
fig = plt.figure(figsize=(6.5, 6.5))
ax = fig.add_subplot(projection="polar")
ax.set_theta_zero_location("E")  # 0 degrees (lead I) to the right
ax.set_theta_direction(-1)  # clockwise positive: aVF (+90) points down
ax.fill_between(np.radians(np.linspace(-30, 90, 61)), 0, 1, color="tab:green", alpha=0.15,
                label="normal axis (-30 to +90 deg)")
for name, d in lead_deg.items():
    ax.plot([np.radians(d), np.radians(d + 180)], [1, 1], color="0.6", lw=0.8)
    ax.text(np.radians(d), 1.1, name, ha="center", va="center", fontsize=10, fontweight="bold")
ax.annotate("", xy=(np.radians(ax1), 0.9), xytext=(0, 0),
            arrowprops={"arrowstyle": "-|>", "color": "tab:red", "lw": 2.5})
ax.plot([], [], color="tab:red", lw=2.5, label=f"QRS axis {ax1:.0f} deg (I and aVF)")
grid_deg = np.arange(0, 360, 30)
ax.set_thetagrids(grid_deg, [f"{d if d <= 180 else d - 360:d}" for d in grid_deg], fontsize=8)
ax.set_rticks([])
ax.set_ylim(0, 1.2)
ax.set_title("Hexaxial reference system and the QRS axis of the median beat", pad=28)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06), fontsize=9, ncol=1)
fig.tight_layout()
plt.show()
print(f"The QRS axis ({ax1:.0f} deg) lies inside the normal range (-30 to +90 deg): no axis deviation.")
