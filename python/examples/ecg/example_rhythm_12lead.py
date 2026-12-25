"""The 12-lead ECG analysis chain: delineation, pacing, signal quality, atrial activity, beat classes and rhythm.

Six functions analyse a 12-lead ECG from the raw record to a rhythm statement, each taking the outputs
of the previous ones:

* `ecg_delineate_12lead`: pre-filter, R-peaks, beat shapes, the average beat, its points (P, QRS, T
  onsets, peaks and offsets) and those of every beat;
* `pacing_analysis_12lead`: pacemaker spikes and paced rhythms;
* `sqi_ecg_12lead`: the signal quality of every lead (flat segments, artefacts, baseline wander, SNR);
* `atrial_activity_12lead`: the atrial activity (discrete P waves, flutter or fibrillation waves) and
  the P waves of the record;
* `beat_classify_12lead`: the class of every beat (dominant, premature, escape, ...);
* `rhythm_analysis_12lead`: the rhythm (sinus, sinus arrhythmia, atrial fibrillation, ...), the AV
  conduction and the regularity of the RR intervals.

The chain is run on a normal record, then on a simulated sinus arrhythmia made from the same record: the
TP segment of every beat (the quiet stretch between the end of the T wave and the next P wave) is
stretched or compressed, so that the RR intervals rise and fall slowly as with breathing, while every
beat keeps its own P wave, PR interval and QRS-T shape.

What to look for: a sinus rhythm with 1:1 AV conduction and regular RR intervals on the normal record;
on the simulated record, RR intervals that vary by more than 160 ms (irregular by the RR-range rule) but
with a P wave before every QRS at a constant PR, which is a sinus arrhythmia, not atrial fibrillation.
Try a larger or a faster modulation.

Python twin of matlab/examples/ecg/example_rhythm_12lead.m.
"""
import sys
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import beat_classify_12lead
from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.pacing import pacing_analysis_12lead
from oset.ecg.rhythm import atrial_activity_12lead, rhythm_analysis_12lead
from oset.sqi import sqi_ecg_12lead

LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")


def analyse(ecg, fs):
    """The 12-lead chain: delineation, pacing, quality, atrial activity, beat classes and rhythm."""
    d = ecg_delineate_12lead(ecg, fs, LEADS)
    pacing = pacing_analysis_12lead(ecg, fs, d, LEADS)
    quality = sqi_ecg_12lead(ecg, fs, d, LEADS, pacing=pacing)
    atrial = atrial_activity_12lead(d, fs, pacing=pacing)
    beats = beat_classify_12lead(ecg, fs, d, LEADS, atrial=atrial, pacing=pacing, quality=quality)
    rhythm = rhythm_analysis_12lead(d, fs, atrial=atrial, beats=beats)
    return d, pacing, quality, atrial, beats, rhythm


def flag(v):
    """A flag as text."""
    return str(v).lower() if isinstance(v, (bool, np.bool_)) else str(v)


# %% [markdown]
# ## The normal record
# ecg_0006 (PTB-XL: 12 leads x 10 s, 500 Hz, in uV: 1000 ADC units per mV, zero 0). The intervals are
# those of the global points of the average beat (in samples, converted to ms); the SNR is the
# ensemble signal quality index of each lead (dB): the power of the average dominant beat against the
# power of the beat-to-beat residual.
# %%
rec = load_sample("ecg_0006")
ecg = rec["data"]  # uV
fs = rec["fs"]
ms = 1000.0 / fs  # ms per sample
d, pacing, quality, atrial, beats, rhythm = analyse(ecg, fs)
g = d["global_points"]
print(f"{len(d['r_peaks'])} beats; PR {(g['QRSon'] - g['Pon']) * ms:.0f} ms, QRS {(g['QRSoff'] - g['QRSon']) * ms:.0f} ms,"
      f" QT {(g['Toff'] - g['QRSon']) * ms:.0f} ms")
print(f"paced rhythm: {flag(pacing['RV_paced_rhythm'])}; technical problem: {quality['technical_problem']}")
print("SNR per lead (dB):", " ".join(f"{v:.1f}" for v in quality["signal_quality_index"]))
print(f"atrial activity: {atrial['atrial_activity']}, P waves {atrial['P_waves']}, "
      f"organised: {flag(atrial['organized_atrial_activity'])}")
print("beat classes:", ", ".join(f"{k} {n}" for k, n in sorted(Counter(beats["beat_class"]).items())))
for k in ("rhythm", "av_conduction", "AV_conduction_ratio", "RR_regular", "RR_irregular", "PVC_morphology"):
    print(f"  {k:20s} {flag(rhythm[k])}")

# %% [markdown]
# ## Signal quality per lead
# What to look for: the precordial leads V1-V5 have the highest SNR (17-20 dB) and lead III the lowest.
# The noise is about the same in all the leads, so the SNR roughly follows the size of the beat: lead III
# and aVF have the smallest beats of this record, so the same noise weighs more against them. No
# lead is low enough to count as a technical problem (`technical_problem` is "none").
# %%
sqi = np.asarray(quality["signal_quality_index"], dtype=float)
ptp = np.ptp(d["ecg_filtered"], axis=1) / 1000  # mV: peak-to-peak amplitude of each filtered lead
worst = int(np.argmin(sqi))
fig, ax = plt.subplots(figsize=(10, 3.8))
ax.bar(np.arange(12), sqi, color=["tab:red" if k == worst else "tab:blue" for k in range(12)])
for k in range(12):
    ax.text(k, sqi[k] + 0.4, f"{ptp[k]:.2f} mV", ha="center", fontsize=8)
ax.set_xticks(np.arange(12))
ax.set_xticklabels(LEADS)
ax.set_ylim(0, 1.15 * sqi.max())
ax.set_xlabel("lead")
ax.set_ylabel("signal quality index (dB)")
ax.set_title(f"SNR of every lead (labels: peak-to-peak amplitude); lead {LEADS[worst]} is the noisiest")
ax.grid(True, axis="y")
plt.tight_layout()
plt.show()
# %% [markdown]
# The SNR roughly ranks the leads as their amplitudes do (labels above the bars): lead III, at 0.46 mV
# peak-to-peak, scores 4.1 dB, against 20 dB for V2 at almost 2 mV. The ranking is not exact (aVF is
# smaller than lead III but scores higher) because the noise of the leads is not exactly the same.

# %% [markdown]
# ## A simulated sinus arrhythmia
# In respiratory sinus arrhythmia, the sinus node itself speeds up and slows down with breathing: every
# beat is still a sinus beat (a normal P wave, then the QRS at the usual PR), only the time between the
# beats changes, mostly in the TP segment. The simulation does just that: the TP segment of every beat,
# from 400 ms after its R-peak (after the T wave, which ends about 360 ms after the R-peak in this
# record) to 250 ms before the next R-peak (before the P wave, which starts about 180 ms before it), is
# resampled by linear interpolation to its length plus 0.15 sin(2 pi k / 5) s at beat k: one slow
# "breath" every 5 beats, with RR intervals that swing by about +/-150 ms.
# %%
r = d["r_peaks"]
tp_start, tp_end = round(0.40 * fs), round(0.25 * fs)  # samples after the R-peak, before the next R-peak
modulation_s, period_beats = 0.15, 5.0  # s, beats: amplitude and period of the TP-length modulation
pieces = [ecg[:, :r[0] + tp_start]]
for k in range(len(r) - 1):
    a, b = r[k] + tp_start, r[k + 1] - tp_end  # the TP segment of beat k
    n_new = (b - a) + round(modulation_s * np.sin(2 * np.pi * (k + 1) / period_beats) * fs)
    xi = np.linspace(0, b - a - 1, n_new)  # resampled positions within the segment
    pieces.append(np.vstack([np.interp(xi, np.arange(b - a), lead) for lead in ecg[:, a:b]]))
    nxt = r[k + 1] + tp_start if k + 2 < len(r) else ecg.shape[1]
    pieces.append(ecg[:, b:nxt])  # P wave, QRS and T wave of the next beat, unchanged
ecg_sa = np.hstack(pieces)
dc, pc, qc, ac, bc, rc = analyse(ecg_sa, fs)
print("RR (ms):", " ".join(f"{v:.0f}" for v in np.diff(dc["r_peaks"]) * ms))
print(f"atrial activity: {ac['atrial_activity']}, {len(ac['p_waves'])} P waves for {len(dc['r_peaks'])} beats")
for k in ("rhythm", "av_conduction", "AV_conduction_ratio", "RR_regular", "RR_irregular", "RR_clustered"):
    print(f"  {k:20s} {flag(rc[k])}")

# %% [markdown]
# What to look for: in the normal record (top), the beats are evenly spaced; in the simulated record
# (bottom), the gaps between the T waves and the next P waves grow and shrink, and every QRS still has its
# P wave (green) just before it: the beats are farther apart from 0 to 2.3 s and from 5 to 7 s than from
# 2.3 to 4 s and from 7 to 8.7 s.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharey=True)
for a, dd, at, name in ((ax[0], d, atrial, "normal record: evenly spaced beats"),
                        (ax[1], dc, ac, "simulated sinus arrhythmia: the TP segments stretch and shrink")):
    lead = dd["ecg_filtered"][LEADS.index("II")] / 1000  # mV
    tt = np.arange(lead.size) / fs
    a.plot(tt, lead, "k", lw=0.7, label="lead II (filtered)")
    a.plot(tt[dd["r_peaks"]], np.full(len(dd["r_peaks"]), 0.55), "bv", ms=8, label="R-peaks")
    a.plot(tt[at["p_waves"]], lead[at["p_waves"]], "go", ms=7, label="P-wave onsets")
    a.set_xlim(0, 10)  # s: both records last 10 s (the TP changes add up to about zero)
    a.set_ylim(-0.3, 0.7)  # mV: the span of lead II, with the R-peak marks above it
    a.set_ylabel("lead II (mV)")
    a.set_title(f"Lead II, {name}")
    a.grid(True)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax[1].set_xlabel("time (s)")
plt.tight_layout()
plt.show()
# %% [markdown]
# Each beat of the simulated record is a beat of the normal record, P wave included; only the quiet
# baseline between beats was resampled.

# %% [markdown]
# ## The RR tachogram of both records
# What to look for: the RR intervals of the normal record stay within about 50 ms, those of the simulated
# record follow the slow 5-beat modulation over a range of more than 300 ms, above the 160 ms (or 10 %)
# variation that defines a sinus arrhythmia (the default `sinus_arrhythmia_pp_ms` and
# `sinus_arrhythmia_pp_pct` of `rhythm_analysis_12lead`, measured on the PP intervals).
# %%
fig, ax = plt.subplots(figsize=(10, 3.8))
for dd, name, mk in ((d, "normal record", "o-"), (dc, "simulated sinus arrhythmia", "s-")):
    rp = np.asarray(dd["r_peaks"])
    ax.plot(rp[1:] / fs, np.diff(rp) * ms, mk, label=name)
ax.set_xlabel("time of the beat that ends the interval (s)")
ax.set_ylabel("RR interval (ms)")
ax.set_title("RR tachogram: a slow, smooth swing of the RR intervals in the simulated record")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()
# %% [markdown]
# The RR range of the simulated record is above the 120 ms limit of a regular ventricular rhythm, so
# `RR_irregular` is true; what makes the rhythm a sinus arrhythmia rather than atrial fibrillation is the
# atrial activity: one discrete P wave per beat, a 1:1 AV conduction and a PP range above 160 ms.
