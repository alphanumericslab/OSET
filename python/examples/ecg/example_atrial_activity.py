"""Atrial activity of a 12-lead ECG: QRS-T cancellation, P waves, atrial rhythm and AV conduction.

The P waves are small and partly hidden by the QRS-T complexes. The atrial activity of a 12-lead ECG is
analysed step by step:

1. the beats: R-peaks (`peak_det_likelihood`, refined on all the leads by `peak_det_refine_multilead`),
   beat shapes by correlation (`beat_clustering_correlation`), the median beat of the dominant shape
   (`avg_beat_multilead`), its points (`ecg_delineate_avg_beat`) and those of every beat, matched on the
   median beat (`ecg_beat_points_template`);
2. `qrst_cancel_template`: subtracts from every beat the template of its shape between its QRS onset and
   T offset (average beat subtraction), leaving the atrial activity (the residual) and a mask of the
   cancelled QRS complexes;
3. `atrial_peak_detect`: the atrial peaks of the residual, matched on the P wave of the median beat;
4. `atrial_rhythm_march`: whether the atrial events form a regular rhythm ('marching out' the P waves);
5. `atrial_activity_spectrum`: the dominant frequency and organisation index of the residual (high and
   organised in atrial flutter, spread in atrial fibrillation);
6. `atrial_event_select`: the atrial events kept as P waves (those of a beat, or on the rhythm);
7. `av_conduction_pattern`: the AV conduction (PR intervals, conduction ratio).

Sample indexes are printed 1-based in both languages. The P waves are best seen in lead II (the atrial
depolarisation runs from the right atrium down and to the left, towards lead II), so the figures show lead II.

What to look for: a sinus rhythm, so one P wave per beat, a regular atrial rhythm with the cycle of the
RR intervals, and 1:1 conduction with a constant PR (the ladder diagram). The dominant frequency and the
organisation index are made for atrial fibrillation and flutter: in sinus rhythm they only measure the
harmonics of the heart rate, as a synthetic fibrillation signal shows by contrast. Try the analysis on a
record with an arrhythmia.

References: average beat subtraction and its spatiotemporal refinement, Stridh M, Sornmo L,
"Spatiotemporal QRST cancellation techniques for analysis of atrial fibrillation", IEEE Trans Biomed Eng
2001;48(1):105-111, doi:10.1109/10.900266; the organisation index, Everett TH et al., "Frequency domain
algorithm for quantifying atrial fibrillation organization to increase defibrillation efficacy", IEEE
Trans Biomed Eng 2001;48(9):969-978, doi:10.1109/10.942586.

Python twin of matlab/examples/ecg/example_atrial_activity.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import avg_beat_multilead, beat_clustering_correlation
from oset.ecg.delineation import ecg_beat_points_template, ecg_delineate_avg_beat
from oset.ecg.denoising import ecg_prefilter_diagnostic
from oset.ecg.peak_detection import peak_det_likelihood, peak_det_refine_multilead
from oset.ecg.rhythm import (
    atrial_activity_spectrum,
    atrial_event_select,
    atrial_peak_detect,
    atrial_rhythm_march,
    av_conduction_pattern,
    qrst_cancel_template,
)


def ints(v):
    """Sample indexes printed 1-based, as in MATLAB."""
    return " ".join(str(int(k) + 1) for k in v)


# %% [markdown]
# ## Beats and their points
# ecg_0006 (PTB-XL: 12 leads x 10 s, 500 Hz, in uV) is pre-filtered for the diagnostic band. The median
# beat of the dominant shape (the first cluster: 0 in Python, 1 in MATLAB) spans 500 ms before to 700 ms after the R-peak (the P wave and
# the end of the T wave at a normal heart rate); its global points are found on the 8 independent leads
# (I, II, V1-V6), with the median RR interval bounding the T-wave search.
# %%
rec = load_sample("ecg_0006")
raw = rec["data"]  # uV
fs = rec["fs"]
t = np.arange(raw.shape[1]) / fs
sv_leads = [0, 1, 6, 7, 8, 9, 10, 11]  # leads I, II, V1-V6 (0-based)
x, _ = ecg_prefilter_diagnostic(raw, fs)
r, _ = peak_det_refine_multilead(x, fs, np.asarray(peak_det_likelihood(x, fs)[2], dtype=int))
labels, lags, _ = beat_clustering_correlation(x, fs, r)
pos, normal = r + lags, labels == 0
pre, post = round(0.5 * fs), round(0.7 * fs)  # samples: 500 ms before and 700 ms after the R-peak
use = [p for p in pos[normal] if p - pre >= 0 and p + post < x.shape[1]]
avg, _ = avg_beat_multilead(x, use, pre, post, "median")
center = pre  # the R-peak in the median beat (0-based)
rr_ms = float(np.median(np.diff(r))) * 1000.0 / fs
g = ecg_delineate_avg_beat(avg, fs, center, rr_ms=rr_ms, sv_leads=sv_leads, next_ms=rr_ms)["global"]
pts, _ = ecg_beat_points_template(x, fs, pos, avg, center, g)
print(f"{len(r)} beats ({int(np.sum(normal))} of the dominant shape), median RR {rr_ms:.0f} ms")
print(f"median beat: PR {(g['qrs_onset'] - g['p_onset']) * 1000 / fs:.0f} ms, "
      f"QRS {(g['qrs_offset'] - g['qrs_onset']) * 1000 / fs:.0f} ms, "
      f"QT {(g['t_offset'] - g['qrs_onset']) * 1000 / fs:.0f} ms")


def per_beat(key):
    """One point of every beat (0-based sample, NaN when absent)."""
    return np.array([np.nan if p.get(key) is None else float(p[key]) for p in pts])


qon, qoff, toff, pon = per_beat("qrs_onset"), per_beat("qrs_offset"), per_beat("t_offset"), per_beat("p_onset")

# %% [markdown]
# ## QRS-T cancellation
# Each beat's template (the median beat of its shape, minus the straight line between its end points) is
# subtracted from its QRS onset to its T offset; the next beat's P onset limits the subtraction so that
# the P wave is not cancelled.
#
# What to look for: on two beats of lead II, all on the same amplitude scale, the subtracted template
# (blue) covers the QRS complex and the T wave; the residual (orange) keeps the P waves and the baseline
# between the beats, and runs flat at the baseline level over the QRS-T, except for small leftovers inside
# the masked QRS intervals (grey), which the later steps ignore.
# %%
next_pon = np.r_[pon[1:], np.nan]
res, mask, _ = qrst_cancel_template(x, fs, pos, labels=labels, qrs_onsets=qon, qrs_offsets=qoff, t_offsets=toff,
                                    next_p_onsets=next_pon)
II, V1 = 1, 6  # lead indexes (0-based)
for name, ch in (("II", II), ("V1", V1)):
    print(f"QRS-T cancelled: residual RMS of {name} {np.sqrt(np.mean(res[ch, ~mask] ** 2)):.1f} uV "
          f"(ECG: {np.sqrt(np.mean(x[ch] ** 2)):.1f} uV)")
two = (t >= 0.8) & (t <= 2.9)  # s: two beats
fig, ax = plt.subplots(figsize=(14, 4))
ax.fill_between(t[two], 0, 1, where=mask[two], color="0.88", transform=ax.get_xaxis_transform(),
                label="masked (QRS)")
ax.plot(t[two], x[II, two] / 1000, "k", lw=1.0, label="lead II (pre-filtered)")
ax.plot(t[two], (x[II, two] - res[II, two]) / 1000, "b", lw=1.0, label="subtracted template")
ax.plot(t[two], res[II, two] / 1000, color="tab:orange", lw=1.2, label="residual (atrial activity)")
ax.set_xlim(t[two][0], t[two][-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("lead II (mV)")
ax.set_title("Average beat subtraction on two beats of lead II: the QRS-T goes, the P waves stay")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()
# %% [markdown]
# The P waves (about 1.0 s and 1.95 s) are in the ECG and in the residual alike, and absent from the
# template. The residual is not centred on zero: the template is detrended, so the residual keeps the
# baseline level of the lead (here about -0.05 mV) and its noise.

# %% [markdown]
# ## Atrial peaks and rhythm
# The atrial peaks are searched outside the mask, near the P peaks of the beats, and correlated with the
# P wave of the median beat. The rhythm march uses the default range of atrial cycles (300 to 2000 ms).
#
# What to look for: over the 10 s of the record, one atrial event (onset and peak) in the residual of lead
# II before every QRS complex (grey), evenly spaced.
# %%
tpl = avg[:, g["p_onset"]:g["p_offset"] + 1]
tp = (0, g["p_peak"] - g["p_onset"], g["p_offset"] - g["p_onset"])  # P onset, peak and offset in tpl
ref = per_beat("p_peak")
peaks, info = atrial_peak_detect(res, fs, mask=mask, ref_peaks=ref[np.isfinite(ref)].astype(int), p_template=tpl,
                                 template_points=tp)
onsets = np.asarray(info["onset"], dtype=int)
march = atrial_rhythm_march(onsets, fs, x.shape[1], hidden=mask)
print("atrial event onsets:", ints(onsets))
print(f"regular atrial rhythm: {str(bool(march['accepted'])).lower()}, cycle {march['cycle_ms']:.0f} ms")
peaks = np.asarray(peaks, dtype=int)
fig, ax = plt.subplots(figsize=(14, 3.4))
ax.fill_between(t, 0, 1, where=mask, color="0.88", transform=ax.get_xaxis_transform(), label="masked (QRS)")
ax.plot(t, res[II] / 1000, color="tab:orange", lw=0.8, label="residual of lead II")
ax.plot(t[onsets], res[II, onsets] / 1000, "g>", ms=8, label="atrial event onsets")
ax.plot(t[peaks], res[II, peaks] / 1000, "ro", mfc="none", ms=8, label="atrial peaks")
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("residual, lead II (mV)")
ax.set_title(f"atrial_peak_detect: one atrial event per beat, a regular atrial cycle of {march['cycle_ms']:.0f} ms")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## P waves and AV conduction
# Each atrial event within 20 ms of a beat's P onset is that beat's P wave; `atrial_event_select` keeps
# those and the events on the atrial rhythm, and `av_conduction_pattern` pairs the kept P waves with the
# QRS onsets of the dominant beats.
# %%
match_ms = 20.0  # ms: an event this close to a beat's P onset is its P wave
beat_of = np.full(onsets.size, -1)
for j, p in enumerate(pon):
    k = np.flatnonzero(np.abs(onsets - p) <= round(match_ms / 1000 * fs)) if np.isfinite(p) else []
    if len(k):
        beat_of[k[0]] = j
on_rhythm = np.zeros(onsets.size, dtype=bool)
if march["accepted"]:
    on_rhythm[np.argsort(onsets, kind="stable")] = np.asarray(march["on_grid"], dtype=bool)
keep, reason = atrial_event_select(onsets, np.asarray(info["corr"], dtype=float), beat_of, qon, qoff, toff, fs,
                                   x.shape[1], on_rhythm=on_rhythm, hidden=mask)[:2]
print(f"{int(np.sum(keep))} of {onsets.size} events kept, as: {', '.join(sorted(set(np.asarray(reason)[keep])))}")
q = np.where(np.isfinite(qon), qon, r - round(0.04 * fs))  # QRS onsets (40 ms before R when unknown)
av = av_conduction_pattern(np.sort(onsets[keep]), q, fs, eligible=normal)
print(f"AV conduction: ratio {av['ratio']}, PR {np.nanmin(av['pr_ms']):.0f} to {np.nanmax(av['pr_ms']):.0f} ms")

# %% [markdown]
# ## A ladder diagram of the AV conduction
# A ladder diagram draws the atrial events (A row) and the ventricular events (V row) on one time axis,
# with a line from each P wave to the QRS complex it conducts; the slope of the line is the PR interval.
#
# What to look for: one P wave per QRS, parallel lines (a constant PR of about 140 ms) and no P wave left
# without a line: a 1:1 conduction. In a 2:1 block every second P wave would have no line; in a
# Wenckebach block the lines would lean more and more until one P wave is left alone.
# %%
pk = np.sort(onsets[keep])
pob = np.asarray(av["p_of_beat"], dtype=float)
fig, ax = plt.subplots(figsize=(14, 2.6))
ax.plot(pk / fs, np.ones(pk.size), "g|", ms=20, mew=3, label="P-wave onsets (A)")
ax.plot(q / fs, np.zeros(q.size), "b|", ms=20, mew=3, label="QRS onsets (V)")
for i in np.flatnonzero(np.isfinite(pob)):
    p_on = pk[int(pob[i])]
    ax.plot([p_on / fs, q[i] / fs], [1, 0], "k-", lw=1.2)
    ax.text((p_on + q[i]) / 2 / fs + 0.04, 0.5, f"{av['pr_ms'][i]:.0f}", fontsize=8)
ax.set_yticks([0, 1])
ax.set_yticklabels(["V", "A"])
ax.set_ylim(-0.4, 1.4)
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_title("Ladder diagram (PR in ms): every P wave conducted at a constant PR, a 1:1 AV conduction")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The spectrum of the atrial activity
# `atrial_activity_spectrum` fills the masked samples by linear interpolation, removes a straight line,
# applies a Hann window and takes the power spectrum; the dominant frequency (DF) is its largest peak in
# 3-12 Hz and the organisation index (OI) the share of the 3-12 Hz power within 0.5 Hz of the DF and of
# its harmonics. In atrial fibrillation the residual holds fibrillatory waves at 4-9 Hz, and a high OI
# means an organised fibrillation (or a flutter). For contrast, a synthetic fibrillatory wave, 100 uV at
# about 6 Hz with a slowly drifting frequency (6 +/- 0.5 Hz, changing over 10 s), is added to the residual
# of lead II.
#
# What to look for: the sinus residual (orange) has no peak of its own in 3-12 Hz, only the harmonics of the
# heart rate (dotted lines), so its DF falls on one of them and means nothing; with the fibrillatory wave
# (purple) the DF moves to about 6 Hz, the atrial rate of the fibrillation.
# %%
df, oi, _ = atrial_activity_spectrum(res, fs, mask=mask, original=x)
f_af_hz, f_dev_hz, f_mod_hz, a_af_uv = 6.0, 0.5, 0.1, 100.0  # synthetic fibrillatory wave: Hz, Hz, Hz, uV
f_inst = f_af_hz + f_dev_hz * np.sin(2 * np.pi * f_mod_hz * t)  # Hz: instantaneous frequency
af = res[II] + a_af_uv * np.sin(2 * np.pi * np.cumsum(f_inst) / fs)
df_af, oi_af, _ = atrial_activity_spectrum(af, fs, mask=mask)
hr_hz = 1000.0 / rr_ms
print(f"heart rate {hr_hz:.2f} Hz")
for name, d_, o_ in (("II", df[II], oi[II]), ("V1", df[V1], oi[V1]), ("II + fibrillatory wave", df_af[0], oi_af[0])):
    print(f"{name}: dominant frequency {d_:.2f} Hz ({d_ / hr_hz:.1f} x the heart rate), organisation index {o_:.2f}")


def power_spectrum(y):
    """Power spectrum as in atrial_activity_spectrum: mask filled, line removed, Hann window, zero padding."""
    y = np.array(y, dtype=float)
    idx = np.arange(y.size)
    y[mask] = np.interp(idx[mask], idx[~mask], y[~mask])
    y = y - np.polyval(np.polyfit(idx, y, 1), idx)
    nfft = int(2 ** np.ceil(np.log2(max(y.size, fs / 0.05))))  # 0.05 Hz bins, the default nfft_hz
    return np.fft.rfftfreq(nfft, 1.0 / fs), np.abs(np.fft.rfft(y * np.hanning(y.size), nfft)) ** 2


fig, ax = plt.subplots(figsize=(10, 4))
ax.axvspan(3, 12, color="0.93", label="analysis band (3-12 Hz)")
for k in range(1, 15):
    ax.axvline(k * hr_hz, color="0.5", ls=":", lw=0.8, label="heart-rate harmonics" if k == 1 else None)
for y, col, name, d_ in ((res[II], "tab:orange", "sinus residual, lead II", df[II]),
                         (af, "tab:purple", "with a synthetic fibrillatory wave", df_af[0])):
    f, P = power_spectrum(y)
    band = (f >= 3) & (f <= 12)
    ax.plot(f, P / P[band].max(), color=col, lw=1.0, label=name)
    ax.plot(d_, 1.0, "v", color=col, ms=9, label=f"DF {d_:.2f} Hz")
ax.set_xlim(0, 15)
ax.set_ylim(0, 1.3)
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("power (normalised to the band maximum)")
ax.set_title("The dominant frequency: a heart-rate harmonic in sinus rhythm, the atrial rate in fibrillation")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()
# %% [markdown]
# The power below 3 Hz (P waves at the heart rate and the baseline) is left out of the band. In sinus
# rhythm the DF (here the 4th harmonic in lead II, the 3rd in V1) and the OI depend on the noise and on
# which harmonic happens to be largest: they describe fibrillatory or flutter waves, not discrete P waves,
# whose analysis is the time-domain one above (atrial events, rhythm march, ladder diagram). The OI of the
# sinus residual of V1 (0.50) is as high as that of the synthetic fibrillation (0.49): an OI alone does not
# tell sinus rhythm from fibrillation.
