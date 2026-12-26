"""Heart rate, RR interval smoothing, heart rate fragmentation and variability.

From the R-peaks of an ECG to its heart rate:

* `peak_det_likelihood_long_recs`: the R-peaks, by the likelihood-based detector of OSET run segment by
  segment (the recommended detector; the segments let its thresholds follow a long record);
* `hr_calculation`: the average heart rate of a segment, from R-peaks it detects itself (on the ECG or
  its power envelope), averaged by the mean, median or trimmed mean of the RR intervals;
* `hr_from_peaks`: the same average from an R-peak impulse train found beforehand;
* `hr_smoother` and `hr_smoother_conditional`: replace the outliers of a beat-to-beat heart rate series
  (missed or false R-peaks) by a median; `hr_smoother` compares every beat with one global level (the
  median of the whole series), `hr_smoother_conditional` with the median of its neighboring beats;
* `hrf` (and its alias `heart_rate_fragmentation`): the heart rate fragmentation indexes of Costa et
  al., which measure how often the heart rate changes direction from beat to beat: PIP (percentage of
  inflection points), IALS (inverse of the average length of the acceleration/deceleration segments),
  PSS (percentage of short segments) and PAS (percentage of alternating segments);
* `hrv` (and its alias `heart_rate_variability`): the heart rate variability (HRV) measures, here SDNN and
  RMSSD, which measure how much the intervals change.

What to look for: the averages agree within about 1 bpm on a clean record; on a steady heart rate both
smoothers remove the spikes added to the series, but when the heart rate changes (exercise) only the
conditional smoother leaves the genuine beats alone; the fragmentation indexes rise from a smooth to an
alternating NN series; and one premature beat multiplies RMSSD by three. Try a larger outlier threshold,
or the fragmentation of another record.

Reference: M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate fragmentation: a new approach to
the analysis of cardiac interbeat interval dynamics," Front. Physiol., 8:255, 2017,
doi:10.3389/fphys.2017.00255.

Python twin of matlab/examples/ecg/example_heart_rate.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.features import heart_rate_fragmentation, heart_rate_variability, hrf, hrv
from oset.ecg.peak_detection import peak_det_likelihood_long_recs
from oset.ecg.rhythm import hr_calculation, hr_from_peaks, hr_smoother, hr_smoother_conditional
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data and R-peaks
# The first 120 s of lead 1 of ecg_0005 (QT database, 250 Hz, mV), with the baseline wander removed by
# a zero-phase low-pass filter (cut-off 0.5 Hz, below the heart rate). The R-peaks are detected by
# `peak_det_likelihood_long_recs` in 10-s segments, each padded with 1 s of the neighboring samples;
# the consensus peaks (the third output) are the recommended ones.
#
# The figure shows 6 s of the ECG with the detected R-peaks. What to look for: one mark on every R wave,
# including a premature beat that comes 0.40 s after the previous beat (instead of about 0.74 s) and is
# followed by a longer, compensatory pause (1.08 s).
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # Hz
duration = 120.0  # s: about 160 beats
x = rec["data"][0, :round(duration * fs)]  # mV
x = x - lp_filter_zero_phase(x, 0.5 / fs)
t = np.arange(len(x)) / fs  # s
seg_len, pad_len = 10.0, 1.0  # s: detection segments and their padding
r_peaks = np.asarray(peak_det_likelihood_long_recs(x, fs, seg_len, pad_len)[2], dtype=int)
rr = np.diff(r_peaks) / fs  # s
k_pb = int(np.argmin(rr)) + 1  # the premature beat: the end of the shortest RR interval
print(f"{len(r_peaks)} R-peaks, RR from {rr.min():.3f} to {rr.max():.3f} s; "
      f"premature beat at {t[r_peaks[k_pb]]:.2f} s")

win = (26.0, 32.0)  # s: the window shown, around the premature beat
in_win = (t >= win[0]) & (t <= win[1])
fig, ax = plt.subplots(figsize=(14, 3.5))
ax.plot(t, x, "k", lw=0.8, label="ECG (lead 1)")
ax.plot(t[r_peaks], x[r_peaks], "ro", mfc="none", ms=8, label="R-peaks\n(peak_det_likelihood_long_recs)")
y_lab = 1.08 * np.max(x[in_win])
for k in np.flatnonzero((t[r_peaks[:-1]] >= win[0]) & (t[r_peaks[1:]] <= win[1])):
    ax.text((t[r_peaks[k]] + t[r_peaks[k + 1]]) / 2, y_lab, f"{rr[k]:.2f} s", ha="center", fontsize=9)
ax.set_xlim(*win)
ax.set_ylim(np.min(x[in_win]) - 0.1, 1.25 * np.max(x[in_win]))
ax.set_xlabel("time (s)")
ax.set_ylabel("ECG (mV)")
ax.set_title("Every beat is detected, including a premature beat (RR 0.40 s) and its compensatory pause")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# The labels are the RR intervals (s) between successive R-peaks.
#
# ## Average heart rate of the segment
# `hr_calculation` with an expected heart rate of 1.2 Hz (72 bpm; the local search finds one beat per
# window of about one expected beat period), three R-peak searches and averages; the power envelopes
# are smoothed over 60 samples (240 ms, a little more than a QRS width). `hr_from_peaks` averages the
# RR intervals of a given impulse train: here that of the R-peaks above, by the median and by the mean
# without the 2 shortest and the 2 longest intervals (which drops the premature beat and its pause).
# %%
f_hr = 1.2  # Hz: expected heart rate
params = {"wlen": 60}  # samples: power envelope smoothing
for method, avg in (("LOCAL-PEAKS", "mean"), ("LOCAL-PEAKS-REFINED", "median"), ("POWER-ENVELOPE", "median")):
    hr, peaks, hr_std = hr_calculation(x, f_hr, fs, method, avg, params)
    print(f"{method:20s} {avg:6s}: HR {hr:5.1f} bpm, RR standard deviation {hr_std / fs * 1000:5.1f} ms, "
          f"{int(np.sum(peaks))} beats")
train = np.zeros(len(x))
train[r_peaks] = 1  # R-peak impulse train
trim = 2  # intervals removed at each end before the trimmed mean
print(f"hr_from_peaks: median {hr_from_peaks(train, fs, 0, 'median'):.1f} bpm, "
      f"trimmed mean {hr_from_peaks(train, fs, trim, 'trmean'):.1f} bpm")

# %% [markdown]
# ## Outliers of a steady beat-to-beat heart rate
# Three beats of the beat-to-beat heart rate (60 / RR, bpm) are replaced by 150, 30 and 140 bpm, as
# missed or false R-peaks would do. Samples that deviate by 25 bpm or more (from the median of the
# series for `hr_smoother`, from the median of the +/-3 neighboring beats for
# `hr_smoother_conditional`) are replaced by the median of the +/-3 neighboring beats.
#
# The figure shows the first 45 beats. What to look for: the three spikes (red circles) are brought back
# to the surrounding rate, and on this steady rhythm the two smoothers give the same output. The
# premature beat (beat 39, 148 bpm) and its compensatory pause (beat 40, 56 bpm) are genuine: the
# premature beat is also replaced by both smoothers (it deviates by more than 60 bpm), the pause is kept
# (less than 25 bpm below the median). Whether a premature beat should be removed depends on the
# analysis (heart rate variability is computed on sinus beats only).
# %%
hr_beats = 60 / rr  # bpm, one value per RR interval
hr_noisy = hr_beats.copy()
spikes = [5, 12, 20]  # beats corrupted (0-based; 6, 13 and 21 in MATLAB)
hr_noisy[spikes] = [150, 30, 140]
excluded = 25  # bpm: deviation of an outlier
half_window = 3  # beats: half-length of the median window
y1 = hr_smoother(hr_noisy, excluded, half_window)
y2 = hr_smoother_conditional(hr_noisy, excluded, half_window)
print("corrupted beats, noisy / hr_smoother / hr_smoother_conditional / original (bpm):")
for k in spikes:
    print(f"  beat {k + 1:2d}: {hr_noisy[k]:6.1f} {y1[k]:6.1f} {y2[k]:6.1f} {hr_beats[k]:6.1f}")
n_show = 45  # beats shown
beat_no = np.arange(1, n_show + 1)  # beat numbers (1-based, as printed)
plt.figure(figsize=(14, 4.5))
plt.plot(beat_no, hr_noisy[:n_show], "o-", color="0.7", label="heart rate with outliers")
plt.plot(np.array(spikes) + 1, hr_noisy[spikes], "ro", ms=10, mfc="none", label="corrupted beats")
plt.plot(beat_no, y1[:n_show], lw=2, label="hr_smoother")
plt.plot(beat_no, y2[:n_show], "--", lw=2, label="hr_smoother_conditional")
plt.xlabel("beat number")
plt.ylabel("heart rate (bpm)")
plt.title("On a steady heart rate both smoothers remove the spikes and give the same output (ecg_0005)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# Gray: the series with the three corrupted beats; blue and orange (dashed): the two smoothers, on top
# of each other.
#
# ## Outliers of a changing heart rate: global or local reference
# A synthetic beat-to-beat heart rate of 240 beats: 70 bpm at rest, a ramp to 140 bpm (beats 61 to 121),
# a plateau at 140 bpm (exercise) and a recovery to 100 bpm, with a respiratory modulation of +/-3 bpm
# (period 4.3 beats). Two outliers are added: a false R-peak at rest (beat 31, the rate doubled) and a
# missed R-peak during exercise (beat 151, the rate halved). The thresholds are those used above.
#
# The figure: (top) the series and the two smoothers; (bottom) the error of each smoother, its output
# minus the genuine series (without the outliers). What to look for: the median of the whole series
# is about 114 bpm, so `hr_smoother` rewrites more than 100 genuine beats at rest and during exercise
# (each is 25 bpm or more from that median), erasing their respiratory modulation, while the false beat
# at rest (139 bpm, less than 25 bpm from the median) is missed and stays in the series. The local
# median of `hr_smoother_conditional` follows the trend: it changes only the two outliers.
# %%
n_beats = 240
beats = np.arange(n_beats)  # 0-based beat index
hr_genuine = np.interp(beats, [0, 60, 120, 180, n_beats - 1], [70, 70, 140, 140, 100])  # bpm: rest, ramp,
hr_genuine = hr_genuine + 3 * np.sin(2 * np.pi * beats / 4.3)  # exercise, recovery; respiration +/-3 bpm
hr_ramp = hr_genuine.copy()
false_beat, missed_beat = 30, 150  # 0-based (31 and 151 in MATLAB)
hr_ramp[false_beat] = 2 * hr_genuine[false_beat]  # a false R-peak halves the RR interval
hr_ramp[missed_beat] = hr_genuine[missed_beat] / 2  # a missed R-peak doubles it
z1 = hr_smoother(hr_ramp, excluded, half_window)
z2 = hr_smoother_conditional(hr_ramp, excluded, half_window)
ch1 = np.flatnonzero(z1 != hr_ramp)
ch2 = np.flatnonzero(z2 != hr_ramp)
print(f"median of the series {np.median(hr_ramp):.1f} bpm")
print(f"hr_smoother changes {len(ch1)} beats, largest error {np.max(np.abs(z1 - hr_genuine)):.1f} bpm")
print(f"hr_smoother_conditional changes {len(ch2)} beats (numbers {', '.join(str(k + 1) for k in ch2)}), "
      f"largest error {np.max(np.abs(z2 - hr_genuine)):.1f} bpm")
fig, ax = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True, gridspec_kw={"height_ratios": [1.6, 1]})
ax[0].plot(beats + 1, hr_ramp, "o-", color="0.7", ms=3, label="heart rate with two outliers")
ax[0].plot([false_beat + 1, missed_beat + 1], hr_ramp[[false_beat, missed_beat]], "ro", ms=10, mfc="none",
           label="false / missed R-peak")
ax[0].plot(beats + 1, z1, lw=1.5, label="hr_smoother")
ax[0].plot(beats + 1, z2, "--", lw=1.5, label="hr_smoother_conditional")
ax[0].axhline(np.median(hr_ramp), color="k", ls=":", lw=1, label="median of the series")
ax[0].set_ylabel("heart rate (bpm)")
ax[0].set_title("When the heart rate changes, a global reference rewrites genuine beats and misses an outlier")
ax[1].plot(beats + 1, z1 - hr_genuine, lw=1.2, label=f"hr_smoother ({len(ch1)} beats changed)")
ax[1].plot(beats + 1, z2 - hr_genuine, "--", lw=1.5, label=f"hr_smoother_conditional ({len(ch2)} beats changed)")
ax[1].set_ylabel("output - genuine (bpm)")
ax[1].set_xlabel("beat number")
for a in ax:
    a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
    a.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# The spike of the bottom panel (about 70 bpm at beat 31) is the false beat left in place by
# `hr_smoother`; its small errors elsewhere are the respiratory modulation replaced by local medians.
# The errors of `hr_smoother_conditional` at beats 31 and 151 are those of the local median that
# replaces the outliers (a few bpm).
#
# ## Heart rate fragmentation
# `hrf` takes the beat times in s, here the R-peaks above (all taken as sinus beats, there are no beat
# annotations), excludes the NN intervals outside (0.3 s, 1.5 s) as outliers (the bounds of Costa et
# al.) and rounds the times to the sampling period 1/fs. An inflection point is a beat at which the NN
# increments change sign (or start or stop changing). `heart_rate_fragmentation` is an alias of `hrf`
# with the same arguments and outputs.
# %%
beat_times = r_peaks / fs  # s
nn_min, nn_max = 0.3, 1.5  # s: NN interval bounds
pip, ials, pss, pas, info = hrf(beat_times, None, nn_min, nn_max, 1 / fs)
print(f"PIP {pip:.1f} %, IALS {ials:.3f}, PSS {pss:.1f} %, PAS {pas:.1f} %")
print(f"{info['n_ip']} inflection points over {info['n_beats_analysed']} analyzed beats")
pip2 = heart_rate_fragmentation(beat_times, None, nn_min, nn_max, 1 / fs)[0]
print(f"heart_rate_fragmentation gives the same PIP: {str(pip2 == pip).lower()}")

# %% [markdown]
# ## What the fragmentation indexes measure
# Two NN series give the indexes a reference: a synthetic respiratory sinus arrhythmia (the median NN
# interval of the record plus a sinusoid of +/-40 ms and period 8 beats, the smooth autonomic modulation
# of a healthy heart), whose heart rate changes direction only twice per breath, and an alternating
# series (the record's NN intervals plus and minus 20 ms on alternate beats), which changes direction at
# every beat. The series are turned into beat times (cumulative sums, from the first R-peak) and given
# to `hrf` with the same bounds.
#
# The figure shows the first 60 NN intervals of each series, with its inflection points (red circles).
# What to look for: the inflection points become denser and PIP rises from the respiratory modulation
# (one inflection point every 4 beats, PIP 25 %) to the recorded series to the alternating series, and
# only the alternating series has a large PAS (runs of beat-to-beat alternation).
# %%
nn = rr  # s, NN intervals of the record
nn_rsa = np.median(nn) + 0.040 * np.sin(2 * np.pi * np.arange(len(nn)) / 8)  # s: +/-40 ms, 8 beats
nn_alt = nn + 0.020 * (-1.0) ** np.arange(len(nn))  # +/-20 ms on alternate beats
series = (("respiratory sinus arrhythmia (synthetic)", nn_rsa), ("recorded NN intervals", nn),
          ("alternating (+/-20 ms on alternate beats)", nn_alt))
n_nn_show = 60  # NN intervals shown
fig, ax = plt.subplots(3, 1, figsize=(14, 8), sharex=True)
for a, (name, v) in zip(ax, series):
    times = beat_times[0] + np.concatenate([[0], np.cumsum(v)])  # s
    p, _, _, q, inf = hrf(times, None, nn_min, nn_max, 1 / fs)
    ip = np.asarray(inf["ip_index"], dtype=int)  # beats (0-based); beat i ends NN interval i (1-based)
    ip = ip[ip <= n_nn_show]
    print(f"{name:42s}: PIP {p:5.1f} %, PAS {q:5.1f} %")
    a.plot(np.arange(1, n_nn_show + 1), 1000 * v[:n_nn_show], "o-", color="0.4", ms=3, label="NN interval")
    a.plot(ip, 1000 * v[ip - 1], "ro", ms=7, mfc="none", label="inflection point")
    a.set_title(f"{name}: PIP {p:.0f} %, PAS {q:.0f} %")
    a.set_ylabel("NN (ms)")
    a.grid(True)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax[-1].set_xlabel("NN interval number")
fig.suptitle("The more often the heart rate changes direction, the higher the fragmentation (PIP, PAS)")
plt.tight_layout()
plt.show()

# %% [markdown]
# The deep dip and peak of the recorded and alternating series (NN intervals 39 and 40) are the premature
# beat and its compensatory pause; with beat annotations they would be excluded through is_sinus, with
# the segments around them.
#
# ## Heart rate variability
# Heart rate variability (HRV) tells how much the intervals change, the fragmentation how often they change
# direction. `hrv` (and its alias `heart_rate_variability`) computes the HRV measures from the same beat times: here
# SDNN, the standard deviation of the NN intervals (ms), and RMSSD, the root mean square of the differences between
# successive intervals (ms). HRV is defined on the intervals between sinus beats, so the premature beat is given to
# `hrv` as a non-sinus beat (`is_sinus`), which excludes the interval before it and the one after it.
#
# The figure shows the difference between each interval and the one before it. What to look for: the three
# differences that involve the premature beat (in red) are 340 to 670 ms, against 4 ms for the median of the others.
# RMSSD is computed from the squares of the differences, so these three alone multiply it by three, from 23.2 to
# 70.5 ms; SDNN increases from 24.1 to 44.9 ms. The smaller irregularities around intervals 14 and 17 (up to 144 ms)
# are kept: they are not flagged here, and they show that RMSSD must always be read with a plot of the intervals.
# %%
is_sinus = np.ones(len(r_peaks), dtype=bool)
is_sinus[k_pb] = False  # the premature beat
all_beats, _ = hrv(beat_times, None, nn_min, nn_max, 1 / fs)
sinus, hrv_info = hrv(beat_times, is_sinus, nn_min, nn_max, 1 / fs)
print(f"all the beats          : SDNN {all_beats['sdnn']:.1f} ms, RMSSD {all_beats['rmssd']:.1f} ms")
print(f"premature beat excluded: SDNN {sinus['sdnn']:.1f} ms, RMSSD {sinus['rmssd']:.1f} ms")
alias = heart_rate_variability(beat_times, is_sinus, nn_min, nn_max, 1 / fs)[0]
print(f"heart_rate_variability gives the same RMSSD: {str(alias['rmssd'] == sinus['rmssd']).lower()}")

step = 1000 * np.diff(rr)  # ms: difference between each interval and the one before it
kept = hrv_info["pair_valid"]  # the differences between two accepted intervals
number = np.arange(2, len(rr) + 1)  # number of the interval that ends each difference
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(number[kept], step[kept], "o", color="0.4", ms=4, label="between sinus intervals")
ax.plot(number[~kept], step[~kept], "ro", ms=8, label="with the premature beat")
ax.vlines(number, 0, step, color="0.7", lw=0.8)
ax.set_xlabel("NN interval number")
ax.set_ylabel("successive difference (ms)")
ax.set_title(f"One premature beat raises RMSSD from {sinus['rmssd']:.0f} to {all_beats['rmssd']:.0f} ms")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# The measures of the frequency domain, the Poincaré plot, the entropies and the other ones that `hrv` gives are the
# subject of example_heart_rate_variability.
