"""Heart rate variability: from the R-peaks to the HRV measures, and what each of them means.

The intervals between the heartbeats are never equal. Heart rate variability (HRV) measures how much, how fast
and with which pattern they change. `hrv` (and its alias `heart_rate_variability`) computes the usual measures
from the beat times:

* time domain (ms): SDNN (overall variability), RMSSD and pNN50 (beat-to-beat variability), SDANN and SDNN index
  (between and within segments of 5 minutes);
* Poincaré plot (ms): SD1 (across the identity line, beat-to-beat) and SD2 (along it, slower changes);
* spectrum (ms²): the powers of the ULF, VLF, LF (0.04 to 0.15 Hz) and HF (0.15 to 0.4 Hz, where the respiration
  is) bands;
* dynamics: acceleration and deceleration capacities (ms), approximate, sample and multiscale entropies, and the
  exponents of the detrended fluctuation analysis (DFA);
* heart rate turbulence: the response of the heart rate to a premature ventricular beat.

The example goes through them with 20 minutes of a real ECG and, where a known answer helps, with a synthetic
series. What to look for: 6 wrong intervals out of 1622 increase RMSSD by half, so the detection errors must be
rejected first; the powers are those of the oscillations put in the series; and two series with the same SDNN can
have very different dynamics. Try another record, or other limits for the rejection of the intervals.

References: Task Force of the European Society of Cardiology and the North American Society of Pacing and
Electrophysiology, "Heart rate variability: standards of measurement, physiological interpretation and clinical
use," Circulation, 93(5):1043-1065, 1996, doi:10.1161/01.CIR.93.5.1043. F. Shaffer and J. P. Ginsberg, "An
overview of heart rate variability metrics and norms," Front. Public Health, 5:258, 2017,
doi:10.3389/fpubh.2017.00258. The reference of each measure is in the help of `hrv`.

Python twin of matlab/examples/ecg/example_heart_rate_variability.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.features import heart_rate_variability, hrv
from oset.ecg.peak_detection import peak_det_likelihood_long_recs
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## From the ECG to the RR intervals
# The first 20 minutes of ecg_0013 (the maternal ECG channel of a recording during pregnancy, 1600 Hz, amplitude
# units not documented), with the baseline wander removed by a zero-phase low-pass filter (cut-off 0.5 Hz). The
# R-peaks are detected by `peak_det_likelihood_long_recs` in 10-s segments, each padded with 1 s of the
# neighboring samples. An RR interval is the time between two successive R-peaks.
#
# The figure shows 8 s of the ECG with the detected R-peaks and the RR intervals (s). What to look for: one R-peak
# has no mark. The detector missed it, and the two intervals around it became a single one of about twice the
# usual length.
# %%
rec = load_sample("ecg_0013")
fs = rec["fs"]  # Hz
duration = 1200.0  # s
x = rec["data"][0, :round(duration * fs)]
x = x - lp_filter_zero_phase(x, 0.5 / fs)
t = np.arange(len(x)) / fs  # s
seg_len, pad_len = 10.0, 1.0  # s: detection segments and their padding
r_peaks = np.asarray(peak_det_likelihood_long_recs(x, fs, seg_len, pad_len)[2], dtype=int)
beat_times = r_peaks / fs  # s
rr = np.diff(beat_times)  # s
k_missed = int(np.argmax(rr))  # the longest RR interval
print(f"{len(r_peaks)} R-peaks, RR from {rr.min():.3f} to {rr.max():.3f} s, median {np.median(rr):.3f} s")
print(f"the longest RR interval starts at {beat_times[k_missed]:.2f} s")

half_view = 4.0  # s
center = (beat_times[k_missed] + beat_times[k_missed + 1]) / 2  # s
in_view = np.abs(t - center) <= half_view
fig, ax = plt.subplots(figsize=(14, 3.5))
ax.plot(t[in_view], x[in_view], "k", lw=0.8, label="ECG")
shown = np.flatnonzero(np.abs(beat_times - center) <= half_view)
ax.plot(beat_times[shown], x[r_peaks[shown]], "ro", mfc="none", ms=8, label="detected R-peaks")
y_lab = 1.1 * np.max(x[in_view])
for k in shown[:-1]:
    ax.text((beat_times[k] + beat_times[k + 1]) / 2, y_lab, f"{rr[k]:.2f} s", ha="center", fontsize=9,
            color="r" if k == k_missed else "k")
ax.set_xlim(center - half_view, center + half_view)
ax.set_ylim(1.1 * np.min(x[in_view]), 1.3 * np.max(x[in_view]))
ax.set_xlabel("time (s)")
ax.set_ylabel("ECG (units not documented)")
ax.set_title("A missed R-peak merges two RR intervals into one of twice the usual length (in red)")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Which intervals to analyze
# HRV is defined on the normal-to-normal (NN) intervals: those between two sinus beats, both correctly detected.
# `hrv` excludes the intervals outside the bounds `nn_min` and `nn_max` (0.3 and 1.8 s by default), but the
# interval of the missed beat is within them. When there are no beat annotations, the wrong intervals must be found
# otherwise. Here an interval is accepted when it differs by at most 20 % from the median of the 11 intervals
# around it; the result is given to `hrv` as `interval_mask`, one flag per interval. (When the beat types are
# known, give the flags `is_sinus` and `is_pvc` instead, one per beat.)
#
# The figure shows the RR intervals over the 20 minutes. What to look for: the rejected intervals (red circles)
# stand out from the series, the slow trends and the fast fluctuations of the others are kept.
# %%
half_window = 5  # intervals on each side
max_change = 0.2  # fraction of the local median
local_median = np.array([np.median(rr[max(0, k - half_window):k + half_window + 1]) for k in range(len(rr))])
accepted = np.abs(rr / local_median - 1) <= max_change
print(f"{np.sum(~accepted)} of {len(rr)} RR intervals rejected")

plt.figure(figsize=(14, 4))
plt.plot(beat_times[1:] / 60, 1000 * rr, color="0.5", lw=0.6, label="RR intervals")
plt.plot(beat_times[1:][~accepted] / 60, 1000 * rr[~accepted], "ro", ms=8, mfc="none", label="rejected")
plt.xlim(0, duration / 60)
plt.xlabel("time (min)")
plt.ylabel("RR interval (ms)")
plt.title("The wrong intervals differ by more than 20 % from the intervals around them")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Time domain: the effect of a few wrong intervals
# `hrv` returns the measures of the record (`metrics`) and the intermediate results (`info`). It takes the beat
# times in s; `time_step`, the sampling period of the ECG, is their resolution. A rejected interval interrupts the
# series: no difference is taken across it, and nothing is interpolated.
#
# The table compares the measures with and without the wrong intervals. What to look for: the mean interval (AVNN)
# hardly changes and SDNN is 11 % larger with the wrong intervals, but RMSSD, which is computed from the squared
# differences between neighbors, is 51 % larger (39 instead of 26 ms).
# %%
all_rr, _ = hrv(beat_times, None, None, None, 1 / fs)
metrics, info = hrv(beat_times, None, None, None, 1 / fs, None, {"interval_mask": accepted})
print("measure            all RR   accepted")
for name, label in (("avnn", "AVNN (ms)"), ("sdnn", "SDNN (ms)"), ("rmssd", "RMSSD (ms)"), ("pnn50", "pNN50 (%)"),
                    ("sdann", "SDANN (ms)"), ("sdnni", "SDNN index (ms)"), ("hr_mean", "mean HR (bpm)")):
    print(f"{label:16s} {all_rr[name]:8.1f}   {metrics[name]:8.1f}")
alias, _ = heart_rate_variability(beat_times, None, None, None, 1 / fs, None, {"interval_mask": accepted})
print(f"heart_rate_variability gives the same RMSSD: {str(alias['rmssd'] == metrics['rmssd']).lower()}")

# %% [markdown]
# ## Poincaré plot
# Each point is an NN interval against the one before it. On the identity line the interval does not change from
# one beat to the next. SD1 is the dispersion across this line (the beat-to-beat variability, SD1 = SDSD / √2,
# SDSD being the standard deviation of the differences) and SD2 the dispersion along it (the slower changes). The
# ellipse has SD1 and SD2 as half-axes.
#
# What to look for: (left) the pairs with a wrong interval are far from the line and widen the ellipse; (right)
# without them the cloud is elongated along the line, as in a normal sinus rhythm: most of the variability is slow.
# %%
angle = np.linspace(0, 2 * np.pi, 200)
fig, ax = plt.subplots(1, 2, figsize=(12, 5.8))
for a, name, m, ok in ((ax[0], "all RR intervals", all_rr, np.ones(len(rr), dtype=bool)),
                       (ax[1], "accepted intervals", metrics, accepted)):
    pair = ok[:-1] & ok[1:]
    u, v = 1000 * rr[:-1][pair], 1000 * rr[1:][pair]  # ms
    a.plot(u, v, ".", color="0.6", ms=4, label="pairs of intervals")
    a.plot([400, 1600], [400, 1600], "k:", lw=1, label="identity line")
    along, across = m["sd2"] * np.cos(angle), m["sd1"] * np.sin(angle)
    a.plot(np.mean(u) + (along - across) / np.sqrt(2), np.mean(v) + (along + across) / np.sqrt(2), "r", lw=2,
           label="ellipse of SD1 and SD2")
    a.set_xlim(400, 1600)
    a.set_ylim(400, 1600)
    a.set_aspect("equal")
    a.set_xlabel("NN interval i (ms)")
    a.set_ylabel("NN interval i + 1 (ms)")
    a.set_title(f"{name}: SD1 {m['sd1']:.0f} ms, SD2 {m['sd2']:.0f} ms")
    a.grid(True)
ax[0].legend(loc="upper right", fontsize=9)
fig.suptitle("A few wrong intervals inflate the beat-to-beat variability (SD1)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Spectral powers: a series with a known answer
# An oscillation of the NN intervals of amplitude A (ms) has the power A²/2 (ms²), found in the band of its
# frequency. A synthetic series of 10 minutes at 75 bpm has two of them: 20 ms at 0.1 Hz, in the LF band (200 ms²),
# and 10 ms at 0.25 Hz (15 breaths per minute), in the HF band (50 ms²).
#
# The table gives the powers of the four estimators. The default, 'lomb', uses the NN intervals at the times of the
# beats and finds the two powers. The others first interpolate the series on a uniform grid, and the linear
# interpolation attenuates the fast oscillations: they find about a quarter less HF power. So powers should only
# be compared when they come from the same estimator. The figure shows the density of the default estimator: one
# peak per oscillation, and the power of a band is the area under the curve.
#
# `hrv` reports the power of a band only when the record lasts at least 10 periods of the lower edge of the band,
# the recommendation of the Task Force (1996): 67 s for HF (0.15 Hz), 250 s for LF (0.04 Hz) and about 50 minutes
# for VLF (0.0033 Hz) and ULF. The 10 minutes of this series are enough for LF and HF. For 'welch' the rule applies
# to the blocks that it averages: the default blocks of 300 s (`welch_seconds`), the 5-minute segment of the Task
# Force, are long enough for LF; with blocks of 120 s only HF would be reported.
# %%
a_lf, a_hf = 20.0, 10.0  # ms: amplitudes of the oscillations
f_lf, f_hf = 0.1, 0.25  # Hz
nn_mean = 0.8  # s
beats = [0.0]  # s
for _ in range(750):
    mid = beats[-1] + nn_mean / 2  # s: middle of the interval
    beats.append(beats[-1] + nn_mean + (a_lf * np.sin(2 * np.pi * f_lf * mid)
                                        + a_hf * np.sin(2 * np.pi * f_hf * mid)) / 1000)
print(f"expected: LF {a_lf ** 2 / 2:.0f}, HF {a_hf ** 2 / 2:.0f} ms^2")
for method in ("fft", "welch", "burg", "lomb"):
    # the peaks of an exact oscillation are very narrow for 'burg': a finer frequency grid shows them
    m_syn, i_syn = hrv(beats, {"method": method, "fft_padding": 64})
    print(f"{method:5s}: LF {m_syn['lf']:5.1f}, HF {m_syn['hf']:4.1f} ms^2, LF/HF {m_syn['lf_hf']:.2f}")

band_names = ("ULF", "VLF", "LF", "HF")
band_colors = ("0.85", "0.75", "tab:orange", "tab:blue")


def plot_bands(axis, m, i, first):
    """Spectral density of the NN intervals from band number first (0: ULF), the area of each band in color."""
    f, p, edges = i["frequency_hz"], i["psd"], i["params"]["bands"]
    axis.plot(f[f >= edges[first]], p[f >= edges[first]], "k", lw=0.8)
    for j in range(first, 4):
        sel = (f >= edges[j]) & (f <= edges[j + 1])
        axis.fill_between(f[sel], p[sel], color=band_colors[j], alpha=0.6,
                          label=f"{band_names[j]}: {m[band_names[j].lower()]:.0f} ms²")
    axis.set_xlim(edges[first], edges[-1])
    axis.set_ylim(0, 1.1 * np.max(p[f >= edges[first]]))
    axis.set_ylabel("PSD (ms²/Hz)")
    axis.legend(loc="upper right", fontsize=9)
    axis.grid(True)


fig, ax = plt.subplots(figsize=(12, 3.8))
plot_bands(ax, m_syn, i_syn, 2)
ax.set_xlabel("frequency (Hz)")
ax.set_title("Two oscillations of the NN intervals: the area of each band is the power A²/2 of its oscillation")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Spectrum of the recorded NN intervals
# The standard short-term analysis uses 5 minutes, which contain 12 periods of the slowest LF oscillation (0.04 Hz):
# more than the 10 periods that the Task Force (1996) asks for. Two segments of the record are compared: minutes 5 to
# 10 and minutes 12 to 17. A 5-minute segment is too short for the VLF and ULF bands (below 0.04 Hz), which would
# need about 50 minutes: `hrv` returns them as NaN, and the figure starts at 0.04 Hz. The total power is still that
# of all the frequencies below 0.4 Hz, so it is larger than LF + HF.
#
# What to look for: unlike the synthetic one, a recorded spectrum is spread over each band. From the first segment to
# the second the LF power increases by about half and the HF power hardly changes (+6 %), so the ratio LF/HF
# increases. The ratio alone does not say which of the two powers changed: report the powers too.
# %%
segments = ((300.0, 600.0), (720.0, 1020.0))  # s
lf_hf = np.zeros(len(segments))
fig, ax = plt.subplots(2, 1, figsize=(12, 6.5), sharex=True)
for j, (start, stop) in enumerate(segments):
    inside = np.flatnonzero((beat_times >= start) & (beat_times < stop))
    m, i = hrv(beat_times[inside], None, None, None, 1 / fs, None, {"interval_mask": accepted[inside[:-1]]})
    lf_hf[j] = m["lf_hf"]
    print(f"minutes {start / 60:.0f} to {stop / 60:.0f}: LF {m['lf']:.0f}, HF {m['hf']:.0f} ms^2, LF/HF {m['lf_hf']:.2f}, "
          f"LF {m['lf_nu']:.0f} and HF {m['hf_nu']:.0f} normalized units, total {m['total_power']:.0f} ms^2, "
          f"VLF {m['vlf']}, ULF {m['ulf']}")
    plot_bands(ax[j], m, i, 2)
    ax[j].set_title(f"minutes {start / 60:.0f} to {stop / 60:.0f}: LF/HF {m['lf_hf']:.2f}")
for a in ax:
    a.set_ylim(0, 32000)  # ms^2/Hz: the same scale for both segments
ax[1].set_xlabel("frequency (Hz)")
fig.suptitle("The LF power increases from one segment to the other, the HF power hardly changes")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## How the measures change with time
# With `window` (s) and `increment` (s), `hrv` also computes the measures in sliding windows, here of 5 minutes
# every 30 s: `info["windows"]` has the metrics of each window, `info["window_start"]` their start and
# `info["window_coverage"]` the fraction of each window covered by accepted intervals (a window with less than
# 80 % is left out). The beats are given here as sample indexes, with the sampling frequency of the ECG.
#
# What to look for: RMSSD goes from 22 to 30 ms and back to 24 ms within the 20 minutes, a change of more than a third,
# while the heart rate stays between 79 and 84 bpm. The two curves do not follow each other. One value for the whole
# record hides this, so measures of different durations or moments are not interchangeable.
# %%
params = {"time_unit": "samples", "fs": fs, "interval_mask": accepted, "window": 300, "increment": 30}
_, win = hrv(r_peaks, params)
centers = (win["window_start"] + 150) / 60  # min
win_hr = np.array([w["hr_from_avnn"] for w in win["windows"]])  # bpm
win_rmssd = np.array([w["rmssd"] for w in win["windows"]])  # ms
print(f"{len(centers)} windows, coverage {100 * win['window_coverage'].min():.1f} to "
      f"{100 * win['window_coverage'].max():.1f} %")
print(f"heart rate {win_hr.min():.1f} to {win_hr.max():.1f} bpm, RMSSD {win_rmssd.min():.1f} to {win_rmssd.max():.1f} ms, "
      f"correlation {np.corrcoef(win_hr, win_rmssd)[0, 1]:.2f}")
fig, ax = plt.subplots(2, 1, figsize=(12, 5), sharex=True)
ax[0].plot(centers, win_hr, "o-", ms=4)
ax[0].set_ylabel("heart rate (bpm)")
ax[1].plot(centers, win_rmssd, "o-", ms=4, color="tab:orange")
ax[1].set_ylabel("RMSSD (ms)")
ax[1].set_xlabel("center of the 5-minute window (min)")
for a in ax:
    a.grid(True)
fig.suptitle("RMSSD changes by more than a third within 20 minutes, the heart rate by a few bpm")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Beyond the amount of variability: its order
# SDNN does not depend on the order of the intervals. Two measures that do are the detrended fluctuation analysis and
# the sample entropy. The DFA exponents are the slopes of the fluctuation against the box size, on logarithmic
# axes: 0.5 for intervals without memory, 1 for the long-range correlations of a healthy heart rate, 1.5 for a
# random walk. The sample entropy is large when a pattern of intervals does not help to predict the next one.
#
# The accepted intervals of the record are compared with the same intervals in a shuffled order (that of a sequence of
# pseudo-random numbers, written out here so that both languages use the same one). What to look for: SDNN is the
# same, but the slopes of the shuffled series are close to 0.5 (no memory) and its sample entropy is larger.
# %%
nn = rr[accepted]  # s
keys = np.ones(len(nn))
for k in range(1, len(nn)):
    keys[k] = (16807 * keys[k - 1]) % (2 ** 31 - 1)  # Lehmer's pseudo-random numbers
order = np.argsort(keys)
nonlinear = []
fig, ax = plt.subplots(figsize=(9, 5))
for name, series, marker in (("recorded order", nn, "o"), ("shuffled order", nn[order], "s")):
    m, i = hrv(np.concatenate([[0], np.cumsum(series)]), {"method": "none"})
    nonlinear.append([m["sdnn"], m["alpha1"], m["alpha2"], m["sampen"]])
    print(f"{name:15s}: SDNN {m['sdnn']:.1f} ms, alpha1 {m['alpha1']:.2f}, alpha2 {m['alpha2']:.2f}, "
          f"sample entropy {m['sampen']:.2f}")
    ax.loglog(i["dfa_sizes"], i["dfa_fluctuation"], marker, ls="-", ms=4,
              label=f"{name}: α1 = {m['alpha1']:.2f}, α2 = {m['alpha2']:.2f}")
nonlinear = np.array(nonlinear)
ax.axvline(16, color="k", ls=":", lw=1, label="limit between α1 and α2 (16 intervals)")
ax.set_xlabel("box size (NN intervals)")
ax.set_ylabel("fluctuation (ms)")
ax.set_title("The same intervals, shuffled: the same SDNN, but no memory left (slope about 0.5)")
ax.legend(loc="upper left", fontsize=9)
ax.grid(True, which="both", alpha=0.4)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Heart rate turbulence
# After a premature ventricular complex (PVC) and its compensatory pause, a healthy heart rate first accelerates,
# then decelerates. The turbulence onset (TO, %) is the relative change from the two intervals before the PVC to the
# two after the pause: negative for an acceleration. The turbulence slope (TS, ms per NN interval) is the steepest
# rise over five intervals. They need PVCs flagged by `is_pvc` (at least five by default), with enough sinus beats
# around them; they were defined on 24-hour records.
#
# The record above has no annotated PVC, so the figure uses a synthetic series: six PVCs in a rhythm of 1000 ms, each
# followed by intervals of 930, 940, ... ms. What to look for: the drop after the pause and the line of the steepest
# rise; TO = 100 x (930 + 940 - 2000) / 2000 = -6.5 % and TS = 10 ms per interval, as expected.
# %%
after = np.minimum(930 + 10 * np.arange(15), 1000)  # ms: 930, 940, ..., 1000, 1000, ...
one_pvc = np.concatenate([1000 * np.ones(5), [700, 1300], after])  # ms: before, coupling, pause, after
n_pvcs = 6
t_pvc = np.concatenate([[0], np.cumsum(np.tile(one_pvc, n_pvcs))]) / 1000  # s
is_pvc = np.zeros(len(t_pvc), dtype=bool)
is_pvc[6::len(one_pvc)] = True  # the beat that ends each coupling interval
turb, turb_info = hrv(t_pvc, None, None, None, 0.001, is_pvc)
print(f"{turb_info['n_hrt']} of {turb_info['n_pvcs']} PVCs used: TO {turb['to']:.1f} %, TS {turb['ts']:.1f} ms per interval")
number = np.arange(-6, 16)  # interval number, 0 for the compensatory pause
plt.figure(figsize=(12, 4.2))
plt.plot(number, one_pvc, "o-", color="0.5", label="NN intervals around a PVC")
plt.plot([-1, 0], one_pvc[5:7], "ks", ms=8, label="coupling interval and pause")
plt.plot(number[[3, 4]], one_pvc[[3, 4]], "bo", ms=9, mfc="none", label="two intervals before")
plt.plot(number[[7, 8]], one_pvc[[7, 8]], "ro", ms=9, mfc="none", label="two intervals after")
plt.plot([1, 5], 930 + turb["ts"] * np.array([0, 4]), "g", lw=3, alpha=0.6, label=f"slope TS = {turb['ts']:.0f} ms per interval")
plt.xlabel("interval number (0: compensatory pause)")
plt.ylabel("interval (ms)")
plt.title(f"After a PVC the heart rate accelerates (TO = {turb['to']:.1f} %), then decelerates (TS)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## What to remember
# * Reject the wrong intervals first: RMSSD, pNN50, SD1 and HF are the most sensitive to them.
# * Compare records of the same duration, analyzed with the same estimator and settings (`info["params"]` has them
#   all), and give the heart rate with the HRV measures.
# * A NaN means that the record does not allow the measure (too few intervals, too short, no PVC).
# * An increase of the beat-to-beat variability is not always a sign of health: it can be an erratic rhythm. The heart
#   rate fragmentation indexes (`hrf`, in example_heart_rate) measure this.
