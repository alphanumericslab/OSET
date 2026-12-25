"""Fetal heart rate series from three R-peak detectors, and the repair of the rate series by a
conditional median filter.

The fetal heart rate (FHR) is the most widely used clinical information of the fetal ECG. It is
obtained from the fetal R-peaks, which are harder to detect than adult R-peaks (low amplitude, high
heart rate around 2-2.5 Hz, residual maternal ECG and artefacts). This example compares three R-peak
detectors on a fetal ECG extracted from an abdominal recording:

* a matched filter (`peak_det_matched_filter`) with a template cut from the signal itself;
* a local peak search (`peak_det_local_search`) at the expected fetal heart rate;
* the probabilistic detector `peak_det_likelihood`, which needs no template and no heart rate.

A missed beat halves the heart rate of one RR interval and an extra beat splits one interval into
two fast ones, so detection errors appear as outliers of the FHR series. A conditional median filter
(`hr_smoother_conditional`) then replaces the outliers by the local median of the series.

What to look for: the beats on which the detectors disagree (circled on the zooms); the three FHR
series and the table of their outliers outside the physiological range; and the repaired series. On
this signal the two detectors with a fetal heart rate prior (matched filter and local search) find
nearly every beat, while `peak_det_likelihood` misses a few low-amplitude beats (its candidate level
is set from the whole record, so a beat much smaller than the typical one falls below it). The
conditional median filter repairs these outliers in the rate series; it does not recover the
missing R-peak times, so analyses that need the beats themselves (beat averaging, morphology) need
a better detection, not a smoother series.

Python twin of matlab/examples/fetal-ecg/example_fetal_hr_series.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import peak_det_local_search, peak_det_matched_filter
from oset.ecg.peak_detection import peak_det_likelihood
from oset.ecg.rhythm import hr_smoother_conditional
from oset.generic.filters import lp_filter_zero_phase


# %% [markdown]
# ## Helpers
# `quantile_lin` is the linear-interpolation quantile (that of NumPy's default), written out so that
# the interquartile range is computed identically in Python and MATLAB; `unmatched` lists the beats of
# one detector with no beat of another within a tolerance.
# %%
def quantile_lin(v, p):
    """Quantile p (0 to 1) of v by linear interpolation between the sorted samples."""
    s = np.sort(np.asarray(v, dtype=float))
    h = (len(s) - 1) * p
    lo = int(np.floor(h))
    return s[lo] if lo + 1 >= len(s) else s[lo] + (h - lo) * (s[lo + 1] - s[lo])


def unmatched(a, b, tol):
    """Samples of a with no sample of b within tol samples."""
    return np.array([p for p in a if np.min(np.abs(b - p)) > tol], dtype=int)



# %% [markdown]
# ## Data
# A fetal ECG extracted from abdominal channel 1 of an abdominal recording (62.5 s at 1600 Hz; the
# units are not documented); it is bandpass filtered between 50 and 150 Hz to enhance the QRS
# complexes.
# %%
rec = load_sample("fetal_ecg_0007")
fecg, fs = rec["data"][0], rec["fs"]
t = np.arange(len(fecg)) / fs
fecg2 = fecg - lp_filter_zero_phase(fecg, 50 / fs)
fecg2 = lp_filter_zero_phase(fecg2, 150 / fs)

# %% [markdown]
# ## R-peak detection
# - Matched filter: the template `h` is one fetal QRS complex (samples 110 to 150), the expected
#   heart rate 2.5 Hz (150 beats per minute, a typical fetal rate), and 0.001 the threshold of the
#   legacy example.
# - Local search: the expected heart rate 2 Hz (120 beats per minute, the lower end of the normal
#   fetal range, so that the search window covers one beat), positive peaks.
# - `peak_det_likelihood`: `filter_type` 'WAVELET' (the QRS-band wavelet details, its filter for raw
#   ECG), `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats
#   cannot fall in one window; the default, 0.2 s, is set for adult heart rates) and `PEAK_SIGN`
#   'AUTO' (the polarity is taken from the data). The detector warns that the record is long (its
#   candidate level is set once for the whole record; `peak_det_likelihood_long_recs` sets it segment
#   by segment); the whole record is processed at once here, as by the two other detectors.
# %%
h = fecg2[109:150]  # MATLAB samples 110 to 150
peaks1 = peak_det_matched_filter(fecg2, fs, h, 0.001, 2.5)[0]
peaks2 = peak_det_local_search(fecg2, 2 / fs, 1)[0]
_, _, I3, _ = peak_det_likelihood(fecg2, fs, {"filter_type": "WAVELET", "min_peak_distance": 0.15,
                                              "PEAK_SIGN": "AUTO"})
I1, I2 = np.flatnonzero(peaks1), np.flatnonzero(peaks2)
names = ["matched filter", "local search", "peak_det_likelihood"]
beats = [I1, I2, I3]

# %% [markdown]
# ## Where the detectors disagree
# A beat of one detector is an extra beat when neither other detector has a beat within 50 ms (a
# fetal QRS complex lasts about 50 ms), and a beat that both other detectors find is missed when this
# detector has none within 50 ms.
#
# **Figure: the R-peaks of the three detectors on two excerpts, with the disagreements circled.**
# Top: near 40 s, the local search takes a spike 0.14 s after a beat that the two other detectors
# mark. Bottom: near 55 s, `peak_det_likelihood` misses low-amplitude beats that the detectors with a
# rate prior find.
# %%
tol = round(0.05 * fs)  # 50 ms
extra, missed = [], []
for k, name in enumerate(names):
    j1, j2 = [j for j in range(3) if j != k]
    extra.append(unmatched(beats[k], np.concatenate([beats[j1], beats[j2]]), tol))
    agreed = np.setdiff1d(beats[j1], unmatched(beats[j1], beats[j2], tol))  # beats of both other detectors
    missed.append(unmatched(agreed, beats[k], tol))
    print(f"{name}: {len(beats[k])} beats; extra beats at [{' '.join(f'{v:.2f}' for v in t[extra[k]])}] s; "
          f"missed beats at [{' '.join(f'{v:.2f}' for v in t[missed[k]])}] s")
markers = [("o", "tab:blue"), ("s", "tab:green"), ("x", "tab:red")]
fig, axs = plt.subplots(2, 1, figsize=(14, 7))
for ax, (a, b) in zip(axs, ((39.5, 41.8), (53.8, 56.5))):
    z = (t >= a) & (t <= b)
    ax.plot(t[z], fecg2[z], "k", linewidth=0.7, label="fetal ECG (50-150 Hz)")
    for k, (m, c) in enumerate(markers):
        off = 1.5 * (k + 1)  # vertical offset of the markers of detector k
        Iz = beats[k][(t[beats[k]] >= a) & (t[beats[k]] <= b)]
        ax.plot(t[Iz], fecg2[Iz] + off, m, color=c, markerfacecolor="none", markersize=8,
                markeredgewidth=1.5, label=names[k])
        bad = np.concatenate([extra[k], missed[k]])
        bad = bad[(t[bad] >= a) & (t[bad] <= b)]
        ax.plot(t[bad], fecg2[bad] + off, "o", color="m", markerfacecolor="none", markersize=20,
                markeredgewidth=2, label="extra or missed beat" if k == 0 else None)
    ax.set_xlim(a, b)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("amplitude (units not documented)")
    ax.set_title(f"R-peaks of the three detectors, {a} to {b} s (markers offset upward by detector)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Fetal heart rate series
# The heart rate of each RR interval (beats per minute), at the time of the R-peak that ends it. The
# physiological fetal range `hr_range` is an input: 100 to 200 beats per minute, wider than the
# normal baseline (110 to 160) so that only detection errors, not fetal bradycardia or tachycardia,
# fall outside it.
#
# **Figure: the FHR series of the three detectors.** The series agree except at a few beats: the
# missed beats of `peak_det_likelihood` drop its series to about 68 beats per minute (half the rate),
# and the spike taken by the local search near 40 s gives one fast and one slow interval, both still
# inside the range.
# %%
hr_range = (100.0, 200.0)  # beats per minute
hr = [60 * fs / np.diff(I) for I in beats]
fig, axs = plt.subplots(3, 1, figsize=(14, 8), sharex=True, sharey=True)
for ax, I, v, name, (m, c) in zip(axs, beats, hr, names, markers):
    ax.axhspan(*hr_range, color="0.92", label="physiological range")
    ax.plot(t[I[1:]], v, ".-", color=c, label=name)
    out = (v < hr_range[0]) | (v > hr_range[1])
    ax.plot(t[I[1:]][out], v[out], "o", color="m", markerfacecolor="none", markersize=10,
            label="outside the range")
    ax.set_ylabel("FHR (beats/min)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
axs[0].set_title("Fetal heart rate series")
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Repair of the rate series by a conditional median filter
# `hr_smoother_conditional` compares each sample of the series with the median of the samples within
# `wlen` beats on each side, and replaces it by that median when it deviates by `FilterHR` or more
# (`mode` 'normal'). Here `FilterHR` = 20 beats per minute (well above the beat-to-beat changes of
# this series, a few beats per minute, and well below the jump of a missed or extra beat, tens of
# beats per minute) and `wlen` = 5 beats (11 samples, about 4.5 s: wide enough for the median to
# ignore isolated outliers, short enough to follow slow FHR changes). It is the legacy HRSmoother2;
# the legacy conditional_median_filter is outlier_filter_median in v5, the same test followed by a
# lowpass filter.
#
# The table gives, for each detector, the number of beats, the number of RR intervals outside
# `hr_range` before and after the repair, the median and the interquartile range (IQR) of the raw
# FHR (beats per minute), and the number of repaired samples.
# %%
FilterHR, wlen = 20.0, 5
hr_fixed = [hr_smoother_conditional(v, FilterHR, wlen, "normal") for v in hr]
print(f"{'detector':20s} {'beats':>5s} {'RR outside':>10s} {'median HR':>9s} {'IQR':>5s} {'repaired':>8s}"
      f" {'RR outside after':>16s}")
for name, I, v, w in zip(names, beats, hr, hr_fixed):
    out = int(np.sum((v < hr_range[0]) | (v > hr_range[1])))
    out2 = int(np.sum((w < hr_range[0]) | (w > hr_range[1])))
    iqr = quantile_lin(v, 0.75) - quantile_lin(v, 0.25)
    print(f"{name:20s} {len(I):5d} {out:10d} {np.median(v):9.1f} {iqr:5.1f} {int(np.sum(w != v)):8d} {out2:16d}")

# %% [markdown]
# ## The repaired series
# **Figure: the FHR series of `peak_det_likelihood` before and after the conditional median filter,
# with the repaired samples marked.** Each half-rate sample of a missed beat is replaced by the local
# median, and the series returns to the fetal rhythm; the beat itself is still missing from the R-peak
# list.
# %%
k = 2
fig, ax = plt.subplots(figsize=(14, 4.5))
ax.axhspan(*hr_range, color="0.92", label="physiological range")
ax.plot(t[beats[k][1:]], hr[k], ".-", color="0.5", label="raw FHR")
ax.plot(t[beats[k][1:]], hr_fixed[k], "-", color="tab:red", linewidth=2, label="after hr_smoother_conditional")
rep = hr_fixed[k] != hr[k]
ax.plot(t[beats[k][1:]][rep], hr_fixed[k][rep], "o", color="m", markersize=8, label="repaired samples")
ax.set_xlabel("time (s)")
ax.set_ylabel("FHR (beats/min)")
ax.set_title("FHR of peak_det_likelihood, repaired by the conditional median filter")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.grid(True)
fig.tight_layout()
plt.show()
