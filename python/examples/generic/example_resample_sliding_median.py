r"""From irregular beat times to a uniform heart-rate series with resample_sliding_median: outliers rejected and
gaps left empty, where an interpolation follows the outliers and bridges the gaps.

A beat-to-beat heart rate has one value per beat, at irregular instants. Spectral analysis, comparison with
another signal or a trend display need it on a uniform time grid. The usual interpolation passes through every
value, so one misdetected beat becomes a spike of the resampled series, and it draws a line across any gap, as
if the heart rate were known there. `resample_sliding_median` takes, for every output time, the median of the
values within a time window: isolated outliers do not move a median, and an output time with no value in its
window is NaN. It also returns the number of values in each window, a direct measure of how well supported each
output sample is.

The example uses the heart rate of a 15 min Holter ECG, which has one premature beat, and adds the two usual
defects of a real pipeline: a few missed detections and a period of signal loss.

What to look for: the premature beat and the missed beats are spikes of the interpolated series and leave no
trace in the sliding median; over the signal loss the interpolation invents a straight line and the median
returns NaN; the count of beats per window falls where the series is less reliable.

Python twin of matlab/examples/generic/example_resample_sliding_median.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.peak_detection import peak_det_local_search
from oset.generic.filters import butterworth_filter_zero_phase
from oset.generic.resampling import resample_sliding_median

# %% [markdown]
# ## Beat-to-beat heart rate with the defects of a real pipeline
# The R peaks of the first lead of ecg_0005 (QT Database, 2-lead Holter ECG, 15 min at 250 Hz, in mV) are detected
# after a 5 to 40 Hz band-pass filter. Three detections are then removed (missed beats: the interval that spans
# a missed beat is twice as long, so the heart rate is halved), as well as all the beats between 150 and 175 s
# (signal loss). The heart rate of each interval (beats/min) is placed at the time of the beat that ends it;
# intervals longer than 3 s (below 20 beats/min) are not heart beats and are left out.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # Hz
ecg = butterworth_filter_zero_phase(rec["data"][0], fs, [5, 40], "bandpass", 2)
_, peaks = peak_det_local_search(ecg, 1.2 / fs, 1, 2)
t_beats = peaks / fs  # s
missed = np.array([80, 140, 260])  # detections removed (0-based beat numbers)
keep = np.ones(t_beats.size, dtype=bool)
keep[missed] = False
keep[(t_beats > 150) & (t_beats < 175)] = False
t_beats = t_beats[keep]
rr = np.diff(t_beats)  # s
valid = rr <= 3.0
t_hr = t_beats[1:][valid]  # s
hr = 60.0 / rr[valid]  # beats/min
print(f"{hr.size} heart-rate values in {t_hr[-1] - t_hr[0]:.0f} s; median {np.median(hr):.1f} beats/min, "
      f"range {hr.min():.0f} to {hr.max():.0f} beats/min")

# %% [markdown]
# ## Resampling on a 1 s grid
# The sliding median with a 10 s window (about 13 beats), and for comparison the linear interpolation of the
# same values on the same grid. `count` is the number of beats in the window of each output sample.
# %%
dt = 1.0  # s
wlen = 10.0  # s
hr_median, t_grid, count = resample_sliding_median(hr, t_hr, dt, wlen)
hr_linear = np.interp(t_grid, t_hr, hr)
empty = np.isnan(hr_median)
print(f"{t_grid.size} output samples from {t_grid[0]:.2f} to {t_grid[-1]:.2f} s; {empty.sum()} are NaN "
      f"(from {t_grid[empty].min():.1f} to {t_grid[empty].max():.1f} s)")
print(f"range of the interpolated series: {hr_linear.min():.0f} to {hr_linear.max():.0f} beats/min")
print(f"range of the sliding median:      {np.nanmin(hr_median):.0f} to {np.nanmax(hr_median):.0f} beats/min")

# %% [markdown]
# ## Outliers and the gap
# The first 300 s: the beat-to-beat values, their linear interpolation and the sliding median. What to look for:
# the premature beat near 30 s (a short interval followed by a long one: one value far above and one far below
# the trend) and the three missed beats (values near 40 beats/min) pull the interpolation away and leave the
# median where it was; between 150 and 175 s the interpolation is a straight line through nothing, and the
# median is absent (NaN) wherever its window, 5 s on each side, holds no beat.
# %%
show = t_grid <= 300
plt.figure(figsize=(10, 4.5))
plt.plot(t_hr[t_hr <= 300], hr[t_hr <= 300], ".", color="0.6", ms=4, label="beat-to-beat heart rate")
plt.plot(t_grid[show], hr_linear[show], color="tab:blue", lw=1, label="linear interpolation, 1 s grid")
plt.plot(t_grid[show], hr_median[show], color="tab:red", lw=2, label="sliding median, 10 s window, 1 s grid")
plt.xlabel("time (s)")
plt.ylabel("heart rate (beats/min)")
plt.title("Uniform resampling of a beat-to-beat heart rate")
plt.legend(loc="upper right", fontsize=8)
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## How many beats support each output sample
# The number of beats in the window of each output sample, over the same 300 s. What to look for: about 13 beats
# per 10 s window in general; fewer at the two ends of the record, where the window is half outside, and on
# both sides of the signal loss; zero inside it, where the output is NaN. A threshold on this count is a simple
# way to keep only well supported samples.
# %%
plt.figure(figsize=(10, 3))
plt.step(t_grid[show], count[show], where="mid", color="k")
plt.xlabel("time (s)")
plt.ylabel("beats in the window")
plt.title("Number of beats in each 10 s window")
plt.grid(True)
plt.tight_layout()
plt.show()
