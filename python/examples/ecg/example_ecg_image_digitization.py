"""From an ECG image back to a signal: grid size, trace extraction and alignment with the original.

A paper ECG is a trace on a grid: at the standard settings 1 mm of the fine grid is 40 ms (25 mm/s) and 0.1 mV
(10 mm/mV), and the coarse grid is 5 mm. To turn the image of such a page back into a signal, the size of the
grid in pixels gives the two scales, and the trace gives one amplitude per image column. OSET has four grid
size estimators (ecg_image_grid_size_paper, from the paper width; ecg_image_grid_size_margdist,
ecg_image_grid_size_matched_filter and ecg_image_grid_size_spectral, from the image), ecg_image_to_sequence for
the trace, and signal_offset_image_xcorr, which finds the time and amplitude offsets between the digitized
signal and a reference.

OSET has no scanned ECG, so the page here is drawn from a real one: 4 s of lead II of the PTB record ecg_0009
on a standard grid at 8 pixels/mm, with a shadow across the page and noise. Since the page is drawn from a
known signal on a known grid, every step can be checked: the grid estimates against 8 pixels (fine) and 40
pixels (coarse), and the digitized trace against the original ECG.

What to look for: the image-based estimators find the fine grid of 8 pixels (with its multiples or harmonics
as further candidates); the digitized trace, once shifted by the offsets found, lies on the original ECG,
except on the steep slopes of the QRS complexes, where one image column holds a long stroke of ink. Try a
darker shadow, more noise, a grid as dark as the trace, or another method of ecg_image_to_sequence.

Reference: K. K. Shivashankara et al., "ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep
learning-based electrocardiogram digitization," Physiol. Meas., 45(5):055019, 2024,
doi:10.1088/1361-6579/ad4954.

Python twin of matlab/examples/ecg/example_ecg_image_digitization.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.image import (
    ecg_image_grid_size_margdist,
    ecg_image_grid_size_matched_filter,
    ecg_image_grid_size_paper,
    ecg_image_grid_size_spectral,
    ecg_image_to_sequence,
)
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng
from oset.generic.resampling import signal_offset_image_xcorr

# %% [markdown]
# ## An ECG page drawn from a real record
# Lead II of ecg_0009 (1000 Hz, mV), baseline removed (zero-phase lowpass at 0.5 Hz). The page is 100 mm x 40 mm at
# 8 pixels/mm (800 x 320 pixels): at 25 mm/s one column is 5 ms, so the ECG is taken every 5 ms (200 Hz), and at
# 10 mm/mV one row is 12.5 uV. The page shows 4 s of the record, starting at 1 s, with the 0 mV level 16 mm above
# the bottom of the page: two offsets that the digitization will have to find. The page is an RGB image with
# values from 0 (black) to 1 (white): a fine grid every 8 pixels, a coarse grid every 40 pixels, and the trace,
# drawn as a pen does (in every column a stroke joins the sample to the next one). A shadow darkens the left of
# the page and uniform noise (rand after rng(0): the same numbers in MATLAB and Python) is added.
#
# What to look for in the figure: the page as a digitizer receives it, a dark trace on a lighter grid, unevenly lit.
# %%
rec = load_sample("ecg_0009")
fs = rec["fs"]  # Hz
lead = 1  # lead II (0-based)
f_baseline = 0.5  # Hz, cutoff of the baseline estimate
ecg = rec["data"][lead, :int(10 * fs)]  # mV, the first 10 s
ecg = ecg - lp_filter_zero_phase(ecg, f_baseline / fs)

px_per_mm = 8  # image resolution
speed = 25.0  # mm/s, paper speed
gain = 10.0  # mm/mV, paper gain
fs_img = speed * px_per_mm  # columns per second: 200 Hz
ecg_ref = ecg[::int(fs / fs_img)]  # mV, the record at one sample per column
t_start = 1.0  # s, time of the left border of the page
zero_mm = 16.0  # mm, height of the 0 mV level above the bottom of the page
num_cols = 100 * px_per_mm
num_rows = 40 * px_per_mm
n_start = int(t_start * fs_img)  # first sample on the page (0-based)
shown = ecg_ref[n_start:n_start + num_cols + 1]  # mV (one sample more: the end of the last stroke)
row = (num_rows - 1) - int(zero_mm * px_per_mm) - np.floor(shown * gain * px_per_mm + 0.5).astype(int)  # from the top

paper_rgb = np.array([1.0, 0.97, 0.94])
fine_rgb = np.array([1.0, 0.8, 0.8])
coarse_rgb = np.array([1.0, 0.6, 0.6])
trace_level = 0.1  # gray level of the ink
img = np.ones((num_rows, num_cols, 3)) * paper_rgb
img[:, ::px_per_mm, :] = fine_rgb
img[::px_per_mm, :, :] = fine_rgb
img[:, ::5 * px_per_mm, :] = coarse_rgb
img[::5 * px_per_mm, :, :] = coarse_rgb
for k in range(num_cols):
    img[min(row[k], row[k + 1]):max(row[k], row[k + 1]) + 1, k, :] = trace_level
shade = 0.75 + 0.25 * np.arange(num_cols) / num_cols  # the left of the page is darker
noise_range = 0.04  # peak-to-peak, on the 0 to 1 scale
rng(0)
noise = noise_range * (rand(num_rows, num_cols) - 0.5)
img = np.clip(img * shade[None, :, None] + noise[:, :, None], 0, 1)

fig, ax = plt.subplots(figsize=(14, 6))
ax.imshow(img, interpolation="nearest")
ax.set_xlabel("column (pixels)")
ax.set_ylabel("row (pixels)")
ax.set_title("The page: 4 s of lead II on a 1 mm and 5 mm grid at 8 pixels/mm, with a shadow and noise")
fig.tight_layout()

# %% [markdown]
# ## The size of the grid
# Four estimates of the grid period in pixels. `ecg_image_grid_size_paper` needs no image, only its width in pixels
# and the width of the paper it covers (100 mm): it is exact when the image covers the whole page.
# `ecg_image_grid_size_margdist` returns one period per direction; the matched-filter and spectral estimators
# return candidates, strongest first, which include the multiples of the fine grid (matched filter) or its
# harmonics (spectral): the paper size, or the image resolution, tells which candidate is the fine grid. The three
# image-based estimators work on random patches of the image, drawn from the random stream of OSET; `rng(1)`
# before each call makes the patches, and the results, the same in MATLAB and Python.
#
# What to look for in the figure: the output power of the matched filter against the size of its square. It has
# local maxima (marks) at the fine grid (8 pixels, the most prominent) and at its multiples, the coarse grid (40
# pixels) among them.
# %%
coarse_paper, fine_paper = ecg_image_grid_size_paper(num_cols, 100.0)
rng(1)
period_x, period_y = ecg_image_grid_size_margdist(img)
min_size, max_size = 2, 60  # pixels: the range of sizes tested, which includes the coarse grid
rng(1)
grid_sizes, prominences, sizes, power = ecg_image_grid_size_matched_filter(img, min_size, max_size)
rng(1)
periods_x, periods_y = ecg_image_grid_size_spectral(img)
spectral_fine = periods_x[np.argmin(np.abs(periods_x - fine_paper))]  # the candidate nearest to the paper value
print(f"true grid: fine {px_per_mm} pixels, coarse {5 * px_per_mm} pixels")
print(f"paper width:      fine {fine_paper:.2f}, coarse {coarse_paper:.2f} pixels")
print(f"marginal density: horizontal {period_x:.2f}, vertical {period_y:.2f} pixels")
print("matched filter:   candidates", ", ".join(f"{g:.0f}" for g in grid_sizes[:5]), "pixels")
print("spectral:         horizontal candidates", ", ".join(f"{p:.2f}" for p in periods_x[:4]),
      f"pixels; nearest to the paper value: {spectral_fine:.2f}")

num_marked = 5  # the strongest candidates
marked = np.array([int(np.flatnonzero(sizes == g)[0]) for g in grid_sizes[:num_marked]])
fig, ax = plt.subplots(figsize=(14, 4.5))
ax.plot(sizes, power, "C0", linewidth=1.5, label="matched filter output power")
ax.plot(sizes[marked], power[marked], "rv", markersize=8, label=f"the {num_marked} strongest candidates")
ax.axvline(px_per_mm, color="k", linestyle=":", linewidth=1, label="true fine and coarse grid")
ax.axvline(5 * px_per_mm, color="k", linestyle=":", linewidth=1)
ax.set_xlabel("size of the square (pixels)")
ax.set_ylabel("power (dB)")
ax.set_title("Matched filter: local maxima at the fine grid (8 pixels) and its multiples")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
fig.tight_layout()

# %% [markdown]
# ## From the trace to a signal
# `ecg_image_to_sequence` returns the height of the trace in every column, in pixels above the bottom row. The grid
# periods give the scales: a fine square is 1 mm, so one mV is `gain` x `period_y` pixels and one second is
# `speed` x `period_x` columns (200 here). The result is the ECG in mV, but measured from the bottom of the page
# and with a time axis that starts at the left border: the amplitude and time offsets are still unknown.
# %%
height = ecg_image_to_sequence(img)  # pixels above the bottom row, one value per column
ecg_digitized = height / (gain * period_y)  # mV above the bottom of the page
fs_digitized = speed * period_x  # Hz
print(f"{len(ecg_digitized)} samples at {fs_digitized:.1f} Hz, from {ecg_digitized.min():.2f} to "
      f"{ecg_digitized.max():.2f} mV above the bottom of the page")

# %% [markdown]
# ## Alignment with the original
# `signal_offset_image_xcorr` finds both offsets between the digitized signal and the 10 s of the original ECG at
# 200 Hz: the delay in samples (negative here: the page starts after the reference) and the amplitude offset in mV.
# The true values are -200 samples (the page starts at 1 s) and 1.6 mV (the 0 mV level is 16 mm above the bottom
# of the page, at 10 mm/mV).
#
# What to look for in the figure: the digitized signal, shifted by the two offsets, lies on the original ECG
# (top). The error (bottom) is within a few rows (tens of uV) except on the steep slopes of the QRS complexes:
# there one column holds a stroke of ink many rows long, any row of which can be taken for the trace, an error
# in amplitude that corresponds to less than one column (5 ms) in time.
# %%
time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(ecg_ref, ecg_digitized)
print(f"time offset {time_offset} samples (true {-n_start}); amplitude offset {amp_offset_mean:.4f} mV "
      f"(true {zero_mm / gain:.4f})")
ecg_aligned = ecg_digitized - amp_offset_mean  # mV
t_page = (np.arange(num_cols) - time_offset) / fs_img  # s, in the time of the record
ecg_true = ecg_ref[-time_offset:-time_offset + num_cols]  # mV, the part of the record on the page
err_uv = 1000 * (ecg_aligned - ecg_true)  # uV
err_median = np.median(np.abs(err_uv))  # uV
err_rms = np.sqrt(np.mean(err_uv ** 2))  # uV
within_50 = 100 * np.mean(np.abs(err_uv) <= 50)  # % of the samples
print(f"error of the digitized ECG: median |error| {err_median:.1f} uV, RMS {err_rms:.1f} uV, "
      f"{within_50:.1f}% of the samples within 50 uV")

fig, ax = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True)
ax[0].plot(t_page, ecg_true, color="0.5", linewidth=3, label="original ECG")
ax[0].plot(t_page, ecg_aligned, "C3", linewidth=1, label="digitized, offsets removed")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("The digitized trace lies on the original ECG")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax[1].plot(t_page, err_uv, "k", linewidth=0.8, label="digitized - original")
ax[1].set_ylabel("error (uV)")
ax[1].set_xlabel("time in the record (s)")
ax[1].set_title("Error: tens of uV, larger only on the steep slopes of the QRS complexes")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
for a in ax:
    a.grid(True)
    a.set_xlim(t_page[0], t_page[-1])
fig.tight_layout()

plt.show()
