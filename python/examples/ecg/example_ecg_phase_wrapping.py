r"""Lagged-product maps of an ECG: smoothed products x(n)x(n+l) versus the lag l, and an outer product.

Two exploratory time-lag pictures of the ECG, from two legacy test scripts whose only comment reads
"function RunningXcorr for ECG phase wrapping analysis":

1. smoothed lagged products (the "RunningXcorr" of the legacy comment): the products $x(n)\, x(n + \ell)$ of the ECG with itself delayed by
   $\ell = 0, \ldots, 1999$ samples (up to 2 s at 1 kHz), each smoothed over time by a short window
   and drawn as an image of lag versus time;
2. the outer product $x(n)\, y(k)$ of 5 s of an ECG and a 0.9 s segment of the same ECG that
   contains one QRS complex.

Background. In OSET the ECG phase (`phase_calculator`) grows linearly from 0 to $2\pi$ between
consecutive R-peaks, so every RR interval, whatever its duration, is wrapped onto one phase cycle.
Periodic component analysis (PiCA; R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel
electrocardiogram decomposition using periodic component analysis", IEEE Trans. Biomed. Eng.,
55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714) uses, in the words of its abstract, "a
phase-wrapping of the RR-interval": OSET's `calculate_time_lags` pairs each sample with the sample of
the same phase one beat later, a lag that changes from beat to beat with the RR interval. These maps
come from that phase-wrapping work: part 1 shows, on this record, that the lag at which two beats
line up is the local RR interval, which changes along the record, so no single fixed lag lines up
all the beats.

Part 2 is exploratory: a template-matching picture in which one beat of the ECG (the segment)
is compared with every sample of the ECG by an outer product. The matrix has rank one and is bright
where the QRS peaks of the ECG meet the QRS peak of the segment.

What to look for: in part 1, the bright spots at the time of each beat and at a lag equal to the
interval to the next beat (0.77 to 0.85 s in this record) or to the beat after it (1.54 to 1.69 s):
they sit on the expected lags RR(n) and RR(n) + RR(n+1) computed from the detected R-peaks, which
change from beat to beat. In part 2, the bright spots where a QRS peak of the ECG meets the QRS peak
of the segment.

Python twin of matlab/examples/ecg/example_ecg_phase_wrapping.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal.windows import hamming

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import filtfilt
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround

# %% [markdown]
# ## Part 1: smoothed lagged products
# 12 s (12000 samples) of the single-lead record `ecg_0001` (fs = 1000 Hz; the amplitude
# units of the sample record are not documented, so amplitudes are in arbitrary units, a.u.). The
# baseline is removed by subtracting a zero-phase lowpass filtered copy (`lp_filter_zero_phase`,
# -3 dB cut-off at 5 Hz), and the result is lowpass filtered (-3 dB cut-off at 50 Hz). The resulting
# band-pass is not a 5 to 50 Hz band: the baseline removal keeps 0.29 of the amplitude at 5 Hz
# (1 - 0.707) and reaches -3 dB at about 12 Hz, and the overall gain peaks at about 0.83 near 25 Hz and
# is within 3 dB of that peak from about 9 to 65 Hz (computed from the impulse responses of the two
# filters at fs = 1000 Hz). In this lead the QRS complexes point downward.
#
# The R-peaks are detected by `peak_det_likelihood` on the whole 20 s of the filtered record (a
# longer record gives the detector more beats to learn from), and those within the 12 s are kept.
# They give the RR intervals, from which the expected lags of the bright spots are drawn on the maps.
#
# For each lag $\ell = m - 1$ ($m = 1, \ldots, 2000$), the products $x(n)\, x(n + \ell)$ are filtered
# forward and backward (`filtfilt`, zero phase) with a 10-sample Hamming window (not normalized to unit
# gain) and padded with $\ell$ zeros at the end. As the window is applied twice, each value averages
# about 19 samples (19 ms), much less than a beat: the map shows the individual products rather than
# an average over beats.
# %%
# Part 1: smoothed lagged products
rec = load_sample("ecg_0001")
fs = rec["fs"]
raw = rec["data"][0]
data = lp_filter_zero_phase(raw - lp_filter_zero_phase(raw, 5 / fs), 50 / fs)
x = data[:12000]
y = data[:12000]
m = np.arange(1, int(mround(fs / 0.5)) + 1)
h = hamming(10)
r1 = np.zeros((len(m), len(x)))
for k, mk in enumerate(m):
    zz = x[:len(x) - mk + 1] * y[mk - 1:]
    r1[k, :len(zz)] = filtfilt(h, [1.0], zz)
r1_sub = r1[::10, ::10]

r_peaks = np.asarray(peak_det_likelihood(data, fs)[2], dtype=int)  # R-peaks of the 20 s (0-based)
r_peaks = r_peaks[r_peaks < len(x)]
t_r = r_peaks / fs  # R-peak times (s)
rr = np.diff(t_r)  # RR intervals (s)
print(f"{len(r_peaks)} R-peaks in the 12 s; RR intervals {rr.min():.3f} to {rr.max():.3f} s; "
      f"two-beat intervals {(rr[:-1] + rr[1:]).min():.3f} to {(rr[:-1] + rr[1:]).max():.3f} s")

# %% [markdown]
# ### The whole map
# (a) The filtered ECG with its R-peaks. (b) The map of the smoothed products versus the time $n/f_s$
# and the lag $\ell/f_s$ (both in s). The products span a large range (they are largest where two
# QRS peaks meet), so the image shows $\sqrt{|r|}$ normalized to its 99.9th percentile (the 0.1 % of
# larger values, the brightest spots, are clipped to 1), which brings out the weaker streaks; the sign
# of the products is discarded. The black triangle at the lower right is the zero padding: there,
# $n + \ell$ is beyond the 12 s. The open circles mark, at each R-peak time
# $t_n$, the expected lags $RR(n) = t_{n+1} - t_n$ (white) and $RR(n) + RR(n+1) = t_{n+2} - t_n$
# (cyan).
#
# What to look for: the bright spots fall on the circles, in two rows near 0.8 s and 1.6 s that are
# not horizontal lines: the lag at which a beat meets the next one follows the RR interval.
# %%
t = np.arange(len(x)) / fs
r = np.sqrt(np.abs(r1))
r = np.minimum(r / np.percentile(r, 99.9), 1.0)  # clipped at the 99.9th percentile
fig, ax = plt.subplots(2, 1, figsize=(14, 7.5), sharex=True, layout="constrained",
                       gridspec_kw={"height_ratios": [1, 2.2]})
ax[0].plot(t, x, "b", lw=0.8, label="filtered ECG")
ax[0].plot(t_r, x[r_peaks], "ro", ms=6, mfc="none", mew=1.5, label="R-peaks (peak_det_likelihood)")
ax[0].set_ylabel("amplitude (a.u.)")
ax[0].set_title("(a) The filtered ECG (lead of ecg_0001) and its R-peaks")
ax[0].legend(loc="lower left", bbox_to_anchor=(0.0, 1.08), ncol=2, frameon=False)
ax[0].margins(y=0.15)
ax[0].grid(True)
im = ax[1].imshow(r, aspect="auto", origin="upper", cmap="hot",
                  extent=[t[0], t[-1], (m[-1] - 1) / fs, (m[0] - 1) / fs])
ax[1].plot(t_r[:-1], rr, "wo", ms=8, mfc="none", mew=1.2, label="RR(n)")
ax[1].plot(t_r[:-2], rr[:-1] + rr[1:], "co", ms=8, mfc="none", mew=1.2, label="RR(n) + RR(n+1)")
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("lag (s)")
ax[1].set_title("(b) Smoothed lagged products $\\sqrt{|r(n, \\ell)|}$ with the expected lags")
ax[1].legend(loc="upper right", ncol=2, facecolor="0.85")
fig.colorbar(im, ax=ax[1], label="$\\sqrt{|r|}$ / 99.9th percentile (dimensionless)", shrink=0.9)
fig.suptitle("The lag at which beats line up follows the RR interval", fontsize=14)

# %% [markdown]
# The two rows of bright spots are the products of each QRS peak with the next one and with the one
# after it; the lags printed above (0.77 to 0.85 s and 1.54 to 1.69 s) are where they sit.
#
# ### A zoom on four beats
# The map between 2 and 5.5 s and for lags of 0.6 to 1.8 s, with the same circles, and with the
# lines of constant $n + \ell = t_k$ (dashed grey, slope -1) through the later R-peaks $t_k$: along
# such a line the delayed sample $x(n + \ell)$ stays on the QRS peak of beat $k$, and the products
# form the diagonal streaks of the map; the faint vertical lines at the R-peak times are the products
# with the QRS peak at $n$ itself.
#
# What to look for: each bright spot is where a vertical line (the QRS at $n$) crosses a diagonal
# streak (the QRS at $n + \ell$), exactly at the expected lag.
# %%
zoom_t, zoom_lag = (2.0, 5.5), (0.6, 1.8)
fig, ax = plt.subplots(figsize=(14, 5.5), layout="constrained")
im = ax.imshow(r, aspect="auto", origin="upper", cmap="hot",
               extent=[t[0], t[-1], (m[-1] - 1) / fs, (m[0] - 1) / fs])
for tk in t_r:
    ax.plot([tk - zoom_lag[1], tk - zoom_lag[0]], [zoom_lag[1], zoom_lag[0]], color="0.7", ls="--", lw=0.8)
ax.plot([], [], color="0.7", ls="--", lw=0.8, label="n + lag = an R-peak time")
ax.plot(t_r[:-1], rr, "wo", ms=12, mfc="none", mew=1.5, label="RR(n)")
ax.plot(t_r[:-2], rr[:-1] + rr[1:], "co", ms=12, mfc="none", mew=1.5, label="RR(n) + RR(n+1)")
ax.set_xlim(zoom_t)
ax.set_ylim(zoom_lag[1], zoom_lag[0])
ax.set_xlabel("time (s)")
ax.set_ylabel("lag (s)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False)
fig.colorbar(im, ax=ax, label="$\\sqrt{|r|}$ / 99.9th percentile (dimensionless)")
ax.set_title("Zoom: the bright spots are where a beat meets the next beats, at lags RR(n) and RR(n) + RR(n+1)")

# %% [markdown]
# The spots move up and down with the RR interval: a fixed-lag (time-domain) periodicity measure
# would line up only some of the beats, which is why PiCA pairs the samples by their cardiac phase
# instead (phase wrapping).
#
# ## Part 2: outer product of an ECG and one of its segments
# The first 5 s of the record `ecg_0002` (fs = 1000 Hz, inferred for the legacy file as its sample
# record description states; amplitude units not documented, a.u.), filtered as in part 1, and the
# segment $y$ of samples 601 to 1500 (0.6 to 1.5 s), which contains one QRS complex (its QRS peak is
# about 0.45 s into the segment). The R-peaks are detected by `peak_det_likelihood` on the whole 20 s
# of the filtered record. The matrix $r(n, k) = x(n)\, y(k)$ (5000 x 900) is the segment $y$ multiplied
# by every sample $x(n)$, so it has rank one: it holds nothing beyond $x$ and $y$, and its pattern
# repeats at every beat because $x$ does.
# %%
# Part 2: outer product of an ECG and one of its segments
rec = load_sample("ecg_0002")
fs = rec["fs"]
raw = rec["data"][0]
data = lp_filter_zero_phase(raw - lp_filter_zero_phase(raw, 5 / fs), 50 / fs)
x = data[:5000]
y = data[600:1500]
r2 = np.outer(x, y)
r2_sub = r2[::10, ::10]
r_peaks2 = np.asarray(peak_det_likelihood(data, fs)[2], dtype=int)
r_peaks2 = r_peaks2[r_peaks2 < len(x)]
k_qrs = int(np.argmin(y))  # QRS peak of the segment (downward)
print("R-peaks of the 5 s (s):", np.round(r_peaks2 / fs, 3), f"; QRS peak of the segment at {k_qrs / fs:.3f} s into it")

# %% [markdown]
# (a) The 5 s of ECG with its R-peaks and the segment $y$ shaded. (b) The outer product, with the
# time of $x$ (s) horizontally and the time within the segment (s) vertically, in a diverging colour
# scale centred on zero (red positive, blue negative, in a.u.$^2$), clipped at a quarter of the
# largest value so that the weaker products (the P and T waves, the QRS of the segment against the
# whole of $x$) are visible; the QRS-QRS products saturate. The dotted line is the row of the
# segment's QRS peak. (c) A zoom on one beat of $x$ (0.9 to 1.25 s) and the QRS of the segment.
#
# What to look for: the largest positive values (dark red) are at the R-peaks of $x$ on the row of the
# segment's QRS peak: both deflections are negative, so their product is positive. Every column is the
# segment scaled by $x(n)$, and the whole pattern repeats at every beat.
# %%
t2 = np.arange(len(x)) / fs
tk = np.arange(len(y)) / fs
fig = plt.figure(figsize=(14, 8), layout="constrained")
gs = fig.add_gridspec(2, 3, height_ratios=[1, 2])
ax = [fig.add_subplot(gs[0, :2]), None, None]
ax[1] = fig.add_subplot(gs[1, :2], sharex=ax[0])
ax[2] = fig.add_subplot(gs[1, 2])
ax[0].plot(t2, x, "b", lw=0.8, label="filtered ECG x")
ax[0].axvspan(600 / fs, 1500 / fs, color="orange", alpha=0.25, label="segment y (0.6-1.5 s)")
ax[0].plot(r_peaks2 / fs, x[r_peaks2], "ro", ms=6, mfc="none", mew=1.5, label="R-peaks (peak_det_likelihood)")
ax[0].set_ylabel("amplitude (a.u.)")
ax[0].set_title("(a) 5 s of ecg_0002, its R-peaks and the segment y")
ax[0].legend(loc="lower left", bbox_to_anchor=(0.0, 1.08), ncol=3, frameon=False)
ax[0].margins(y=0.15)
ax[0].grid(True)
lim = 0.25 * np.abs(r2).max()  # colour scale clipped at a quarter of the largest product
for a in ax[1:]:
    im = a.imshow(r2.T, aspect="auto", origin="upper", cmap="RdBu_r", vmin=-lim, vmax=lim,
                  extent=[t2[0], t2[-1], tk[-1], tk[0]])
    a.axhline(k_qrs / fs, color="k", ls=":", lw=1, label="QRS peak of the segment")
    a.set_xlabel("time of x (s)")
    a.set_ylabel("time within y (s)")
ax[1].set_title("(b) Outer product $x(n)\\,y(k)$")
ax[1].legend(loc="lower left", bbox_to_anchor=(0.0, 1.06), frameon=False)
ax[2].set_xlim(0.9, 1.25)
ax[2].set_ylim(0.55, 0.35)
ax[2].set_title("(c) Zoom: one beat of x, the QRS of y")
fig.colorbar(im, ax=ax[2], label="x(n) y(k) (a.u.$^2$)", extend="both")
fig.suptitle("Outer product of an ECG with one of its beats: bright where the QRS peaks meet", fontsize=14)
plt.show()

# %% [markdown]
# The outer product is a template-matching picture without any averaging: its largest values mark
# the beats of $x$ that resemble the segment's QRS, at the R-peak times listed above. In (c), the
# cross of alternating signs is the QRS of $x$ (along the columns) times the QRS of $y$ (along the
# rows): the product of two waveforms, which is all a rank-one matrix can hold.
