"""Sample statistics, sliding-window signal parameters, scaling, saturation and warping of an ECG.

A tour of small signal-analysis tools on one ECG lead: robust and higher-order statistics (skew,
mean_percentile), the sliding-window amplitude and spectral moments (instantaneous_signal_params),
amplitude scaling and rounding (approximate_quantizer, mround, double_to_binary), soft saturation
(saturation_tanh), time warping (linear_warp) and the self-similarity of a signal at given lags
(masked_lag_correlation).

Simple summaries of a signal are often the first step of an analysis: its skewness tells whether the
peaks stand out on one side of the baseline, a trimmed mean gives a level that ignores the
extremes, and sliding-window parameters (amplitude, mean frequency, bandwidth, kurtosis) follow how
the signal changes over time. The example also scales the signal to [-1, 1] before quantization,
limits its large samples smoothly, warps one beat to another length and measures how similar the
signal is to itself one beat later.

What to look for: the negative skewness of this lead, whose QRS complexes point downwards; the mean
frequency of the sliding window, which drops to about 10 Hz at every R peak (marked; the QRS energy
lies at lower frequencies than the noise between the beats, around 30 Hz); the window kurtosis,
whose largest values come from short noise spikes between the beats rather than from the QRS
complexes; and the positive correlation at the beat period (none at half of it). Try other window
lengths and lags.

Python twin of matlab/examples/generic/example_signal_statistics.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal.windows import hamming

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase, saturation_tanh
from oset.generic.quantization import approximate_quantizer, double_to_binary, mround
from oset.generic.resampling import linear_warp
from oset.generic.statistics import masked_lag_correlation, mean_percentile, skew
from oset.generic.time_frequency import instantaneous_signal_params

# %% [markdown]
# ## Data
# The first 5 s of the single-lead ECG ecg_0001 (fs = 1 kHz; amplitude units not documented, written
# "a.u." below). Its baseline wander, estimated by a zero-phase lowpass filter at 1 Hz, is removed
# first, so that the statistics describe the ECG waves rather than the drift.
# %%
rec = load_sample("ecg_0001")
fs = rec["fs"]  # Hz
duration = 5  # s: a few beats are enough for these summaries
x = rec["data"][0, :round(duration * fs)]
fc_baseline = 1.0  # Hz: below the ECG waves, above the drift
x = x - lp_filter_zero_phase(x, fc_baseline / fs)
t = np.arange(len(x)) / fs  # s

# %% [markdown]
# ## Skewness and trimmed mean
# skew returns the skewness (third standardized moment), the mean and the standard deviation of each
# row. mean_percentile averages the samples between two percentiles of each column: here between the
# 5th and the 95th percentile, which discards the R peaks and the deepest troughs. The histogram of
# the samples (logarithmic count axis, so that the few samples of the tails are visible) shows the
# long left tail of the downward QRS complexes that makes the skewness negative.
# %%
skw, m, sd = skew(x)
print(f"skew {np.ravel(skw)[0]:.3f}, mean {np.ravel(m)[0]:.4f} a.u., std {np.ravel(sd)[0]:.4f} a.u.")
lower_pct, upper_pct = 5, 95  # percent: trim the 5% tails on each side
trimmed = np.ravel(mean_percentile(x[:, None], lower_pct, upper_pct))[0]
print(f"mean between the {lower_pct}th and {upper_pct}th percentiles: {trimmed:.4f} a.u.")
plt.figure(figsize=(10, 4.6))
plt.hist(x, bins=100, color="0.6", label="samples")
plt.axvline(np.ravel(m)[0], color="r", lw=1.5, label="mean")
plt.axvline(np.median(x), color="g", ls="--", lw=1.5, label="median")
plt.axvline(trimmed, color="b", ls=":", lw=2, label="5-95% trimmed mean")
plt.yscale("log"); plt.grid(True)
plt.xlabel("amplitude (a.u.)"); plt.ylabel("number of samples"); plt.legend(loc="upper left")
plt.title(f"Distribution of the ECG samples: the long left tail (QRS complexes) gives a skewness of "
          f"{np.ravel(skw)[0]:.2f}")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Sliding-window parameters
# instantaneous_signal_params slides a 101-sample (101 ms) Hamming window over the signal (centred
# windows: flag 1, non-causal) and returns, per sample, the RMS amplitude, the mean frequency and
# bandwidth of the window's spectrum, and the time-domain skewness and kurtosis. The threshold 0
# computes the spectral features for every window. The R peaks are detected by peak_det_likelihood
# (the consensus peaks), with a downward polarity (PEAK_SIGN 'NEG': the QRS complexes of this lead
# point down) and a candidate window of +-300 ms (min_peak_distance; the beats of this record are
# about 0.8 s apart), so that the T waves are not taken for beats.
#
# What to look for: the first 2.5 s, with the R peaks marked (dots on the ECG, dotted lines in every
# panel). The RMS envelope rises at every QRS complex; the mean frequency drops to about 10 Hz at
# every R peak (the printed values), against a median of about 30 Hz (it also dips on the slower P and
# T waves, and is zero over the first half window, 50 ms); the kurtosis stays near 3.5 on the QRS complexes, which fill a good part of the window,
# and its largest values (up to about 8 over the 5 s) are in windows between the beats that contain a
# few short noise spikes: kurtosis measures how much a few samples stand out of the rest of the window.
# %%
wlen = 101  # samples: about one QRS duration at 1 kHz
amp_threshold = 0.0  # a.u.: no window is skipped
A, f0, bw, _, _, kurt, _, _ = instantaneous_signal_params(x, fs, wlen, hamming(wlen), amp_threshold, 1)
A, f0, bw, kurt = (np.ravel(v) for v in (A, f0, bw, kurt))
f0, bw = np.real(f0), np.real(bw)
peak_params = {"PEAK_SIGN": "NEG", "min_peak_distance": 0.3}  # s: downward QRS, beats about 0.8 s apart
r_idx = np.asarray(peak_det_likelihood(x, fs, peak_params)[2], dtype=int)  # 0-based R peaks
k_max = int(np.argmax(kurt))
d_r = np.min(np.abs(r_idx - k_max)) / fs  # s: distance of the largest kurtosis to the nearest R peak
print(f"{len(r_idx)} R peaks; mean frequency at the R peaks: {np.array2string(f0[r_idx], precision=1)} Hz, "
      f"median over the record {np.median(f0):.1f} Hz; median bandwidth {np.median(bw):.1f} Hz")
print(f"kurtosis at the R peaks: {np.array2string(kurt[r_idx], precision=1)}; largest kurtosis {kurt[k_max]:.1f} "
      f"at {k_max / fs:.2f} s, {d_r:.2f} s from the nearest R peak")
t_win = 2.5  # s: the window shown
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(14, 8.4), layout="constrained")
ax[0].plot(t, x, color="C0", lw=0.8, label="ECG")
ax[0].plot(t, A, color="C1", lw=1.5, label="RMS envelope")
ax[0].plot(t[r_idx], x[r_idx], "o", color="C3", label="R peaks (peak_det_likelihood)")
ax[0].set_ylabel("ECG (a.u.)")
ax[0].set_title("ECG and its RMS envelope (101 ms Hamming window): the envelope rises at every QRS complex",
                fontsize=10)
ax[1].plot(t, f0, color="C0", label="mean frequency")
ax[1].plot(t, bw, color="C2", lw=0.8, label="bandwidth")
ax[1].set_ylabel("frequency (Hz)")
ax[1].set_title("Spectral moments of each window: the mean frequency drops to about 10 Hz at every R peak",
                fontsize=10)
ax[2].plot(t, kurt, color="C4", label="kurtosis")
ax[2].axhline(3, color="0.4", ls="--", lw=1, label="3 (Gaussian)")
ax[2].set_ylabel("kurtosis")
ax[2].set_xlabel("time (s)")
ax[2].set_title("Kurtosis of each window: near 3.5 on the QRS complexes, peaks on short noise spikes between "
                "the beats", fontsize=10)
for a in ax:
    for r_ in r_idx:
        a.axvline(r_ / fs, color="C3", ls=":", lw=1)
    a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
    a.grid(True)
ax[0].set_xlim(0, t_win)
plt.show()

# %% [markdown]
# ## Scaling, rounding and the bits of a number
# approximate_quantizer removes a bias (here the median) and divides by the largest absolute value,
# so that the result spans [-1, 1], ready for uniform quantization. mround rounds halves away from
# zero (as MATLAB's round, and unlike Python's round, which rounds halves to even): 50 ms at 250 Hz
# is 12.5 samples, rounded to 13. double_to_binary shows the IEEE 754 fields of a number.
# %%
q, gain, bias = approximate_quantizer(x, "max", "median")
print(f"approximate_quantizer: gain {gain:.4f} a.u., bias {bias:.4f} a.u., range [{q.min():.2f}, {q.max():.2f}]")
print(f"50 ms at 250 Hz: {int(mround(0.05 * 250))} samples (mround)")
sgn, expo, mant = double_to_binary(float(x[0]), "double")
print(f"IEEE 754 fields of the first sample: sign {int(np.ravel(sgn)[0])}, exponent {int(np.ravel(expo)[0])}, "
      f"mantissa {float(np.ravel(mant)[0]):.6f}")

# %% [markdown]
# ## Soft saturation
# saturation_tanh maps each sample through alpha*tanh(x/alpha), with alpha twice the standard
# deviation of the signal: the small samples pass unchanged and the QRS troughs are compressed
# smoothly towards -alpha (dashed lines: +-alpha), never beyond it.
# %%
k_sigma = 2  # number of standard deviations of the saturation level
y_sat = np.ravel(saturation_tanh(x, k_sigma))
print(f"saturation_tanh: largest |y| {np.max(np.abs(y_sat)):.4f} a.u. (alpha = {k_sigma * np.std(x, ddof=1):.4f} a.u.)")
alpha = k_sigma * np.std(x, ddof=1)  # a.u.: the saturation level
plt.figure(figsize=(14, 4.4))
plt.plot(t, x, "k", lw=1, label="ECG"); plt.plot(t, y_sat, lw=1, label="saturation_tanh (2 SD)")
plt.axhline(alpha, color="0.5", ls="--", label="+-alpha"); plt.axhline(-alpha, color="0.5", ls="--")
plt.xlim(0, 2.5); plt.grid(True); plt.legend(loc="lower right"); plt.xlabel("time (s)"); plt.ylabel("ECG (a.u.)")
plt.title("Soft saturation: the QRS troughs are compressed towards -alpha, the P and T waves pass unchanged")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Linear time warping
# linear_warp stretches or compresses a segment to a given number of samples by linear interpolation,
# keeping its first and last samples: one 800-sample segment (about one beat) is brought to 600
# samples. On a normalized time axis (0 at the first sample, 1 at the last) the two curves overlap:
# the shape is kept, only the number of samples changes.
# %%
beat = x[100:900]
L = 600  # samples: the target length
w = np.ravel(linear_warp(beat, L))
print(f"linear_warp: {len(beat)} -> {len(w)} samples, end points {w[0]:.4f} {w[-1]:.4f} a.u.")
plt.figure(figsize=(14, 4.4))
plt.plot(np.linspace(0, 1, len(beat)), beat, lw=2, label="segment (800 samples)")
plt.plot(np.linspace(0, 1, L), w, "o", ms=2, label="linear_warp (600 samples)")
plt.grid(True); plt.legend(loc="lower right")
plt.xlabel("normalized time (0: first sample, 1: last sample)"); plt.ylabel("ECG (a.u.)")
plt.title("Linear time warping: the same waveform on 800 and on 600 samples")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Self-similarity at given lags
# masked_lag_correlation band-passes the signal (1-20 Hz) and correlates it with itself shifted by
# each lag, searching within 8% of the lag: a quasi-periodic ECG resembles itself one beat period
# later, not half a beat later. The beat period is estimated from the autocorrelation of the
# mean-removed signal (figure): its largest value beyond 300 ms, the shortest plausible beat period.
# %%
xc = x - np.mean(x)
max_lag = round(1.5 * fs)  # lags up to 1.5 s, longer than any beat period
r = np.correlate(xc, xc, "full")[len(xc) - 1:len(xc) + max_lag]
r = r / r[0]  # MATLAB's xcorr(..., 'coeff')
min_lag = round(0.3 * fs)  # samples: 300 ms, the shortest plausible beat period
period = min_lag + int(np.argmax(r[min_lag:]))  # samples
lags = np.array([period, period / 2])  # one beat and half a beat
band_hz = (1.0, 20.0)  # Hz: the band of the P, QRS and T waves
c, best = masked_lag_correlation(x, fs, lags, band_hz=band_hz)
print(f"beat period {period} samples ({period / fs:.3f} s)")
for lag, ci, bi in zip(lags, np.ravel(c), np.ravel(best)):
    print(f"lag {lag:7.1f} samples: correlation {ci:+.3f} (found at {bi:.0f})")
plt.figure(figsize=(14, 4.4))
plt.plot(np.arange(len(r)) / fs, r)
plt.axvline(period / fs, color="r", ls="--", label="one beat")
plt.axvline(period / (2 * fs), color="g", ls="--", label="half a beat")
plt.axvline(min_lag / fs, color="k", ls=":", label="300 ms")
plt.grid(True); plt.xlabel("lag (s)"); plt.ylabel("autocorrelation"); plt.legend(loc="upper right")
plt.title(f"Autocorrelation of the ECG: its peak beyond 300 ms gives the beat period ({period / fs:.3f} s)")
plt.tight_layout()
plt.show()
