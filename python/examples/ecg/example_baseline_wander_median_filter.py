"""Baseline wander removal with sliding median filters vs a DFT highpass (DaISy fetal ECG).

Sliding median filters are robust baseline estimators: the median of a window longer than the QRS
complex ignores the complex and follows the slower baseline. This legacy example compares, on the
DaISy maternal-fetal recording (fs = 250 Hz):

* a median over 200 samples (0.8 s), a median over 100 samples (0.4 s);
* a median over 100 samples (0.4 s) followed by a median over 300 samples (1.2 s) of its output
  (smoother);
* a DFT-domain highpass filter (the DC bin and the bins below 0.4 Hz set to zero).

The baseline estimate of each method is the ECG minus its corrected output. The DaISy record has
little baseline wander, so a known synthetic drift is added to one channel at the end to measure
the error of each estimate.

What to look for: the median estimates ignore the QRS complexes and follow a fast baseline change
that the DFT highpass smooths out; the cascade of two medians is the smoothest of the medians but
cannot follow a drift faster than its 1.2 s window; the medians are zero at the first and last
0.2-0.4 s (no full window there); and the DFT highpass removes only the drift below 0.4 Hz.

Python twin of matlab/examples/ecg/example_baseline_wander_median_filter.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample


def median_baselines(x, flen0, flen, flen3):
    """Baseline estimates of one channel x: median over 2 flen0 samples, median over 2 flen samples,
    and the median over 2 flen3 samples of the latter (the legacy windows; zero where the first two
    windows do not fit in the record)."""
    n = len(x)
    xd, xd2, xd3 = np.zeros(n), np.zeros(n), np.zeros(n)
    for j in range(flen0, n - flen0 + 1):  # MATLAB j = 1+flen0 : n-flen0+1
        xd[j] = np.median(x[j - flen0:j + flen0])
    for j in range(flen, n - flen + 1):
        xd2[j] = np.median(x[j - flen:j + flen])
    for j in range(n):
        xd3[j] = np.median(xd2[max(j - flen3, 0):min(j + flen3, n)])
    return xd, xd2, xd3


def dft_highpass(x, fs, fc):
    """DFT highpass along the last axis: the DC bin and the bins below fc (Hz) set to zero."""
    n = x.shape[-1]
    S = np.fft.fft(x, n, axis=-1)
    S[..., 0] = 0
    k1 = np.arange(2, int(np.ceil(fc * n / fs)) + 1)
    S[..., k1 - 1] = 0
    S[..., n - k1 + 1] = 0
    return np.real(np.fft.ifft(S, n, axis=-1))


# %% [markdown]
# ## Data
# The DaISy cutaneous recording (sample record fetal_ecg_0001): 8 channels, 10 s at 250 Hz,
# channels 1-5 abdominal and 6-8 thoracic; the units of the record are not documented, so the
# amplitudes are in arbitrary units (a.u.). Two channels are shown: channel 4 (abdominal, maternal
# and fetal ECG) and channel 7 (thoracic, maternal ECG).
# %%
rec = load_sample("fetal_ecg_0001")
data = rec["data"]
fs = rec["fs"]  # 2026: the sampling frequency of the record (the legacy example used 500 Hz)
n_ch, datalen = data.shape
t = np.arange(datalen) / fs
shown = [3, 6]  # channels 4 and 7 (0-based)

# %% [markdown]
# ## Sliding median filters and DFT highpass
# The window half-lengths are the legacy ones, in samples at 250 Hz: 100 (a 0.8 s window), 50 (0.4 s)
# and 150 (1.2 s, applied to the output of the 0.4 s median). The DFT highpass cut-off is 0.4 Hz
# (here the DC bin and the bins at 0.1 to 0.4 Hz, as the DFT resolution of 10 s is 0.1 Hz).
# %%
flen0, flen, flen3 = 100, 50, 150  # window half-lengths (samples)
fc = 0.4  # DFT highpass cut-off (Hz)
sdn, sdn2, sdn3, bl = (np.zeros_like(data) for _ in range(4))
for i in range(n_ch):
    xd, xd2, xd3 = median_baselines(data[i], flen0, flen, flen3)
    sdn[i], sdn2[i], sdn3[i], bl[i] = data[i] - xd, data[i] - xd2, data[i] - xd3, xd3
sdn5 = dft_highpass(data, fs, fc)

estimates = {"median 0.8 s": data - sdn, "median 0.4 s": data - sdn2,
             "median 0.4 s then 1.2 s": bl, "DFT highpass 0.4 Hz": data - sdn5}
styles = {"median 0.8 s": ("r", 1.5), "median 0.4 s": ("g", 1.5), "median 0.4 s then 1.2 s": ("m", 2.0),
          "DFT highpass 0.4 Hz": ("c", 2.0)}

# %% [markdown]
# ## The baseline estimates over the whole record
# Each channel with the four baseline estimates (not the corrected ECG): what each method would
# subtract.
#
# What to look for: on this record the baseline varies little (a fraction of the QRS amplitude);
# the medians are zero over the first and last 0.2 or 0.4 s, where their window does not fit; the
# single medians wiggle with the P and T waves, while the cascaded median and the DFT estimate are
# smooth.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
for a, i in zip(ax, shown):
    a.plot(t, data[i], color="0.6", lw=0.8, label="ECG")
    for name, est in estimates.items():
        a.plot(t, est[i], styles[name][0], lw=styles[name][1], label=name)
    a.set_ylabel("amplitude (a.u.)")
    a.set_title(f"Channel {i + 1} ({'abdominal' if i < 5 else 'thoracic'})")
    a.grid(True)
    a.margins(x=0)
ax[0].legend(loc="lower left", bbox_to_anchor=(0, 1.1), ncol=5, frameon=False)
ax[1].set_xlabel("time (s)")
fig.suptitle("Baseline estimates of the four methods (DaISy record, 10 s)", fontsize=13)

# %% [markdown]
# ## Zoom on three beats
# Channel 4 between 3 and 5.5 s, where the baseline rises by about 8 a.u. within half a second:
# (a) the ECG and the baseline estimates, with a narrower amplitude range so that the estimates are
# visible (the QRS complexes are clipped); (b) the corrected ECG (ECG minus the estimate) of the
# cascaded median and of the DFT highpass.
#
# What to look for: in (a) the three medians follow the rise near 4.3 s within a fraction of a
# second, the single medians with small steps and wiggles, while the DFT estimate (a sum of
# sinusoids below 0.4 Hz) rises slowly over about 1.5 s; in (b) the ECG corrected by the DFT
# highpass is therefore offset by a few a.u. after the rise (4.3 to 5 s), and that of the cascaded
# median is not.
# %%
i = 3
zoom = (t >= 3) & (t <= 5.5)
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
ax[0].plot(t[zoom], data[i, zoom], color="0.6", lw=1, label="ECG")
for name, est in estimates.items():
    ax[0].plot(t[zoom], est[i, zoom], styles[name][0], lw=styles[name][1], label=name)
lo, hi = np.percentile(data[i, zoom], [5, 95])
ax[0].set_ylim(lo - 0.5 * (hi - lo), hi + 0.5 * (hi - lo))
ax[0].set_title("(a) ECG (QRS complexes clipped) and the baseline estimates")
ax[0].legend(loc="lower left", bbox_to_anchor=(0, 1.1), ncol=5, frameon=False)
ax[1].plot(t[zoom], sdn3[i, zoom], "m", lw=1.2, label="ECG minus median 0.4 s then 1.2 s")
ax[1].plot(t[zoom], sdn5[i, zoom], "c", lw=1.2, label="DFT highpass 0.4 Hz output")
ax[1].axhline(0, color="k", lw=0.8, ls=":")
ax[1].set_title("(b) Corrected ECG")
ax[1].legend(loc="upper right", ncol=2)
ax[1].set_xlabel("time (s)")
for a in ax:
    a.set_ylabel("amplitude (a.u.)")
    a.grid(True)

# %% [markdown]
# A median of a window longer than the QRS complex follows a baseline step as soon as more than half
# of its window is past the step; a lowpass (here the DFT highpass, a lowpass baseline estimate)
# spreads the step over its impulse response.
#
# ## A known synthetic drift
# To measure the errors, a known drift is added to the corrected channel 7 of the cascaded median
# (used here as a nearly drift-free ECG): a 0.15 Hz and a 0.6 Hz sinusoid, of amplitudes 0.5 and
# 0.25 times the standard deviation of the channel (a slow drift and a respiration-like one). Each
# method is applied to the sum, and its baseline estimate is compared with the added drift; the RMS
# errors exclude the first and last 0.6 s, where the medians are undefined.
#
# What to look for: the DFT highpass removes the 0.15 Hz drift but keeps the 0.6 Hz one (above its
# 0.4 Hz cut-off), so its error is a 0.6 Hz sinusoid; the medians follow the slow drift, and their
# errors grow with their window length: the 1.2 s window of the cascade averages out much of the
# 0.6 Hz drift (it is close to its period of 1.7 s), while the 0.4 s median follows it, at the cost
# of a wiggly error from the waves of the ECG.
# %%
clean = sdn3[6]
drift = np.std(clean, ddof=1) * (0.5 * np.sin(2 * np.pi * 0.15 * t) + 0.25 * np.sin(2 * np.pi * 0.6 * t + 1))
x_syn = clean + drift
m1, m2, m3 = median_baselines(x_syn, flen0, flen, flen3)
est_syn = {"median 0.8 s": m1, "median 0.4 s": m2, "median 0.4 s then 1.2 s": m3,
           "DFT highpass 0.4 Hz": x_syn - dft_highpass(x_syn, fs, fc)}
inner = (t >= 0.6) & (t <= t[-1] - 0.6)
rms_err = {name: np.sqrt(np.mean((est - drift)[inner] ** 2)) for name, est in est_syn.items()}
for name, e in rms_err.items():
    print(f"{name:25s} RMS error of the drift estimate {e:7.2f} a.u. ({100 * e / np.std(drift, ddof=1):5.1f} % of the "
          "drift SD)")

fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
ax[0].plot(t, x_syn, color="0.6", lw=0.8, label="ECG + drift")
ax[0].plot(t, drift, "k", lw=2.5, label="added drift (truth)")
for name, est in est_syn.items():
    ax[0].plot(t, est, styles[name][0], lw=styles[name][1], label=name)
lo, hi = np.percentile(x_syn, [1, 90])
ax[0].set_ylim(lo - 0.5 * (hi - lo), hi + 0.5 * (hi - lo))
ax[0].set_title("(a) ECG with a known drift (R-peaks clipped), the drift and its estimates")
ax[0].legend(loc="lower left", bbox_to_anchor=(0, 1.1), ncol=6, frameon=False)
for name, est in est_syn.items():
    ax[1].plot(t, est - drift, styles[name][0], lw=1.2, label=f"{name}: RMS {rms_err[name]:.1f} a.u.")
ax[1].axvspan(0, 0.6, color="0.9")
ax[1].axvspan(t[-1] - 0.6, t[-1], color="0.9")
ax[1].set_title("(b) Error of each estimate (estimate minus drift; shaded: excluded from the RMS)")
ax[1].legend(loc="upper center", ncol=4, fontsize=9)
ax[1].set_xlabel("time (s)")
for a in ax:
    a.set_ylabel("amplitude (a.u.)")
    a.grid(True)
    a.margins(x=0)
plt.show()

# %% [markdown]
# The printed RMS errors rank the methods for this drift: the 0.4 s median first, then the 0.8 s
# median, the cascade and the DFT highpass. The ranking depends on the drift: a smoother estimator
# (the cascade, a lower cut-off) is better for slow drifts and worse for fast ones (e.g.
# respiration), and a shorter median window leaks more of the ECG waves into the estimate. In the
# shaded edges the medians are zero (no full window), so their error there is the drift itself.
