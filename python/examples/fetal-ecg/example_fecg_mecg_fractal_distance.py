r"""Lag-distance (AMDF-like) periodicity analysis of maternal and fetal ECG: where the beat intervals show.

**What is measured.** A quasi-periodic signal resembles itself one period later. The average
magnitude difference function (AMDF), $D(\delta) = \mathrm{mean}_n\,|x(n) - x(n+\delta)|$, measures
how far the signal is from its copy shifted by $\delta$ samples: it dips at the period and at its
multiples. The AMDF is a classic period detector (pitch detection in speech); unlike the
autocorrelation, whose peaks mark the same lags, it needs no multiplication and is less dominated by
the largest waves, but both are lag-domain views of the same periodicity.

**The legacy curve.** The legacy script (2006, titled "test fetal ECG fractal dimension
calculation"; it estimates no fractal dimension) computes a variant,
$C(\delta) = \mathrm{mean}\,|x(m) - x(n)|$ over all pairs of samples with $n - m = \delta, 2\delta,
3\delta, \ldots$ (every positive multiple of the lag). Averaging over all multiples blurs the curve:
on the DaISy abdominal channel 3 it only moves between about 8.8 and 10.1, with shallow dips.
$C(\delta)$ is kept here next to the AMDF, which uses the single lag $\delta$.

**The test.** A maternal-fetal abdominal mixture holds two periods: the maternal beat interval
(about 0.74 s here) and the fetal one (about 0.45 s). The maternal ECG is much larger, so it
dominates the lag curves; once it is cancelled, the fetal period should appear. The example
computes the maternal and fetal R-peaks with OSET's detectors and draws their median RR intervals
(and multiples) on the curves of three signals: (a) a thoracic channel (maternal only), (b) the
abdominal mixture, and (c) the abdominal channel after maternal ECG cancellation.

What to look for: in (a) and (b), the deep dip at the maternal RR and nothing at the fetal RR; in
(c), the maternal dip almost disappears and dips at the fetal RR and its multiples emerge. The
DaISy description does not state the amplitude units (a.u.).

Python twin of matlab/examples/fetal-ecg/example_fecg_mecg_fractal_distance.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic import event_canceller, event_stacker, robust_weighted_average
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data and R-peaks
# The DaISy recording (8 channels, 250 Hz, 10 s): channels 1-5 are abdominal and 6-8 thoracic.
#
# - Maternal R-peaks: `peak_det_likelihood` on the thoracic channel 8 (maternal ECG only), after
#   baseline wander removal (zero-phase lowpass at 0.7 Hz subtracted); `filter_type` 'WAVELET' (the
#   QRS-band wavelet details, the detector's filter for raw ECG) and `PEAK_SIGN` 'AUTO' (the R-peak
#   polarity is taken from the data).
# - Maternal ECG cancellation: the robust average maternal beat of abdominal channel 3 (a window of
#   0.6 s centred on the R-peaks, shorter than the maternal RR intervals) is subtracted at every
#   maternal R-peak (`event_stacker`, `robust_weighted_average`, `event_canceller`).
# - Fetal R-peaks: `peak_det_likelihood` on the fetal independent component of the recording (JADE
#   component 8, as in example_fecg_additional_phase_channel), where the fetal beats are clear;
#   `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats cannot fall
#   in one window; the default, 0.2 s, is set for adult heart rates).
# %%
rec = load_sample("fetal_ecg_0001")
fs = rec["fs"]
t = np.arange(rec["data"].shape[1]) / fs
data = rec["data"][2]  # abdominal channel 3 (the legacy signal)
thor = rec["data"][7] - lp_filter_zero_phase(rec["data"][7], 0.7 / fs)
_, _, mpeaks, _ = peak_det_likelihood(thor, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO"})
abd = data - lp_filter_zero_phase(data, 0.7 / fs)
stacked, _ = event_stacker(abd, mpeaks, 2 * round(0.3 * fs) + 1)
residual = event_canceller(abd, robust_weighted_average(stacked)[0], mpeaks)
fic = (jade_r(rec["data"]) @ rec["data"])[7]  # fetal independent component
_, _, fpeaks, _ = peak_det_likelihood(fic, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO",
                                                "min_peak_distance": 0.15})
rr_m = np.median(np.diff(mpeaks)) / fs
rr_f = np.median(np.diff(fpeaks)) / fs
print(f"Maternal: {len(mpeaks)} R-peaks, median RR {1000 * rr_m:.0f} ms; "
      f"fetal: {len(fpeaks)} R-peaks, median RR {1000 * rr_f:.0f} ms")

# %% [markdown]
# ## The three signals
# **Figure: the three signals, 0 to 4 s, with the maternal (red) and fetal (green) R-peaks.** The
# thoracic channel has only maternal beats; in the abdominal mixture the fetal beats are small
# deflections between the large maternal ones; after cancellation the fetal beats dominate.
# %%
signals = {"(a) thoracic channel 8": thor, "(b) abdominal channel 3": data,
           "(c) channel 3, maternal ECG cancelled": residual}
z = t <= 4
m, f = mpeaks[t[mpeaks] <= 4], fpeaks[t[fpeaks] <= 4]
fig, axs = plt.subplots(3, 1, figsize=(14, 8), sharex=True)
for ax, (name, x) in zip(axs, signals.items()):
    ax.plot(t[z], x[z], "k", linewidth=0.8)
    ax.plot(t[m], x[m], "v", color="tab:red", markersize=8, label="maternal R-peaks")
    ax.plot(t[f], x[f], "^", color="tab:green", markersize=7, label="fetal R-peaks")
    ax.set_title(name)
    ax.set_ylabel("amplitude (a.u.)")
    ax.grid(True)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The legacy curve and the AMDF
# Lags of 1 to 400 samples (4 ms to 1.6 s). $C(\delta)$ is the legacy direct double sum (slow);
# $D(\delta)$ is the AMDF.
# %%
max_lag = 400  # samples: 1.6 s, two maternal beat intervals
N = len(data)
C = np.zeros(max_lag)
for delta in range(1, max_lag + 1):
    # all pairs (m, n) with n = m + delta, m + 2 delta, ... (same sum as the MATLAB double loop)
    s, cntr = 0.0, 0
    for k in range(1, (N - 1) // delta + 1):
        d = np.abs(data[:N - k * delta] - data[k * delta:])
        s += d.sum()
        cntr += len(d)
    C[delta - 1] = s / cntr


def amdf(x, max_lag):
    """Average magnitude difference function, lags 1 to max_lag (samples)."""
    return np.array([np.mean(np.abs(x[:-d] - x[d:])) for d in range(1, max_lag + 1)])


lags = np.arange(1, max_lag + 1) / fs  # s
D = {name: amdf(x, max_lag) for name, x in signals.items()}
print(f"Legacy C: from {C.min():.1f} to {C.max():.1f} a.u., deepest minimum at lag "
      f"{int(np.argmin(C)) + 1} samples ({(np.argmin(C) + 1) / fs:.2f} s)")


def rr_lines(ax):
    """Vertical lines at the median maternal and fetal RR intervals and their multiples."""
    for k in range(1, int(lags[-1] / rr_m) + 1):
        ax.axvline(k * rr_m, color="tab:red", linestyle="--", linewidth=1,
                   label="maternal RR and multiples" if k == 1 else None)
    for k in range(1, int(lags[-1] / rr_f) + 1):
        ax.axvline(k * rr_f, color="tab:green", linestyle=":", linewidth=1.5,
                   label="fetal RR and multiples" if k == 1 else None)


# %% [markdown]
# ## Legacy curve against the AMDF
# **Figure: the legacy curve $C$ (top) and the AMDF $D$ (bottom) of the abdominal channel 3.** Both
# dip at the maternal RR and its double, but $C$, averaged over all the multiples of each lag,
# changes by little more than 10% of its level, while the single-lag AMDF dips to about 70% of its
# mean at the maternal RR: the AMDF is the clearer curve.
# %%
fig, axs = plt.subplots(2, 1, figsize=(14, 7), sharex=True)
axs[0].plot(lags, C, "k")
axs[0].set_ylabel("C (a.u.)")
axs[0].set_title("Legacy curve C: mean over all multiples of each lag (abdominal channel 3)")
axs[1].plot(lags, D["(b) abdominal channel 3"], "k")
axs[1].set_ylabel("D (a.u.)")
axs[1].set_title("AMDF D: single lag (abdominal channel 3)")
axs[1].set_xlabel("lag (s)")
for ax in axs:
    rr_lines(ax)
    ax.grid(True)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The AMDF of the three signals
# Each AMDF is divided by its mean (a unitless curve; 1 means no resemblance), and its deepest dip
# is measured in two lag bands: 0.3 to 0.6 s (fetal heart rates of 100 to 200 beats per minute) and
# 0.6 to 1.0 s (maternal heart rates of 60 to 100 beats per minute).
#
# **Figure: the AMDF of the thoracic channel, the abdominal mixture and the cancelled residual.**
# The maternal dip dominates (a) and (b), where the fetal RR leaves no mark; in (c) the maternal dip
# almost vanishes and dips appear at the fetal RR and its multiples: the fetal period is in the
# mixture, hidden under the maternal ECG.
# %%
bands = {"fetal": (0.3, 0.6), "maternal": (0.6, 1.0)}  # s
for name, d in D.items():
    dn = d / np.mean(d)
    txt = []
    for b, (lo, hi) in bands.items():
        k = np.flatnonzero((lags >= lo) & (lags <= hi))
        j = k[np.argmin(dn[k])]
        txt.append(f"{b} band: lag {lags[j]:.3f} s, depth {dn[j]:.2f}")
    print(f"{name}: " + "; ".join(txt))
fig, axs = plt.subplots(3, 1, figsize=(14, 9), sharex=True, sharey=True)
for ax, (name, d) in zip(axs, D.items()):
    ax.plot(lags, d / np.mean(d), "k")
    rr_lines(ax)
    ax.set_title(name)
    ax.set_ylabel("D / mean(D)")
    ax.set_ylim(0.2, 1.2)
    ax.grid(True)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
axs[-1].set_xlabel("lag (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Things to try
# Another abdominal channel (1 to 5), a longer maximum lag, or the autocorrelation of the residual,
# whose peaks fall at the same lags as the AMDF dips.
