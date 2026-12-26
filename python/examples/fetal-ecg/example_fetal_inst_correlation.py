r"""Instantaneous correlation of a maternal-fetal abdominal channel: the maternal and fetal beat
periods, beat by beat.

**What it is.** The ordinary autocorrelation of a signal averages $x(n)\,x(n + \tau)$ over all
times $n$, so it gives one value per lag $\tau$. The instantaneous (local) autocorrelation keeps
the time: `instantaneous_correlation` returns, for every sample $n$ and lag $\tau$,

$$r(n, \tau) = x(n - \tau/2)\, x(n + \tau/2),$$

the product of two samples one lag apart and centered on $n$ (the half-lag $\tau/2$ is rounded to
an integer, so the effective lag is even). It is the kernel of the Wigner-Ville distribution. A
single product is noisy, so $r$ is smoothed over time by a moving average of $T$ samples and
normalized, at each time, by its largest local RMS value over the lags, which gives $R(n, \tau)$,
between about -1 and 1.

**Why it is useful for the fetal ECG.** In a quasi-periodic signal, $r(n, \tau)$ is large when the
two samples are R-peaks one beat apart, i.e. at the lag $\tau$ equal to the local RR interval and
at the time $n$ midway between the two beats. An abdominal channel mixes a strong maternal ECG and
a weak fetal ECG of different periods, so the map of $R$ versus time and lag shows two families of
spots: the maternal ones at the maternal RR interval and the fetal ones at the fetal RR interval.
The beat-to-beat periods of both hearts can thus be read off one channel, and their changes over
time tracked; the fetal spots are weaker and mixed with products of the maternal R-peaks, so the
fetal reading is the less reliable one.

**What to take away.** The spots of the map sit at (midpoint between two beats, RR interval) for
both hearts, as the R-peaks detected for comparison show, and the lag of each spot gives the RR
interval of that beat pair within a few ms; the maternal spots are strong and the fetal ones weaker,
and the smoothing window $T$ trades noise against time resolution.

Python twin of matlab/examples/fetal-ecg/example_fetal_inst_correlation.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.time_frequency import instantaneous_correlation


# %% [markdown]
# ## Helpers
# `smooth_normalize` is the smoothing and normalization of $r$ described above; `midpoints` gives,
# for each pair of consecutive R-peaks, the midpoint (s) and the RR interval (s) where the spot of
# that beat pair is expected.
# %%
def smooth_normalize(r, T):
    """Moving average of r over T samples (causal), normalized at each time by the largest local RMS over the lags."""
    R = lfilter(np.ones(T), [T], r, axis=0)
    E = np.sqrt(lfilter(np.ones(T), [T], r ** 2, axis=0))
    with np.errstate(divide="ignore", invalid="ignore"):  # the first samples are zero (zero padding): 0/0
        return R / E.max(axis=1, keepdims=True)


def midpoints(peaks, fs):
    """Midpoints (s) and RR intervals (s) of consecutive R-peaks (sample indexes)."""
    return (peaks[:-1] + peaks[1:]) / 2 / fs, np.diff(peaks) / fs


# %% [markdown]
# ## Data and R-peaks
# The DaISy recording (250 Hz; the amplitude units are not documented), baseline removed (zero-phase
# lowpass at 0.7 Hz subtracted) and normalized to unit variance; abdominal channel 1 is analyzed. For
# comparison only, the R-peaks are detected with `peak_det_likelihood` (`filter_type` 'WAVELET', the
# QRS-band wavelet details; `PEAK_SIGN` 'AUTO', the polarity taken from the data): the maternal ones
# on the thoracic channel 8, where the maternal ECG dominates, and the fetal ones on the fetal
# independent component of the recording (component 8 of `jade_r`, as in
# example_fecg_additional_phase_channel), with `min_peak_distance` 0.15 s (fetal RR intervals stay above
# 0.3 s, so two fetal beats cannot fall in one window; the default, 0.2 s, is set for adult rates).
#
# **Figure: 4 s of abdominal channel 1 with the maternal and fetal R-peaks.** The large beats are
# maternal and the small ones between them fetal; the two hearts beat at different, unrelated rates.
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
N = data.shape[1]
dat = data - lp_filter_zero_phase(data, 0.7 / fs)
dat = dat / np.std(dat, axis=1, ddof=1).reshape(-1, 1)
x = dat[0]
t = np.arange(N) / fs
mref = data[7] - lp_filter_zero_phase(data[7], 0.7 / fs)
_, _, mpeaks, _ = peak_det_likelihood(mref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO"})
fic = (jade_r(data) @ data)[7]
_, _, fpeaks, _ = peak_det_likelihood(fic, fs, {"filter_type": "WAVELET", "min_peak_distance": 0.15,
                                                "PEAK_SIGN": "AUTO"})
print(f"Maternal R-peaks: {len(mpeaks)}, median RR {1000 * np.median(np.diff(mpeaks)) / fs:.0f} ms; "
      f"fetal R-peaks: {len(fpeaks)}, median RR {1000 * np.median(np.diff(fpeaks)) / fs:.0f} ms")
z = t <= 4
plt.figure(figsize=(14, 4))
plt.plot(t[z], x[z], "k", linewidth=0.8, label="abdominal channel 1")
mz, fz = mpeaks[t[mpeaks] <= 4], fpeaks[t[fpeaks] <= 4]
plt.plot(t[mz], x[mz], "v", color="tab:red", markersize=9, label="maternal R-peaks")
plt.plot(t[fz], np.full(len(fz), 1.1 * x[z].max()), "|", color="tab:blue", markersize=14, markeredgewidth=2,
         label="fetal R-peaks")
plt.xlabel("time (s)")
plt.ylabel("amplitude (unit variance)")
plt.title("Abdominal channel 1: maternal and fetal beats")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Instantaneous correlation
# Lags of 100 to 220 samples (0.4 to 0.88 s), which cover the fetal RR interval (about 0.45 s) and
# the maternal one (about 0.74 s); the smoothing window is $T$ = 20 samples (80 ms, about the length
# of a QRS complex). The causal moving average delays $R$ by $(T - 1)/2$ samples (38 ms), which the
# figures below take into account.
# %%
tau = np.arange(100, 221)
T = 20
r = instantaneous_correlation(x, tau)
R = smooth_normalize(r, T)
delay = (T - 1) / 2 / fs  # s
tm, rr_m = midpoints(mpeaks, fs)
tf, rr_f = midpoints(fpeaks, fs)


def value_at(M, tc, lag):
    """M at the samples nearest to the times tc (s) and lags lag (s)."""
    n = np.floor(tc * fs + 0.5).astype(int)  # half up, as MATLAB round
    i = np.array([np.argmin(np.abs(tau - L * fs)) for L in lag])
    return M[n, i]


print(f"R at the maternal spots: median {np.median(value_at(R, tm + delay, rr_m)):.2f}; at the fetal spots: "
      f"median {np.median(value_at(R, tf + delay, rr_f)):.2f}; median |R| over the whole map "
      f"{np.nanmedian(np.abs(R)):.2f}")

# %% [markdown]
# ## The time-lag maps
# **Figure: the raw instantaneous correlation $r$ (top) and the smoothed and normalized $R$
# (bottom), versus time and lag, with the expected spot of each pair of consecutive beats (circles:
# maternal; crosses: fetal).** The maternal spots dominate both maps; after smoothing and
# normalization the weaker fetal spots, near 0.45 s, line up with the fetal beat pairs.
# %%
fig, axs = plt.subplots(2, 1, figsize=(14, 8), sharex=True)
for ax, M, name, shift, lim in ((axs[0], r, "raw instantaneous correlation r (unit variance squared)", 0, 10),
                                (axs[1], R, "smoothed and normalized R (unitless)", delay, 1)):
    im = ax.pcolormesh(t, tau / fs, M.T, shading="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.plot(tm + shift, rr_m, "o", color="k", markerfacecolor="none", markersize=12, markeredgewidth=2,
            label="maternal beat pairs")
    ax.plot(tf + shift, rr_f, "x", color="k", markersize=9, markeredgewidth=2, label="fetal beat pairs")
    ax.set_ylabel("lag (s)")
    ax.set_title(name)
    fig.colorbar(im, ax=ax, label=name.split("(")[0].split()[-1])
axs[0].legend(loc="upper left", bbox_to_anchor=(1.12, 1.0))
axs[1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# ## The correlation in the two lag bands, under the signal
# The maternal band of lags is 0.6 to 0.88 s and the fetal band 0.4 to 0.5 s (around the two median
# RR intervals, without overlap). At each time, the largest $R$ in a band is the strength of the
# best beat-pair match of that heart, and its lag is the local RR interval.
#
# **Figure: abdominal channel 1 (top) and the largest $R$ in the maternal and fetal lag bands
# (bottom), on a shared time axis.** The maternal curve peaks midway between consecutive maternal
# beats (dashed lines, shifted by the smoothing delay): each peak is the signature of one maternal
# beat pair. The fetal curve also rises midway between consecutive fetal beats (dotted lines), but it
# has other peaks too, where a maternal R-peak multiplies the signal one fetal lag away; this is why
# the fetal periods are read at the expected times of the fetal beat pairs in the next figure.
# %%
bands = {"maternal": (0.6, 0.88), "fetal": (0.4, 0.5)}  # lags (s)
sel = {k: (tau / fs >= a) & (tau / fs <= b) for k, (a, b) in bands.items()}
fig, axs = plt.subplots(3, 1, figsize=(14, 8), sharex=True)
axs[0].plot(t, x, "k", linewidth=0.8, label="abdominal channel 1")
axs[0].plot(t[mpeaks], x[mpeaks], "v", color="tab:red", label="maternal R-peaks")
axs[0].plot(t[fpeaks], np.full(len(fpeaks), 1.1 * x.max()), "|", color="tab:blue", markersize=12,
            markeredgewidth=2, label="fetal R-peaks")
axs[0].set_ylabel("amplitude (unit variance)")
axs[0].set_title("Abdominal channel 1")
for ax, who, mids, color, style in ((axs[1], "maternal", tm, "tab:red", "--"), (axs[2], "fetal", tf, "tab:blue", ":")):
    a, b = bands[who]
    ax.plot(t, np.max(R[:, sel[who]], axis=1), color=color, label=f"largest R, lags {a} to {b} s")
    for m in mids:
        ax.axvline(m + delay, color="k", linestyle=style, linewidth=0.8)
    ax.set_ylabel("R (unitless)")
    ax.set_title(f"Largest R in the {who} lag band; lines: midpoints of the {who} beat pairs")
for ax in axs:
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The RR intervals read from the map
# At the expected time of each beat-pair spot (the midpoint of the two R-peaks plus the smoothing
# delay), the lag of the largest $R$ in the band estimates the RR interval of that pair: the time
# comes from the R-peaks, the lag from the map alone (the effective lags are even, so the lag
# resolution is 2 samples, 8 ms).
#
# **Figure: the RR intervals read from the map against those of the detected R-peaks, for both
# hearts.** The two agree beat by beat (median difference printed below), so the map tracks both
# heart rates; the few fetal outliers (up to about 50 ms) are beat pairs whose fetal spot is weak or
# close to a maternal R-peak.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5))
for who, mids, rr, color in (("maternal", tm, rr_m, "tab:red"), ("fetal", tf, rr_f, "tab:blue")):
    n = np.floor((mids + delay) * fs + 0.5).astype(int)
    est = tau[sel[who]][np.argmax(R[n][:, sel[who]], axis=1)] / fs
    print(f"{who}: median |RR from the map - RR from the R-peaks| = {1000 * np.median(np.abs(est - rr)):.0f} ms "
          f"over {len(rr)} beat pairs")
    ax.plot(mids, 1000 * rr, "o-", color=color, markerfacecolor="none", label=f"{who}, from the R-peaks")
    ax.plot(mids, 1000 * est, "x", color=color, markersize=9, markeredgewidth=2, label=f"{who}, from the map")
ax.set_xlabel("time of the beat pair (s)")
ax.set_ylabel("RR interval (ms)")
ax.set_title("RR intervals read from the instantaneous correlation map")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The effect of the smoothing window
# **Figure: $R$ at the fetal lag for $T$ = 10, 20 and 40 samples (40, 80 and 160 ms), 2 to 5 s.** A
# short window keeps the fetal rises sharp but noisy; a long one smooths the noise but widens the
# rises and adds delay (the dotted midpoints are not shifted, so the delay of each window, $(T - 1)/2$
# samples, shows). The window must stay well below the fetal RR interval (0.45 s) so that the
# rises of consecutive fetal beat pairs remain separate.
# %%
z = (t >= 2) & (t <= 5)
if_ = np.argmin(np.abs(tau - np.median(np.diff(fpeaks))))  # the lag nearest to the median fetal RR interval
plt.figure(figsize=(14, 4.5))
for Tk, color in ((10, "tab:green"), (20, "tab:blue"), (40, "tab:purple")):
    plt.plot(t[z], smooth_normalize(r, Tk)[z, if_], color=color, label=f"T = {Tk} samples ({1000 * Tk / fs:.0f} ms)")
for m in tf[(tf >= 2) & (tf <= 5)]:
    plt.axvline(m, color="k", linestyle=":", linewidth=0.8)
plt.xlabel("time (s)")
plt.ylabel("R at the fetal lag (unitless)")
plt.title("Smoothing window and time resolution (dotted lines: midpoints of the fetal beat pairs)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()
