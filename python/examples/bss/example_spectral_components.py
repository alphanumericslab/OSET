"""Spectral component analysis: the linear mixtures of channels with the most energy in a frequency band.

Spectral component analysis (SCA) finds the spatial filters w (linear combinations of the channels) that
maximize the fraction of the output energy inside a frequency band: the ratio of the in-band energy w'Bw to
the total energy w'Cw, a generalized eigenvalue problem. The components are ranked from the most to the least
in-band. The band energy is computed in several ways:

- `sca_dft`: an ideal band selected in the Fourier domain;
- `sca_bp`: a zero-phase bandpass filter in the time domain;
- `sca_ma`: a multi-stage moving-average bandpass filter around a center frequency;
- `notch_filter_sca`: the power-line interference, as the components with the most energy removed by notch
  filters at the mains frequency and its harmonics;
- `sca_nsca`: the in-band energy versus the energy over selected samples (here the first 5 s), combining SCA
  with nonstationary component analysis.

The data are the first 16 channels and the first 20 s of a 71-channel body-surface ECG (ecg_0012, 1000 Hz,
units not documented), with the channel means removed.

What to look for: the first components of `sca_dft`, `sca_bp` and `sca_ma` have most of their energy in the
chosen band (the fraction is printed): the baseline wander for 0.05-1 Hz, the QRS complexes for 5-25 Hz. The
mains interference of this recording is weak and is not gathered by `notch_filter_sca`; a synthetic 50 Hz
interference with a known spatial pattern is therefore added, which `notch_filter_sca` gathers into its last
component, whose mixing column is the true pattern. Try other bands, e.g. 0.5-5 Hz for the P and T waves.

Reference for the generalized-eigenvalue subspace decomposition: R. Sameni, C. Jutten and M. B. Shamsollahi,
"A deflation procedure for subspace decomposition", IEEE Trans. Signal Process. 58(4):2363-2374, 2010,
[doi:10.1109/TSP.2009.2037353](https://doi.org/10.1109/TSP.2009.2037353).

Python twin of matlab/examples/bss/example_spectral_components.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch, randn
from oset.bss.nonstationary import sca_nsca
from oset.bss.spectral import sca_bp, sca_dft, sca_ma
from oset.generic.filters import bp_filter_dft, notch_filter_sca

# %% [markdown]
# ## Data
# 16 channels, 20 s at 1000 Hz. `band_fraction` is the share of the energy of each component between two
# frequencies (Hz), from its DFT; it measures how well each method concentrates the band in its first
# components.
# %%
rec = load_sample("ecg_0012")
fs = rec["fs"]
n_channels, duration = 16, 20.0  # channels and seconds used (a short, quick excerpt)
x = rec["data"][:n_channels, :round(duration * fs)]
x = x - x.mean(axis=1, keepdims=True)
t = np.arange(x.shape[1]) / fs


def band_fraction(y, lo, hi):
    """Fraction of the energy of each row of y between lo and hi (Hz), from the one-sided DFT."""
    n = y.shape[-1]
    f = np.arange(n // 2 + 1) * fs / n
    p = np.abs(np.fft.fft(y, axis=-1)[..., :n // 2 + 1]) ** 2
    return p[..., (f >= lo) & (f <= hi)].sum(-1) / p.sum(-1)


def show(name, v):
    print(f"{name:44s} " + " ".join(f"{a:.3f}" for a in np.ravel(v)))


# %% [markdown]
# ## The raw channels
# What to look for: four of the 16 channels (amplitudes in the undocumented units of the record, a.u.) over the
# 20 s. Compare the baseline variation (a few tenths of a hertz) in channel 14, the QRS complexes of every beat
# in channels 1 and 12, and the high-frequency activity in channel 8: the channels contain the same components
# in different proportions. The sources of interest are spread over all channels, which is why a spatial
# filter (a linear combination of the channels) can concentrate them. (Channels 7 and 16, not shown, are
# nearly flat: their RMS is about 0.004 a.u., against 0.03-0.3 a.u. for the others.)
# %%
show_ch = [0, 7, 11, 13]  # 0-based channels shown
fig, ax = plt.subplots(len(show_ch), 1, figsize=(14, 2.2 * len(show_ch)), sharex=True, layout="constrained")
for a, c in zip(ax, show_ch):
    a.plot(t, x[c], "k", lw=0.5)
    a.set_ylabel(f"ch {c + 1} (a.u.)")
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle("Four of the 16 channels: baseline wander, QRS complexes and noise in every channel")
plt.show()


# %% [markdown]
# ## Baseline wander band, 0.05-1 Hz
# The band edges are normalized by fs. `sca_dft` and `sca_bp` give nearly the same first components.
# %%
f_lo, f_hi = 0.05, 1.0  # baseline wander band (Hz)
y_dft, W_dft, A_dft = sca_dft(x, f_lo / fs, f_hi / fs)
y_bp, W_bp, A_bp = sca_bp(x, f_lo / fs, f_hi / fs)
show("sca_dft: 0.05-1 Hz fraction, components 1-3", band_fraction(y_dft[:3], f_lo, f_hi))
show("sca_bp:  0.05-1 Hz fraction, components 1-3", band_fraction(y_bp[:3], f_lo, f_hi))

# %% [markdown]
# ## QRS band around 15 Hz
# `sca_ma` uses two moving-average stages (an even order is zero-phase) with the center frequency 15 Hz and the
# bandwidth 20 Hz, i.e. about 5 to 25 Hz, where the QRS complexes have most of their energy. The figure shows
# the first component of `sca_dft` (the whole 20 s: a slow baseline wander) and the first component of
# `sca_ma` (the first 5 s: the QRS complexes of every beat).
# %%
f0, bw, order = 15.0, 20.0, 2  # center (Hz), bandwidth (Hz), number of MA stages
y_ma, W_ma, A_ma = sca_ma(x, f0 / fs, bw / fs, order)
show("sca_ma: 5-25 Hz fraction, components 1-3", band_fraction(y_ma[:3], 5.0, 25.0))
first5 = t < 5.0  # the first 5 s, so that the beats can be seen
fig, ax = plt.subplots(2, 1, figsize=(14, 5.6), layout="constrained")
ax[0].plot(t, y_dft[0], lw=0.7)
ax[0].set_title(f"sca_dft, component 1: {100 * band_fraction(y_dft[:1], f_lo, f_hi)[0]:.1f} % of its energy at "
                "0.05-1 Hz, the baseline wander")
ax[1].plot(t[first5], y_ma[0, first5], lw=0.7, color="tab:red")
ax[1].set_title(f"sca_ma, component 1 (first 5 s): {100 * band_fraction(y_ma[:1], 5.0, 25.0)[0]:.1f} % at "
                "5-25 Hz, the QRS complexes")
for a in ax:
    a.set_xlabel("time (s)")
    a.set_ylabel("component (a.u.)")
    a.grid(True)
fig.suptitle("The first component of each method concentrates its band")
plt.show()

# %% [markdown]
# The top component is the slow baseline wander, the bottom one the sharp QRS complexes, with the slow wander
# and the P and T waves removed.

# %% [markdown]
# ## Power-line interference in the recording
# `notch_filter_sca` uses notches at 50 Hz and its harmonics 100 and 150 Hz (the mains of this recording), of
# quality factor 30 (a -3 dB bandwidth of about 1.7 Hz at 50 Hz). Its components are sorted by decreasing
# share of the power that the notches keep: the last ones carry the interference. The 49-51 Hz share of the
# energy is printed for channel 8 (the channel with the most mains) and for the last components.
# %%
mains = [50.0, 100.0, 150.0]  # Hz
q = [30.0, 30.0, 30.0]        # quality factors of the notches
s_n, W_n, A_n, B_n, C_n = notch_filter_sca(x, mains, q, fs)
r50 = band_fraction(s_n, 49.0, 51.0)
show("channel 8: 49-51 Hz fraction", band_fraction(x[7:8], 49.0, 51.0))
show("notch_filter_sca: 49-51 Hz fraction, last 3", r50[-3:])
print(f"strongest 50 Hz component: {int(np.argmax(r50)) + 1} of {len(r50)}")

# %% [markdown]
# The mains is weak in this recording (about 6 % of the energy of channel 8 lies at 49-51 Hz), and the best
# component holds no larger share than channel 8 itself: there is no strong, spatially coherent interference
# for the method to gather. To see what the method does when there is one, a synthetic interference is added.

# %% [markdown]
# ## A synthetic 50 Hz interference with a known spatial pattern
# A 50 Hz sinusoid (random phase) is added to every channel with the gain `a_true[c]` of channel c (Gaussian
# random gains, a single spatial pattern, i.e. a rank-one interference). Its RMS over the channels is half the
# RMS of the data (`pl_scale`). `notch_filter_sca` is applied to the contaminated channels; the interference
# should come out in the last component, and the last column of the mixing matrix $A$ should be the spatial
# pattern `a_true` up to a scale factor (fitted by least squares).
# %%
pl_scale = 0.5  # RMS of the interference relative to the RMS of the data
a_true = randn(n_channels, 1).ravel()
a_true = a_true / np.sqrt(np.mean(a_true ** 2))
phase = 2 * np.pi * float(np.ravel(randn(1, 1))[0])
pl = pl_scale * np.sqrt(np.mean(x ** 2)) * np.outer(a_true, np.sin(2 * np.pi * 50.0 * t + phase))
x_pl = x + pl
s_p, W_p, A_p, B_p, C_p = notch_filter_sca(x_pl, mains, q, fs)
r50_p = band_fraction(s_p, 49.0, 51.0)
a_hat = A_p[:, -1] * (A_p[:, -1] @ a_true) / (A_p[:, -1] @ A_p[:, -1])  # scaled to a_true
print(f"49-51 Hz share of the last component: {r50_p[-1]:.3f}; largest share among the others: {r50_p[:-1].max():.3f}")
print(f"correlation between the true and the recovered spatial patterns: {np.corrcoef(a_true, a_hat)[0, 1]:.4f}")

# %% [markdown]
# What to look for: (a) the power spectral densities (Welch, 2-s Hamming windows, 50 % overlap; each
# normalized by its total power) of channel 1 with the interference, of the first component and of the last
# component: the 50 Hz line is in the channel and in the last component, not in the first one. (b) The true
# spatial pattern (bars) and the last column of $A$ scaled to it (dots): they agree channel by channel.
# %%
c_pl = 0  # 0-based channel shown (channel 1)
w_psd = round(2.0 * fs)  # Welch window: 2 s, a 0.5 Hz resolution
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6), layout="constrained", width_ratios=[1.5, 1])
for y, label, color, lw in ((x_pl[c_pl], f"channel {c_pl + 1} with the interference", "k", 2.0),
                            (s_p[0], "component 1", "tab:orange", 1.0),
                            (s_p[-1], f"component {n_channels} (last)", "tab:green", 1.0)):
    pxx, f = pwelch(y, w_psd, w_psd // 2, w_psd, fs)
    ax[0].plot(f, 10 * np.log10(pxx / np.sum(pxx)), lw=lw, color=color, label=label)
ax[0].set_xlim(0, 160)
ax[0].set_xlabel("frequency (Hz)")
ax[0].set_ylabel("normalized PSD (dB)")
ax[0].set_title("(a) The 50 Hz line goes to the last component")
ax[0].legend(loc="upper right")
ax[0].grid(True)
ch = np.arange(1, n_channels + 1)
ax[1].bar(ch, a_true, color="0.75", label="true pattern a_true")
ax[1].plot(ch, a_hat, "o", color="tab:green", label="last column of A (scaled)")
ax[1].axhline(0, color="k", lw=0.5)
ax[1].set_xlabel("channel")
ax[1].set_ylabel("interference gain (dimensionless)")
ax[1].set_title("(b) Its mixing column is the spatial pattern")
ax[1].legend(loc="upper left", fontsize=9)
ax[1].grid(True, axis="y")
fig.suptitle("notch_filter_sca gathers a spatially coherent 50 Hz interference into one component")
plt.show()

# %% [markdown]
# A single component now holds nearly all the 50 Hz energy, and its mixing column reproduces the spatial
# pattern of the interference: the method gathers an interference that has one spatial pattern.

# %% [markdown]
# ## Removing the interference component
# The channels are rebuilt from all the components but the last one, $x_{clean} = A_{:, 1:15} s_{1:15}$.
# What to look for: top, three beats of channel 1; bottom, the shaded 0.3 s around one QRS complex. The
# cleaned channel (red) lies on the original channel without the synthetic interference (black), whereas the
# contaminated one (gray) oscillates around them at 50 Hz.
# %%
x_clean = A_p[:, :-1] @ s_p[:-1]
err_db = 10 * np.log10(np.mean((x_clean - x) ** 2) / np.mean(pl ** 2))
print(f"residual error after removing the last component: {err_db:.1f} dB relative to the added interference")
win = (t >= 10.0) & (t < 10.3)  # the zoom, on one QRS complex
beats3 = (t >= 9.0) & (t < 11.6)  # three beats
fig, ax = plt.subplots(2, 1, figsize=(14, 7.2), layout="constrained")
for a, w in zip(ax, (beats3, win)):
    a.plot(t[w], x_pl[c_pl, w], color="0.6", lw=1.0, label="with the synthetic interference")
    a.plot(t[w], x[c_pl, w], "k", lw=2.0, label="original channel")
    a.plot(t[w], x_clean[c_pl, w], "r--", lw=1.2, label="cleaned (last component removed)")
    a.set_xlim(t[w][0], t[w][-1])
    a.set_xlabel("time (s)")
    a.set_ylabel(f"ch {c_pl + 1} (a.u.)")
    a.grid(True)
ax[0].axvspan(10.0, 10.3, color="tab:blue", alpha=0.15, lw=0)
ax[0].set_title("Three beats (shaded: the zoom)")
ax[1].set_title("One QRS complex")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.suptitle("Removing the last component restores the channel")
plt.show()

# %% [markdown]
# The cleaned channel follows the original one; the printed residual error is the part of the recording that
# was removed with the interference component (including the recording's own weak mains).

# %% [markdown]
# ## In-band versus nonstationary energy
# `sca_nsca` ranks the components by their 0.5-40 Hz (ECG band) power over the whole record relative to their
# power over the first 5 s ('forward' order: the first components are in band and quiet during those 5 s, the
# last ones active during them). The ratio of the two powers is printed for the first and last components.
# Neither matrix sees the power outside the band after the first 5 s, so a component may carry a large slow
# drift there without affecting its rank; the components are therefore shown band-passed to 0.5-40 Hz (DFT
# masking, `bp_filter_dft`), the band that the ranking measures.
# %%
segment = np.arange(round(5.0 * fs))  # the first 5 s (0-based samples)
y_sn, W_sn, A_sn = sca_nsca(x, 0.5 / fs, 40.0 / fs, segment, "forward")


def band_power(y, lo, hi):
    """Mean power of each row of y between lo and hi (Hz), from the DFT (positive and negative bins)."""
    n = y.shape[-1]
    f = np.arange(n // 2 + 1) * fs / n
    p = np.abs(np.fft.fft(y, axis=-1)[..., :n // 2 + 1]) ** 2
    return 2.0 * p[..., (f >= lo) & (f <= hi)].sum(-1) / n ** 2


ratio = band_power(y_sn, 0.5, 40.0) / np.mean(y_sn[:, segment] ** 2, axis=1)
show("sca_nsca: in-band / first-5-s power, first 3", ratio[:3])
show("sca_nsca: in-band / first-5-s power, last 3", ratio[-3:])

# %% [markdown]
# What to look for: every component has unit power over the first 5 s (the normalization of W), so the
# printed ratio is its in-band power. The first component (top), band-passed, is smaller during the shaded
# first 5 s than after; the last component (bottom) has almost no in-band power (note its scale): it is
# mostly slow, out of band.
# %%
y_sn_band = bp_filter_dft(y_sn[[0, -1]], 0.5 / fs, 40.0 / fs)
fig, ax = plt.subplots(2, 1, figsize=(14, 5.6), sharex=True, layout="constrained")
for a, k, yk, label in zip(ax, (0, x.shape[0] - 1), y_sn_band, ("first component: in band, smaller during the first 5 s",
                                                               "last component: little in-band power")):
    a.axvspan(0, 5.0, color="0.9", label="first 5 s")
    a.plot(t, yk, lw=0.6)
    a.set_title(f"sca_nsca, {label} (ratio {ratio[k]:.3f})")
    a.set_ylabel("0.5-40 Hz part (a.u.)")
    a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    a.grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle("sca_nsca ranks the components by in-band power relative to the power during the first 5 s")
plt.show()

# %% [markdown]
# The first component is in band and its activity grows after the first 5 s; the last one is nearly empty in
# the band. The ratios printed above summarize the same ranking.
