r"""Linear-phase equalizers: why a constant group delay preserves the ECG morphology.

A filter changes both the magnitude and the phase of each frequency component of a signal. The
group delay $\tau_g(f) = -\frac{1}{2\pi}\frac{d\phi}{df}$ is the time by which the components near
$f$ are delayed. If it is the same at all frequencies, the filtered signal is the original
(reshaped in magnitude only) shifted by that delay, which can be removed. A symmetric FIR filter of
$N$ taps has exactly this property (linear phase), with the delay $(N - 1)/2$ samples. A causal
IIR filter (e.g. a Butterworth) or a minimum-phase FIR filter delays the frequencies unequally, so
the components of a waveform are shifted against each other and the waveform is distorted even
where the magnitude response is flat. In the ECG this changes the QRS shape and the ST level. The
AHA/ACCF/HRS recommendations (P. Kligfield et al., Circulation 115:1306-1324, 2007,
https://doi.org/10.1161/CIRCULATIONAHA.106.180200) therefore require a 0.05 Hz low-frequency
cut-off for filters with a phase distortion, and allow a higher cut-off (0.67 Hz) only for
zero-phase digital filters.

The linear-phase filters here are designed with `equalizer_filter_design`, with a flat source
spectrum (Sx = 1) and the squared target magnitude as Sy: the filter is the central part of the
inverse DFT of the target magnitude, made exactly symmetric. This is the same design as the device
equalizer of generic/example_equalizer_filter_design, where it maps the spectrum of one ECG device onto
that of another; this example concentrates on the linear-phase property. It designs three targets
at fs = 1 kHz, compares their phase with Butterworth IIR filters, measures the
effect on the beats of a real ECG and shows how the filter length sets the accuracy.

Python twin of matlab/examples/generic/example_linear_phase_equalizer_design.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, fftconvolve, freqz, lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import peak_det_likelihood
from oset.generic.filters import equalizer_filter_design

# %% [markdown]
# ## Three target magnitude responses
# The targets are defined on a grid of N = 4000 DFT bins (0.25 Hz apart), with raised-cosine
# transitions:
#
# - a lowpass (1 up to 35 Hz, 0 from 45 Hz), as in ECG monitoring;
# - a high-frequency boost (+12 dB over 100-150 Hz, back to 0 dB at 250 Hz), as in an equalizer
#   that restores a front-end roll-off;
# - a highpass at 0.67 Hz (0 below 0.3 Hz), the zero-phase baseline filter of the recommendations.
# %%
fs = 1000.0                                  # sampling frequency (Hz)
N = 4000                                     # DFT bins of the target (0.25 Hz)
ff = fs * np.arange(N) / N                   # bin frequencies (Hz), DFT order
fa = np.minimum(ff, fs - ff)                 # |frequency| of each bin (two-sided spectrum)
f_half = ff[:N // 2]


def taper(f, f1, f2):
    """Raised-cosine step: 0 below f1 (Hz), 1 above f2 (Hz)."""
    return 0.5 - 0.5 * np.cos(np.pi * np.clip((f - f1) / (f2 - f1), 0, 1))


target_functions = {
    "lowpass 35-45 Hz": lambda f: 1 - taper(f, 35, 45),
    "boost +12 dB at 100-150 Hz": lambda f: 10 ** (12 * taper(f, 30, 100) * (1 - taper(f, 150, 250)) / 20),
    "highpass 0.67 Hz": lambda f: taper(f, 0.3, 0.67),
}
targets = {k: g(fa) for k, g in target_functions.items()}  # on the DFT bins
f_fine = np.arange(0, fs / 2, 0.05)          # evaluation grid (Hz), finer than the bins
lengths = {"lowpass 35-45 Hz": 201, "boost +12 dB at 100-150 Hz": 101, "highpass 0.67 Hz": 4001}


def design(T, filter_len, filter_type="LINEAR_PHASE"):
    """FIR filter of magnitude T (DFT order) by equalizer_filter_design (flat source spectrum)."""
    h, _ = equalizer_filter_design(np.ones(N), T ** 2, {"filter_len": filter_len, "smooth_spectrum": False,
                                                        "innovation_filter_type": filter_type})
    return h


filters = {k: design(T, lengths[k]) for k, T in targets.items()}
for k, h in filters.items():
    print(f"{k}: {len(h)} taps, symmetric: {'yes' if np.allclose(h, h[::-1]) else 'no'}, delay {(len(h) - 1) / 2 / fs * 1000:g} ms")

# %% [markdown]
# ### Figure 1: target and achieved magnitude
# The responses are evaluated on a 0.05 Hz grid, finer than the 0.25 Hz bins of the design.
# What to look for: each filter follows its target (gray). The error (bottom, achieved minus target,
# in linear magnitude) is largest in the transitions. It stays within +/-0.025 for the lowpass and
# +/-0.008 for the boost. The 4001-tap highpass errs by up to 0.11 in its 0.3-0.67 Hz transition,
# which its 4-s length resolves only coarsely, and is accurate above it.
# %%
fig, ax = plt.subplots(2, 3, figsize=(15, 7), layout="constrained")
xlims = {"lowpass 35-45 Hz": (0, 100), "boost +12 dB at 100-150 Hz": (0, 400), "highpass 0.67 Hz": (0, 3)}
for j, (k, g) in enumerate(target_functions.items()):
    _, H = freqz(filters[k], 1, f_fine, fs=fs)
    ax[0, j].plot(f_fine, g(f_fine), color="0.6", linewidth=4, label="target")
    ax[0, j].plot(f_fine, np.abs(H), "k", linewidth=1, label="linear-phase FIR")
    ax[0, j].set_title(f"{k} ({lengths[k]} taps)")
    ax[1, j].plot(f_fine, np.abs(H) - g(f_fine), "k", linewidth=1)
    print(f"{k}: maximum magnitude error {np.max(np.abs(np.abs(H) - g(f_fine))):.4f}")
    ax[1, j].set_xlabel("Frequency (Hz)")
    for i in range(2):
        ax[i, j].set_xlim(xlims[k])
        ax[i, j].grid(True)
ax[0, 0].set_ylabel("Magnitude (linear)")
ax[1, 0].set_ylabel("Error (achieved - target)")
ax[0, -1].legend(loc="lower right")
fig.suptitle("Figure 1. Target and achieved magnitude of three linear-phase FIR filters (top) and their error (bottom)")

# %% [markdown]
# ## Phase and group delay against the alternatives
# For the lowpass, two filters of similar magnitude: the linear-phase FIR (201 taps) and a
# fourth-order Butterworth IIR lowpass at 40 Hz. The group delay is computed from the unwrapped phase
# of the frequency response, by finite differences (0.25 Hz steps). (The `'MIN_PHASE'` option of
# `equalizer_filter_design` is not used here: for a target with a stopband its spectral factor does
# not reproduce the target magnitude.)
# %%
h_lin = filters["lowpass 35-45 Hz"]
b_bw, a_bw = butter(4, 40 / (fs / 2))
lp_filters = {"linear-phase FIR": (h_lin, [1.0]), "Butterworth IIR (4th order)": (b_bw, a_bw)}
colors = {"linear-phase FIR": "k", "Butterworth IIR (4th order)": "C3"}
f_gd = f_half[(f_half > 0) & (f_half <= 60)]


def group_delay_ms(b, a):
    _, H = freqz(b, a, f_gd, fs=fs)
    phi = np.unwrap(np.angle(H))
    return -np.diff(phi) / (2 * np.pi * np.diff(f_gd)) * 1000, (f_gd[1:] + f_gd[:-1]) / 2


for k, (b, a) in lp_filters.items():
    gd, f_mid = group_delay_ms(b, a)
    pb = f_mid <= 30
    print(f"{k}: group delay over 0-30 Hz from {gd[pb].min():.1f} to {gd[pb].max():.1f} ms")

# %% [markdown]
# ### Figure 2: the group delay
# What to look for: the magnitudes (top) are similar in the passband. The group delay (bottom) of
# the linear-phase FIR is a constant 100 ms, the (201 - 1)/2 samples, which is removed after the
# filtering. That of the Butterworth filter is shorter but changes with the frequency: from 10 to
# 15 ms over 0-30 Hz, and more near the cut-off. The QRS components (10-40 Hz) are therefore
# delayed unequally.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 7), layout="constrained")
for k, (b, a) in lp_filters.items():
    _, H = freqz(b, a, f_gd, fs=fs)
    ax[0].plot(f_gd, 20 * np.log10(np.abs(H)), color=colors[k], linewidth=1.5, label=k)
    gd, f_mid = group_delay_ms(b, a)
    ax[1].plot(f_mid, gd, color=colors[k], linewidth=1.5)
ax[0].set_ylabel("Magnitude (dB)")
ax[0].set_ylim(-60, 5)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].set_ylabel("Group delay (ms)")
ax[1].set_xlabel("Frequency (Hz)")
ax[1].set_ylim(0, 120)
for v in ax:
    v.grid(True)
fig.suptitle("Figure 2. Magnitude (top) and group delay (bottom) of three lowpass filters")

# %% [markdown]
# ## The effect on real ECG beats
# Leads II and V5 of a PTB record (60 s, 1 kHz, mV). The R-peaks of lead II are detected by
# `peak_det_likelihood`, and the median beat is formed from 250 ms before to 450 ms after them, for
# the original and the filtered leads. Each filter is applied causally and the linear-phase FIR is
# then advanced by its delay. Two measures are taken on the median beats: the R-wave width at half
# its height (above the PR baseline, the median over R - 100 to R - 60 ms) and the ST level at
# R + 80 ms (minus the PR baseline).
# %%
rec = load_sample("ecg_0011")
leads = {"II": rec["data"][1], "V5": rec["data"][10]}
n = len(leads["II"])
_, _, peaks, _ = peak_det_likelihood(np.atleast_2d(leads["II"]), fs)
peaks = np.asarray(peaks, dtype=int).ravel()
pre, post = int(0.25 * fs), int(0.45 * fs)
peaks = peaks[(peaks >= pre) & (peaks < n - post)]
t_beat = np.arange(-pre, post) / fs * 1000   # ms from the R-peak
i_r = pre


def median_beat(x):
    return np.median(np.array([x[r - pre:r + post] for r in peaks]), axis=0)


def apply_fir(h, x):
    """Linear-phase FIR, causal filtering followed by the removal of its (len(h) - 1)/2 delay."""
    d = (len(h) - 1) // 2
    return fftconvolve(x, h)[d:d + len(x)]


def measures(beat):
    """R-wave width at half height (ms) and ST level at R + 80 ms (uV), from the PR baseline."""
    base = np.median(beat[i_r - 100:i_r - 59])
    y = beat - base
    above = y >= y[i_r] / 2
    left = i_r
    while left > 0 and above[left - 1]:
        left -= 1
    right = i_r
    while right < len(y) - 1 and above[right + 1]:
        right += 1
    return (right - left + 1) / fs * 1000, 1000 * y[i_r + 80]


# %% [markdown]
# ### Lowpass filters
# %%
beats_lp = {}
for name, x in leads.items():
    beats_lp[name] = {"original": median_beat(x),
                      "linear-phase FIR": median_beat(apply_fir(h_lin, x)),
                      "Butterworth IIR (4th order)": median_beat(lfilter(b_bw, a_bw, x))}
    for k, beat in beats_lp[name].items():
        w, st = measures(beat)
        print(f"{name}, {k}: R width {w:.0f} ms, R-peak at {t_beat[np.argmax(beat)]:+.0f} ms, "
              f"R amplitude {beat[np.argmax(beat)] - np.median(beat[i_r - 100:i_r - 59]):.3f} mV")

# %% [markdown]
# ### Figure 3: lowpass filtering of the QRS complex
# What to look for: on the QRS complex (zoom), the linear-phase lowpass (black) is centered on the
# original R wave (gray) and is only smoothed. Its R-peak moves by at most 2 ms, its width at half
# height by 1 ms, and its amplitude drops by 0.09-0.15 mV, as with any 40 Hz lowpass. The Butterworth
# filter (red) delays the R-peak by 9-11 ms and widens the R wave by 7-9 ms (27 to 34 ms in lead II).
# It also makes the complex asymmetric: a change of shape, not only of bandwidth.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
zoom = (t_beat >= -60) & (t_beat <= 100)
for v, name in zip(ax, leads):
    for k, beat in beats_lp[name].items():
        c, lw = ("0.6", 4) if k == "original" else (colors[k], 1.3)
        v.plot(t_beat[zoom], beat[zoom], color=c, linewidth=lw, label=k)
    v.set_title(f"Lead {name}")
    v.set_xlabel("Time from the R-peak (ms)")
    v.grid(True)
ax[0].set_ylabel("Amplitude (mV)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle("Figure 3. Median QRS complex filtered by three lowpass filters of similar magnitude")

# %% [markdown]
# ### Highpass filters: the ST level
# The 4001-tap linear-phase highpass at 0.67 Hz against a causal first-order Butterworth highpass at
# the same cut-off, and at the 0.05 Hz of the recommendations.
# %%
h_hp = filters["highpass 0.67 Hz"]
hp_iir = {f: butter(1, f / (fs / 2), "high") for f in (0.67, 0.05)}
beats_hp = {}
for name, x in leads.items():
    beats_hp[name] = {"original": median_beat(x),
                      "linear-phase FIR, 0.67 Hz": median_beat(apply_fir(h_hp, x)),
                      "Butterworth IIR, 0.67 Hz": median_beat(lfilter(*hp_iir[0.67], x)),
                      "Butterworth IIR, 0.05 Hz": median_beat(lfilter(*hp_iir[0.05], x))}
    print(f"Lead {name}: ST level at R + 80 ms (uV): " + ", ".join(
        f"{k} {measures(beat)[1]:.0f}" for k, beat in beats_hp[name].items()))

# %% [markdown]
# ### Figure 4: highpass filtering and the ST segment
# What to look for: the linear-phase 0.67 Hz highpass (black) keeps the ST segment and the T wave of
# the original beat (gray); the ST level at R + 80 ms changes by 4-19 uV. The causal Butterworth at
# the same cut-off (red) lowers the ST segment after the large R wave, by 111 uV in lead II and
# 271 uV in V5. That is in the range of the clinical ST criteria, which are around 100 uV. At 0.05 Hz
# (orange) the causal filter changes the ST level by only 1-24 uV, as the recommendations intend.
# %%
hp_colors = {"original": ("0.6", 4), "linear-phase FIR, 0.67 Hz": ("k", 1.3),
             "Butterworth IIR, 0.67 Hz": ("C3", 1.3), "Butterworth IIR, 0.05 Hz": ("C1", 1.3)}
fig, ax = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
for v, name in zip(ax, leads):
    for k, beat in beats_hp[name].items():
        base = np.median(beat[i_r - 100:i_r - 59])
        v.plot(t_beat, beat - base, color=hp_colors[k][0], linewidth=hp_colors[k][1], label=k)
    v.axvline(80, color="0.4", linestyle=":")
    v.set_title(f"Lead {name} (PR baseline at 0; dotted: R + 80 ms)")
    v.set_xlabel("Time from the R-peak (ms)")
    v.set_ylim(-0.5, 1.0)
    v.grid(True)
ax[0].set_ylabel("Amplitude from the PR baseline (mV)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle("Figure 4. Median beat highpass filtered at 0.67 Hz: linear-phase FIR against a causal IIR filter")

# %% [markdown]
# ## Filter length and accuracy
# The RMS error of the magnitude (linear) of the lowpass and of the highpass versus the filter
# length. The error is evaluated on a grid of 0.05 Hz from 0 to fs/2, finer than the 0.25 Hz bins of
# the design, so that it includes the response between the bins.
# %%
len_sweep = np.array([51, 101, 201, 401, 801, 1601, 3201])
rms_err = {}
for k in ("lowpass 35-45 Hz", "highpass 0.67 Hz"):
    T = target_functions[k](f_fine)
    rms_err[k] = np.array([np.sqrt(np.mean((np.abs(freqz(design(targets[k], m), 1, f_fine, fs=fs)[1]) - T) ** 2))
                           for m in len_sweep])
    print(f"{k}: RMS magnitude error per length:",
          dict(zip(len_sweep.tolist(), [float(f"{e:.2g}") for e in rms_err[k]])))

# %% [markdown]
# ### Figure 5: the length/accuracy trade-off
# What to look for: the error falls quickly once the filter is longer than the inverse of the
# narrowest transition of the target (10 Hz for the lowpass: about 100 taps, 0.37 Hz for the
# highpass: several thousand taps); every doubling of the length doubles the delay to be removed and
# the cost of the filtering, and needs a record longer than the filter.
# %%
fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
for k, c in (("lowpass 35-45 Hz", "C0"), ("highpass 0.67 Hz", "C3")):
    ax.loglog(len_sweep, rms_err[k], "o-", color=c, label=k)
ax.set_xlabel("Filter length (taps; delay = (length - 1)/2 ms at 1 kHz)")
ax.set_ylabel("RMS magnitude error")
ax.grid(True, which="both")
ax.legend()
ax.set_title("Figure 5. Accuracy of the linear-phase design versus the filter length")
plt.show()
