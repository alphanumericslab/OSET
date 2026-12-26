r"""Oscillatory modes of a signal in a sliding window: AR modal analysis (modal_analysis_ar) and least-squares
linear dynamics (linear_dynamics_identify_ls), on a synthetic resonance and on a real heart rate series.

Many physiological series are driven oscillations: the heart rate oscillates with respiration (about 0.25 Hz at
rest) and with the baroreflex (the Mayer waves, about 0.1 Hz). A spectrum shows where the power is; a modal
analysis asks a different question: is the series, locally, one damped oscillator, and with which frequency and
decay time?

* `modal_analysis_ar` fits an autoregressive (AR) model in every window and expands its transfer function in
  partial fractions: each pair of complex conjugate poles is a damped sinusoid with a frequency, a decay time
  and a share of the modal power. The largest share (the *dominance*) is compared with that of shuffled
  surrogates, because an AR fit returns poles for white noise too.
* `linear_dynamics_identify_ls` fits $x(n+1) = A(n)\,x(n)$ by least squares in every window; the eigenvalues of
  $A$ are the same kind of modes, for a multichannel signal (here the delay embedding of the series).

What to look for: both methods follow the resonance of the synthetic signal as it jumps from 0.25 to 0.10 Hz;
in the real heart rate the dominant mode moves between the low-frequency and the respiratory bands, and exceeds
the surrogate threshold in only part of the windows.

Python twin of matlab/examples/generic/example_modal_analysis_ar.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import randn
from oset.ecg.peak_detection import peak_det_local_search
from oset.generic.filters import butterworth_filter_zero_phase
from oset.generic.modeling import linear_dynamics_identify_ls, modal_analysis_ar

# %% [markdown]
# ## A resonance that changes its frequency
# White noise drives a second-order resonance with poles $r\,e^{\pm j 2\pi f_0/f_s}$, $r = 0.97$, sampled at
# $f_s = 4$ Hz: $f_0 = 0.25$ Hz during the first 400 s and 0.10 Hz during the next 400 s. Its decay time is
# $-1/(f_s \ln r) = 8.2$ s. The amplitude is unitless.
# %%
fs = 4.0  # Hz
r0 = 0.97
n_half = 1600  # samples (400 s)
e = randn(1, 2 * n_half).ravel()
x = np.concatenate([lfilter([1], [1, -2 * r0 * np.cos(2 * np.pi * f0 / fs), r0 ** 2], e[k * n_half:(k + 1) * n_half])
                    for k, f0 in enumerate((0.25, 0.10))])
t = np.arange(x.size) / fs  # s
f_true = np.where(t < n_half / fs, 0.25, 0.10)

# %% [markdown]
# ## AR modal analysis
# AR models of order 4 (Burg's method) in windows of 240 samples (60 s), every 10 s, with 5 surrogates. The time
# of a window is its middle.
# %%
order, wlen, step = 4, 240, 40
modes = modal_analysis_ar(x, fs, order, wlen, step, "burg", 5)
t_ar = (modes["last"] - (wlen + order - 1) / 2) / fs  # s, middle of each window
f_ar = modes["dominant_freq"]
print(f"surrogate threshold of the dominance (99th percentile): {modes['dominance_threshold']:.2f}")
print(f"windows above the threshold: {100 * np.mean(modes['dominance'] > modes['dominance_threshold']):.0f} %")

# %% [markdown]
# ## The same modes from least-squares linear dynamics
# The series is embedded in two dimensions, $[x(n), x(n-1)]$: a second-order resonance is then a first-order
# vector process, and the angle of the first eigenvalue of its transition matrix is the frequency of the mode.
# %%
embedded = np.vstack([x[1:], x[:-1]])
A, eigenvalues, Q, last = linear_dynamics_identify_ls(embedded, wlen, step)
t_ls = (last + 1 - wlen / 2) / fs  # s, middle of each window (one sample of embedding delay)
f_ls = np.abs(np.angle(eigenvalues[0])) * fs / (2 * np.pi)  # Hz
tau_ls = -1 / (fs * np.log(np.abs(eigenvalues[0])))  # s

# %% [markdown]
# ## Frequency of the dominant mode
# The frequency of the resonance (black), the dominant mode of the AR modal analysis (blue) and the mode of the
# least-squares dynamics (red), in Hz, against the time of the window middle. What to look for: both estimates
# sit on 0.25 Hz, then on 0.10 Hz, and cross from one to the other within one window length (60 s) around the
# change at 400 s.
# %%
plt.figure(figsize=(10, 3.5))
plt.plot(t, f_true, "k", label="resonance frequency")
plt.plot(t_ar, f_ar, "b.-", label="modal_analysis_ar: dominant mode")
plt.plot(t_ls, f_ls, "r.--", label="linear_dynamics_identify_ls: first eigenvalue")
plt.xlabel("time (s)")
plt.ylabel("frequency (Hz)")
plt.ylim(0, 0.5)
plt.title("Both methods follow the jump of the resonance frequency")
plt.legend(loc="upper right")
plt.grid(True)

# %% [markdown]
# ## Dominance against the surrogates
# The share of the dominant mode in the modal power (blue, unitless) and the 99th percentile of the same quantity
# over the shuffled surrogates (red dashed). What to look for: the blue curve stays close to 1, also through the
# change at 400 s, where the model follows the transition with one pair of poles at an intermediate frequency: a
# resonance is a single mode. The red threshold is itself high (0.9 or more): with only four poles, white noise
# often seems to have a dominant mode, which is why the dominance is read against surrogates and not on its own.
# %%
plt.figure(figsize=(10, 3))
plt.plot(t_ar, modes["dominance"], "b.-", label="dominance of the signal")
plt.axhline(modes["dominance_threshold"], color="r", linestyle="--", label="surrogate threshold (99th percentile)")
plt.xlabel("time (s)")
plt.ylabel("share of the modal power")
plt.ylim(0, 1.05)
plt.title("One mode carries the modal power of the resonance")
plt.legend(loc="lower left")
plt.grid(True)

# %% [markdown]
# ## A real heart rate series
# Lead 1 of the sample record ecg_0005 (QT Database, 15 min at 250 Hz, in mV). The R-peaks are detected
# (`peak_det_local_search`, two rounds from 1.2 Hz), the instantaneous heart rate $60/RR$ (beats per minute) is
# interpolated at 4 Hz and band-pass filtered between 0.04 and 0.5 Hz, the band of the short-term heart rate
# variability.
# %%
rec = load_sample("ecg_0005")
fs_ecg = rec["fs"]
ecg = butterworth_filter_zero_phase(rec["data"][0], fs_ecg, [1, 40], "bandpass", 2)
peak_indexes = np.asarray(peak_det_local_search(ecg, 1.2 / fs_ecg, None, 2)[1], dtype=int).ravel()
rr = np.diff(peak_indexes) / fs_ecg  # s
t_beats = peak_indexes[1:] / fs_ecg  # s
t_hr = np.arange(np.ceil(t_beats[0] * fs), np.floor(t_beats[-1] * fs) + 1) / fs  # s, 4 Hz grid
hr = butterworth_filter_zero_phase(np.interp(t_hr, t_beats, 60 / rr), fs, [0.04, 0.5], "bandpass", 2)  # bpm

# %% [markdown]
# ## Modes of the heart rate
# AR models of order 8 in windows of 60 s, every 10 s, with 5 surrogates.
# %%
order_hr = 8
modes_hr = modal_analysis_ar(hr, fs, order_hr, wlen, step, "burg", 5)
t_modes = t_hr[0] + (modes_hr["last"] - (wlen + order_hr - 1) / 2) / fs  # s
f_hr = modes_hr["dominant_freq"]
above = modes_hr["dominance"] > modes_hr["dominance_threshold"]
print(f"heart rate: median dominant frequency {np.nanmedian(f_hr):.2f} Hz; "
      f"{100 * np.mean(above):.0f} % of the windows above the surrogate threshold "
      f"({modes_hr['dominance_threshold']:.2f})")

# %% [markdown]
# ## Dominant mode of the heart rate
# Top: the heart rate oscillations (bpm, band 0.04 to 0.5 Hz). Bottom: the frequency of the dominant mode of each
# window (Hz); filled markers are the windows whose dominance exceeds the surrogate threshold. The gray band is
# the low-frequency band (0.04 to 0.15 Hz) and the green band the high-frequency, respiratory band (0.15 to
# 0.4 Hz). What to look for: the heart rate is not a single oscillator: the dominant mode alternates between the
# two bands, and most of the windows that pass the surrogate test (filled) are in the low-frequency band.
# %%
fig, ax = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
ax[0].plot(t_hr, hr, "b")
ax[0].set_ylabel("heart rate oscillation (bpm)")
ax[0].set_title("Heart rate of ecg_0005, band 0.04-0.5 Hz")
ax[0].grid(True)
ax[1].axhspan(0.04, 0.15, color="0.85", label="LF band (0.04-0.15 Hz)")
ax[1].axhspan(0.15, 0.4, color="#d5f0d5", label="HF band (0.15-0.4 Hz)")
ax[1].plot(t_modes[~above], f_hr[~above], "o", mfc="none", mec="b", label="dominant mode, below the threshold")
ax[1].plot(t_modes[above], f_hr[above], "bo", label="dominant mode, above the threshold")
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("frequency (Hz)")
ax[1].set_ylim(0, 0.5)
ax[1].set_title("The dominant mode alternates between the LF and HF bands")
ax[1].legend(loc="upper right", ncol=2, fontsize=8)
ax[1].grid(True)
fig.tight_layout()
plt.show()
