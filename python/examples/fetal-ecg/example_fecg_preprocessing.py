"""Preprocessing of a noisy maternal-fetal recording: lowpass/bandpass filters and wavelet denoising.

Abdominal maternal-fetal recordings are noisy, and a preprocessing stage is needed before fetal
ECG extraction. This example applies three simple preprocessing steps in cascade to a recording with
added white and colored (random-walk) noise:

* a zero-phase lowpass filter (-3 dB at 100 Hz; the record is sampled at 250 Hz, and the 150 Hz of
  the legacy script was above the Nyquist frequency, where `lp_filter_zero_phase` aliases it to the
  same 100 Hz filter), which removes the white noise above 100 Hz;
* a bandpass filter (the lowpass output minus its 0.01 Hz lowpass), which removes the offset and the
  slowest part of the random-walk drift;
* wavelet denoising (`wden`, Daubechies db4, 8 levels, SURE soft thresholds rescaled at each level).

What to look for: the time plots of one channel after each step, the power spectral densities of the
original and noisy channels, and the printed RMS errors of each step against the original recording
(all channels, in the units of the record, which are not documented). In this run the errors are
about 33 (noisy), 33 (lowpass), 22 (bandpass) and 33 to 34 (wavelet; the decimals depend on the
noise draw, since the normal generators of MATLAB and Python agree only statistically): the noise is
dominated by the random walk, most of whose power is below 1 Hz and stays after the 0.01 Hz cut-off,
and with these settings the wavelet step does not reduce the error. Try a higher cut-off of the
baseline filter (e.g. 0.5 Hz).

Python twin of matlab/examples/fetal-ecg/example_fecg_preprocessing.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch, randn, wden
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng

# %% [markdown]
# ## Noisy data
# The DaISy recording with white noise (standard deviation 5) and colored random-walk noise (the
# cumulative sum of white noise of unit variance).
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
L, N = data.shape
rng(0)  # noise seed, so that the printed errors are reproducible
wgn = randn(L, N)
colored = np.cumsum(randn(L, N), axis=1)
x = data + 5 * wgn + 1 * colored

# %% [markdown]
# ## Filters and wavelet denoising
# %%
ylp = lp_filter_zero_phase(x, 100 / fs)
ybpf = ylp - lp_filter_zero_phase(ylp, 0.01 / fs)
ywdn = np.array([wden(ybpf[k], "rigrsure", "s", "mln", 8, "db4") for k in range(L)])
rms_errors = [np.sqrt(np.mean((y - data) ** 2)) for y in (x, ylp, ybpf, ywdn)]
print("RMS error to the original (noisy, LPF, BPF, wavelet):", np.round(rms_errors, 1))

# %% [markdown]
# ## Results
# **Figure: channel 1 after each step, against the original recording, 2 to 5 s.** One panel per
# step, on the same amplitude axis (a.u.: the units of the record are not documented); the panel
# titles give the RMS error of the step on this channel. The random-walk drift stays in every
# output and dominates the error: the lowpass filter changes little, the bandpass filter removes
# part of the drift, and on this channel the wavelet step smooths the remaining noise (on other
# channels it raises the error, see the printed errors of all channels).
# %%
t = np.arange(N) / fs
ch = 0
z = (t >= 2) & (t <= 5)
steps = ((x, "noisy input"), (ylp, "lowpass (100 Hz)"), (ybpf, "bandpass (0.01-100 Hz)"), (ywdn, "wavelet denoised"))
fig, axs = plt.subplots(4, 1, figsize=(14, 10), sharex=True, sharey=True)
for ax, (y, name), color in zip(axs, steps, ("0.5", "tab:green", "tab:cyan", "tab:purple")):
    ax.plot(t[z], data[ch, z], "k", linewidth=1, label="original")
    ax.plot(t[z], y[ch, z], color=color, linewidth=1, label=name)
    ax.set_title(f"{name}: RMS error {np.sqrt(np.mean((y[ch] - data[ch]) ** 2)):.1f} on channel 1")
    ax.set_ylabel("amplitude (a.u.)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## What each step removed
# **Figure: what each step removed (channel 1, 2 to 5 s).** The lowpass filter removes broadband
# white noise; the baseline filter removes a slow ramp, a small part of the drift; the wavelet step
# removes the noise and the slow fluctuations between the beats, and leaves the QRS complexes.
# %%
removed = ((x - ylp, "removed by the lowpass filter"), (ylp - ybpf, "removed by the baseline (0.01 Hz) filter"),
           (ybpf - ywdn, "removed by the wavelet denoising"))
fig, axs = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True)
for ax, (y, name) in zip(axs, removed):
    ax.plot(t[z], y[ch, z], "tab:red", linewidth=1)
    ax.set_title(name)
    ax.set_ylabel("amplitude (a.u.)")
    ax.grid(True)
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Power spectral densities
# **Figure: power spectral densities of the original and noisy channel 1.** The white noise raises
# the floor at all frequencies; the random walk raises the low frequencies.
# %%
plt.figure(figsize=(14, 4.5))
for sig, lbl in ((data, "original"), (x, "noisy")):
    p, f = pwelch(sig[ch], None, None, 1024, fs)
    plt.plot(f, 10 * np.log10(p), label=lbl)
plt.grid(True)
plt.legend(loc="upper right")
plt.xlabel("Frequency (Hz)")
plt.ylabel("PSD (dB/Hz)")
plt.title("Power spectral density, channel 1")
plt.show()
