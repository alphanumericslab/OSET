"""Band-pass, low-pass, complex band-pass and equalizing filters, and causal polyphase decimation, on an abdominal ECG.

An abdominal ECG with an added 50 Hz power-line interference is filtered by the DFT-domain band-pass
filters (bp_filter_dft_varlen, bp_filter_dft_windowed), a zero-phase second-order low-pass
(lp_filter_zero_phase_2nd) and Butterworth filters (butterworth_filter_zero_phase); the 50 Hz
component itself is extracted by the complex band-pass filters (bp_filter_complex_ma_alt,
bp_filter_complex_ma_fixed_tap, bp_filter_complex_equiripple); the power-line peak is reduced by
frequency-domain equalization (freq_domain_equalizer); and the record is decimated block by block by
a causal polyphase filter (polyphase_decimate_causal).

A band-pass filter keeps the frequencies of interest (for the ECG, about 1 to 40 Hz) and removes
the baseline wander below and the noise and power-line interference above. OSET has several kinds:
DFT-domain filters (a mask on the Fourier transform of the whole record: zero phase, sharp edges),
recursive filters run forward and backward (zero phase), and complex band-pass filters that shift a
band to zero frequency, low-pass filter it and shift it back, which extract a narrow component such
as the 50 Hz interference with its amplitude and phase. Frequency-domain equalization flattens the
narrow spectral peaks without a notch per peak, and polyphase decimation reduces the sampling rate
after an anti-aliasing filter, in blocks, as in real-time processing.

What to look for: the 50 Hz amplitude printed for each output (10 a.u. in the input; close to zero
after the DFT band-pass filters; only reduced by the recursive filters, whose roll-off between their
40 Hz cutoff and 50 Hz is gradual; about 10 a.u. in the extracted 50 Hz components), and the
block-wise decimation that equals the decimation of the whole record. Try other bands, windows and
block lengths.

Notes on MATLAB/Python: the equiripple prototype of bp_filter_complex_equiripple is designed by
firpmord/firpm in MATLAB and by its scipy port in Python; the other outputs agree to rounding.

Python twin of matlab/examples/generic/example_bandpass_filters.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.generic.filters import (
    bp_filter_complex_equiripple,
    bp_filter_complex_ma_alt,
    bp_filter_complex_ma_fixed_tap,
    bp_filter_dft_varlen,
    bp_filter_dft_windowed,
    butterworth_filter_zero_phase,
    freq_domain_equalizer,
    lp_filter_zero_phase_2nd,
)
from oset.generic.resampling import polyphase_decimate_causal

# %% [markdown]
# ## Data
# 10 s of the abdominal ECG fetal_ecg_0006 (fs = 1600 Hz; amplitude units not documented, written
# "a.u." below), with its mean removed. This excerpt has little power-line interference: a 50 Hz
# sinusoid of amplitude 10 a.u. (about a third of the RMS of the ECG) is added, so that the filters
# can be judged against a known interference. The helper amp50 returns the amplitude of the 50 Hz
# component of a signal from its DFT: with 10 s of signal, 50 Hz falls exactly on DFT bin 500.
# %%
rec = load_sample("fetal_ecg_0006")
fs = rec["fs"]  # Hz
duration = 10  # s
N = round(duration * fs)
x = rec["data"][0, :N]
x = x - np.mean(x)
t = np.arange(N) / fs  # s
f_mains = 50.0  # Hz: the power-line frequency of the recording
a_mains = 10.0  # a.u.: amplitude of the added interference
phase_mains = 0.4  # rad: its phase at t = 0
x = x + a_mains * np.sin(2 * np.pi * f_mains * t + phase_mains)


def amp50(y):
    y = np.ravel(y)
    return 2 * np.abs(np.sum(y * np.exp(-1j * 2 * np.pi * f_mains * np.arange(len(y)) / fs))) / len(y)


print(f"input: RMS {np.sqrt(np.mean(x ** 2)):.3f} a.u., 50 Hz amplitude {amp50(x):.3f} a.u.")
f_dft = np.arange(N) * fs / N  # Hz: the DFT bins


def spec_db(y):
    return 20 * np.log10(np.abs(np.fft.fft(np.ravel(y))) / N + np.finfo(float).eps)  # dB (a.u.)


# %% [markdown]
# ## Band-pass and low-pass filters (1-40 Hz)
# bp_filter_dft_varlen applies a rectangular DFT mask between 1 and 40 Hz with a DFT of 2^14 points
# (zero-padded); bp_filter_dft_windowed weights the band 1-39 Hz (center 20 Hz, width 38 Hz) by a
# Hamming window (full gain at the center of the band only: the QRS complexes are attenuated);
# lp_filter_zero_phase_2nd is a second-order low-pass run forward and backward (zero phase) at 40 Hz;
# butterworth_filter_zero_phase is a Butterworth band-pass 1-40 Hz of order 4 run forward and backward
# (sosfiltfilt).
#
# What to look for: the input (gray) and the outputs over 2 s, the two DFT-domain filters in the middle
# panel and the two recursive filters in the bottom one. The DFT filters remove the baseline wander and
# the 50 Hz ripple; the windowed one also shrinks the QRS complexes; the Butterworth band-pass keeps a
# faint ripple; the low-pass keeps the baseline wander (it has no low cutoff) and part of the ripple.
# %%
f_low, f_high = 1.0, 40.0  # Hz: the ECG band
n_dft = 2 ** 14  # points: a power of two longer than the record
bw_order = 4  # order of the Butterworth prototype (the band-pass has twice this order)


def bandpass_outputs(v):
    return {"bp_filter_dft_varlen": bp_filter_dft_varlen(v, f_low / fs, f_high / fs, n_dft),
            "bp_filter_dft_windowed": bp_filter_dft_windowed(v, 20 / fs, 38 / fs, "hamming"),
            "lp_filter_zero_phase_2nd": lp_filter_zero_phase_2nd(v, f_high / fs),
            "butterworth_filter_zero_phase": butterworth_filter_zero_phase(v, fs, [f_low, f_high], btype="bandpass",
                                                                           order=bw_order)}


outputs = bandpass_outputs(x)
names = list(outputs)
for name, y in outputs.items():
    y = np.real(np.ravel(y))
    print(f"{name:30s} RMS {np.sqrt(np.mean(y ** 2)):.3f} a.u., 50 Hz amplitude {amp50(y):.4f} a.u.")
fig, ax = plt.subplots(3, 1, figsize=(14, 8.4), sharex=True, sharey=True, layout="constrained")
ax[0].plot(t, x, color="0.4", lw=0.8)
ax[0].set_title("Input: abdominal ECG + 50 Hz interference", fontsize=10)
for k, (row, title) in enumerate(((1, "DFT-domain filters: baseline and 50 Hz removed"),
                                  (2, "Recursive zero-phase filters: the low-pass keeps the baseline"))):
    ax[row].plot(t, x, color="0.8", lw=0.8, label="input")
    for m in (2 * k, 2 * k + 1):
        ax[row].plot(t, np.real(np.ravel(outputs[names[m]])), color=f"C{m}", lw=1.1, label=names[m])
    ax[row].set_title(title, fontsize=10)
    ax[row].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
for a_ in ax:
    a_.set_ylabel("ECG (a.u.)")
    a_.grid(True)
ax[0].set_xlim(1, 3)
ax[0].set_ylim(-80, 90)
ax[-1].set_xlabel("time (s)")
fig.suptitle("1-40 Hz filters on an abdominal ECG")
plt.show()

# %% [markdown]
# ## Frequency responses
# The magnitude response of each filter, measured on a unit impulse at the middle of a record of the
# same length (the DFT of the output: every filter here is linear and zero phase or nearly so).
#
# What to look for: at 50 Hz (dashed) the rectangular DFT mask is near -60 dB (the leakage of its
# zero-padded DFT) and the windowed one is zero (below the plot) beyond 39 Hz; the Butterworth
# band-pass is about -20 dB and the second-order low-pass only about -5 dB, which is why they only
# attenuate the interference. The Hamming taper of the windowed filter falls to 0.08 (-22 dB) at the
# edges of its band, which is why it shrinks the QRS complexes. Below 1 Hz the band-pass filters cut
# the baseline wander, the low-pass passes it.
# %%
impulse = np.zeros(N)
impulse[N // 2] = 1.0
H = bandpass_outputs(impulse)
plt.figure(figsize=(14, 5))
for k, name in enumerate(names):
    Hk = np.abs(np.fft.fft(np.real(np.ravel(H[name]))))
    plt.semilogx(f_dft[1:N // 2], 20 * np.log10(Hk[1:N // 2] + 1e-12), color=f"C{k}", lw=1.5, label=name)
for f_ in (f_low, f_high):
    plt.axvline(f_, color="0.5", ls=":")
plt.axvline(f_mains, color="k", ls="--", label="50 Hz")
plt.ylim(-100, 5)
plt.xlim(0.1, fs / 2)
plt.xlabel("frequency (Hz)")
plt.ylabel("|H(f)| (dB)")
plt.title("Magnitude responses: only the DFT filters are deep at 50 Hz (dotted: the 1 and 40 Hz band edges)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
plt.grid(True, which="both")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Extracting the 50 Hz component
# The complex band-pass filters keep a narrow band around 50 Hz: bp_filter_complex_ma_alt (moving
# averages, band 4 Hz, order 2), bp_filter_complex_ma_fixed_tap (a 101-tap moving average: a
# complex, one-sided output whose real part is the component at half its amplitude, see its help)
# and bp_filter_complex_equiripple (an equiripple low-pass prototype of band 4 Hz, transition factor
# 0.5: a wide transition, hence a short filter; with factors close to 1 the equiripple design of so
# narrow a band at 1600 Hz may not converge). The amplitude of the 50 Hz component of each real
# output is compared with the input's.
#
# What to look for: the outputs, over 0.2 s, on the added interference (dashed): they follow its
# amplitude and phase (the shift back to 50 Hz restores the phase), and the ECG content near 50 Hz
# makes their amplitude fluctuate.
# %%
bw50 = 4.0  # Hz: the band kept around 50 Hz
ma_order = 2  # number of cascaded moving averages
n_taps = 101  # taps of the fixed moving average (about 63 ms at 1600 Hz)
transition = 0.5  # transition sharpness of the equiripple prototype (0 < factor < 1)
comp = {"bp_filter_complex_ma_alt": np.real(np.ravel(bp_filter_complex_ma_alt(x, f_mains / fs, bw50 / fs, ma_order))),
        "bp_filter_complex_ma_fixed_tap": 2 * np.real(np.ravel(bp_filter_complex_ma_fixed_tap(x, f_mains / fs,
                                                                                              n_taps))),
        "bp_filter_complex_equiripple": np.real(np.ravel(bp_filter_complex_equiripple(x, f_mains / fs, bw50 / fs,
                                                                                      transition)))}
plt.figure(figsize=(14, 4.4))
for name, y in comp.items():
    print(f"{name:30s} 50 Hz amplitude {amp50(y):.3f} a.u.")
    plt.plot(t, y, lw=1, label=name)
plt.plot(t, a_mains * np.sin(2 * np.pi * f_mains * t + phase_mains), "k--", label="added interference")
plt.xlim(1, 1.2); plt.grid(True); plt.xlabel("time (s)"); plt.ylabel("50 Hz component (a.u.)")
plt.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
plt.title("Extracted 50 Hz components: they follow the added interference (dashed); the ECG near 50 Hz adds fluctuations")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Frequency-domain equalization
# freq_domain_equalizer smooths the magnitude of the DFT of each channel across frequency (a
# Tikhonov smoothness prior of order 2, regularization 10) and keeps its phase. It takes channels x
# samples: the 10 s above and the next 10 s of the record are equalized as two channels.
#
# What to look for: left, the whole magnitude spectrum before and after (logarithmic frequency axis):
# the equalizer is not a notch, it smooths the magnitude of every bin, over the whole spectrum; the
# narrow 50 Hz line, far above its neighbors, is the most reduced. Right, a zoom on 30-70 Hz.
# %%
x2 = rec["data"][0, N:2 * N]
x2 = x2 - np.mean(x2)
eq_params = {"diff_order_or_filter_coefs": 2, "lambda": 10}  # second-order differences; moderate smoothing
y_eq = freq_domain_equalizer(np.vstack([x, x2]), "GLOBAL_EQ", eq_params)
print(f"freq_domain_equalizer: 50 Hz amplitude {amp50(x):.3f} -> {amp50(y_eq[0]):.3f} a.u.; correlation of the "
      f"output with the input {np.corrcoef(x, y_eq[0])[0, 1]:.2f}")
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), width_ratios=[1.6, 1], layout="constrained")
pos = slice(1, N // 2)
ax[0].semilogx(f_dft[pos], spec_db(x)[pos], color="0.6", lw=0.6, label="input")
ax[0].semilogx(f_dft[pos], spec_db(y_eq[0])[pos], "r", lw=0.6, label="freq_domain_equalizer")
ax[0].set_xlim(0.1, fs / 2)
ax[0].set_title("Whole spectrum: every bin is smoothed, not only 50 Hz", fontsize=10)
ax[1].plot(f_dft, spec_db(x), color="0.6", label="input")
ax[1].plot(f_dft, spec_db(y_eq[0]), "r", label="freq_domain_equalizer")
ax[1].set_xlim(30, 70)
ax[1].set_title("30-70 Hz: the 50 Hz line is reduced toward its neighborhood", fontsize=10)
for a_ in ax:
    a_.set_ylim(-60, 10)
    a_.grid(True, which="both")
    a_.set_xlabel("frequency (Hz)")
    a_.set_ylabel("magnitude (dB re 1 a.u.)")
    a_.legend(loc="upper right", fontsize=8)
plt.show()

# %% [markdown]
# What to look for: the input and the equalized signal over 2 s (top: the broad negative QRS complexes are
# maternal, the narrow positive ones fetal) and over the shaded 0.5 s (bottom). Since every bin's magnitude
# changed, the waveform changes too (the printed correlation with the input is about 0.9): the 50 Hz ripple
# is smaller, and the ECG waves are reshaped as well.
# %%
w05 = (t >= 1.3) & (t < 1.8)  # the zoom
fig, ax = plt.subplots(2, 1, figsize=(14, 7.4), layout="constrained")
for a_, w_ in zip(ax, ((t >= 1.0) & (t < 3.0), w05)):
    a_.plot(t[w_], x[w_], color="0.6", lw=1.0, label="input")
    a_.plot(t[w_], y_eq[0][w_], "r", lw=1.0, label="freq_domain_equalizer")
    a_.set_xlim(t[w_][0], t[w_][-1])
    a_.grid(True)
    a_.set_xlabel("time (s)")
    a_.set_ylabel("ECG (a.u.)")
ax[0].axvspan(1.3, 1.8, color="tab:blue", alpha=0.1, lw=0)
ax[0].set_title("Several maternal and fetal beats (shaded: the zoom)", fontsize=10)
ax[1].set_title("One fetal and one maternal QRS complex", fontsize=10)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
fig.suptitle("Equalized ECG: a smaller 50 Hz ripple, and reshaped ECG waves")
plt.show()

# %% [markdown]
# ## Causal polyphase decimation in blocks
# The record is decimated by 4 (1600 Hz -> 400 Hz) with an anti-aliasing FIR low-pass: a 101-tap
# Hamming-windowed sinc with its cutoff at 0.1 of the input sampling frequency (160 Hz, below the
# output Nyquist frequency of 200 Hz). polyphase_decimate_causal runs the filter in its polyphase
# form and returns the state of the filter, so that consecutive blocks (here of 2.5 s) give exactly
# the decimation of the whole record (MATLAB's filter followed by keeping one sample in four). The
# printed difference between the block-wise and the whole-record decimation is at rounding level.
#
# What to look for: the same 2 s (top) and the shaded 0.4 s (bottom), where the single samples are visible.
# The decimated samples (dots) follow the input, delayed by the group delay of the linear-phase filter,
# (101 - 1)/2 = 50 input samples (31 ms).
# %%
dec_rate = 4  # decimation factor
n_fir = 101  # taps of the anti-aliasing filter
fc_aa = 0.1  # cutoff, normalized by the input sampling frequency
n = np.arange(n_fir) - (n_fir - 1) / 2
h = np.full(n_fir, 2 * fc_aa)
nz = n != 0
h[nz] = np.sin(2 * np.pi * fc_aa * n[nz]) / (np.pi * n[nz])
h = h * (0.54 - 0.46 * np.cos(2 * np.pi * np.arange(n_fir) / (n_fir - 1)))  # Hamming window
direct = lfilter(h, [1.0], x)[::dec_rate]
block_len = round(2.5 * fs)  # samples: 2.5 s blocks
blocks, state = [], None
for start in range(0, N, block_len):
    yb, state = polyphase_decimate_causal(x[start:start + block_len], h, dec_rate, state)
    blocks.append(np.ravel(yb))
blocks = np.concatenate(blocks)
L = min(len(blocks), len(direct))
print(f"polyphase decimation: {N} -> {len(blocks)} samples, |blocks - direct| = "
      f"{np.linalg.norm(blocks[:L] - direct[:L]):.3e} a.u.")
fig, ax = plt.subplots(2, 1, figsize=(14, 7.4), layout="constrained")
for a_, lim, ms in zip(ax, ((1.0, 3.0), (1.3, 1.7)), (0, 4)):
    a_.plot(t, x, color="0.7", label="input (1600 Hz)")
    a_.plot(np.arange(L) * dec_rate / fs, blocks[:L], ".-", ms=ms, lw=1, label="decimated in 2.5 s blocks (400 Hz)")
    a_.set_xlim(*lim)
    a_.set_ylim(-85, 100)
    a_.grid(True)
    a_.set_xlabel("time (s)")
    a_.set_ylabel("ECG (a.u.)")
ax[0].axvspan(1.3, 1.7, color="tab:blue", alpha=0.1, lw=0)
ax[0].set_title("Several maternal and fetal beats (shaded: the zoom)", fontsize=10)
ax[1].set_title("One fetal and one maternal QRS complex", fontsize=10)
ax[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
fig.suptitle("Causal decimation by 4: the anti-aliased samples follow the input, delayed by 50 input samples (31 ms)")
plt.show()
