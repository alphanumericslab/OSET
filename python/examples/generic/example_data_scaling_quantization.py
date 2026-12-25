r"""Scaling and quantization of biosignals: bit depth, range, clipping and what they cost.

Biomedical recordings are stored and transmitted as integers: an analog-to-digital converter (ADC)
delivers b-bit samples, and file formats such as WFDB and EDF store (usually 16-bit) integers with a
gain and an offset per channel to restore the physical units. Writing floating-point data to such
a file requires the same steps: remove an offset, choose a gain that maps the signal range onto the
integer range, and round. The gain sets the quantization step $\Delta$ (one integer unit, in
physical units), and with it the rounding error, uniform in $\pm\Delta/2$ with a power
$\Delta^2/12$. A range too wide for the signal wastes levels (a coarse step); a range too narrow
clips the large waves. For a full-scale sinusoid, each bit adds 6.02 dB to the signal to
quantization noise ratio (SQNR), $6.02 b + 1.76$ dB; a real biosignal, with a few tall waves (the
R-waves of the ECG) above a small typical amplitude, uses the range less efficiently.

`data_scaling_quantization` performs these steps per channel: optional mean removal, an optional
amplitude limitation ('clip' at a fixed level, or a soft 'tanh_sat' saturation at k standard
deviations; 'max_scale' for none), scaling to the full signed range $\pm(2^{b-1} - 1)$ and rounding;
it returns the integers, the offsets and gains, and the SQNR of each channel. This example uses it
on lead II of a 12-lead ECG (PTB database, 1 kHz, mV) and on an EEG segment (Bonn database, 173.61
Hz, uV), measures the SQNR against the theory, compares the scaling choices, checks the error
distribution, measures the effect of the bit depth on R-peak detection and R-wave amplitudes, and
writes the integers to a binary file and reads them back.

Python twin of matlab/examples/generic/example_data_scaling_quantization.m.
"""
import os
import sys
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import peak_det_likelihood
from oset.generic import data_scaling_quantization
from oset.generic.filters import lp_filter_zero_phase
from oset.io import read_binary_signal, write_binary_signal


def quantize(x, bits, method="max_scale", clip_level=None):
    """(reconstruction, SQNR in dB, gain, integers) of a single channel x by data_scaling_quantization."""
    params = {"plot_mode": "noplots", "quant_bits": bits, "remove_mean": True}
    if clip_level is not None:
        params["clip_level"] = clip_level
    if method == "tanh_sat":
        params["k_sigma_sat"] = 3
    q, bias, gains, _, snr, *_ = data_scaling_quantization(np.atleast_2d(x), method, params)
    return bias[0] + q[0].astype(float) / gains[0], snr[0], gains[0], q[0]


# %% [markdown]
# ## Data
# 10 s of lead II of a PTB record (mV), whose baseline wander is removed first (a 0.5 Hz zero-phase
# lowpass estimate subtracted, as the highpass filter of an ECG front end does), and one Bonn EEG
# segment (uV, 23.6 s). The crest factor (peak over RMS amplitude, after the mean removal) measures
# how much of the range the large waves take.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]                               # 1000 Hz
ecg = rec["data"][1, :int(10 * fs)]          # lead II (mV)
ecg = ecg - lp_filter_zero_phase(ecg, 0.5 / fs)  # baseline wander removal
t = np.arange(len(ecg)) / fs
eeg = load_sample("eeg_0002")["data"][0]     # Bonn EEG, set Z, segment 1 (uV)
crest = {}
for name, x in (("ECG", ecg), ("EEG", eeg)):
    xc = x - x.mean()
    crest[name] = np.max(np.abs(xc)) / np.std(xc)
    print(f"{name}: crest factor {crest[name]:.2f} ({20 * np.log10(crest[name]):.1f} dB; a sinusoid has 1.41, 3.0 dB)")

# %% [markdown]
# ### Figure 1: the ECG at 4, 8 and 12 bits
# What to look for: at 4 bits the ECG is a staircase and the error (bottom, up to about 115 uV) is as
# large as the P wave; at 8 bits the error is a few uV; at 12 bits it is below 0.4 uV. The error is
# bounded by half the quantization step $\Delta/2$ (dashed lines).
# %%
beat = (t >= 2.3) & (t < 3.3)                # one beat
fig, ax = plt.subplots(2, 3, sharex=True, figsize=(14, 7), layout="constrained")
for k, bits in enumerate((4, 8, 12)):
    y, snr, gain, _ = quantize(ecg, bits)
    ax[0, k].plot(t[beat], ecg[beat], "k", linewidth=1.5, label="original")
    ax[0, k].plot(t[beat], y[beat], "C3", linewidth=1, label=f"{bits} bits")
    ax[0, k].set_title(f"{bits} bits: step {1000 / gain:.3g} uV, SQNR {snr:.1f} dB")
    ax[0, k].legend(loc="upper right")
    ax[1, k].plot(t[beat], 1000 * (y[beat] - ecg[beat]), "C3", linewidth=1)
    for sgn in (1, -1):
        ax[1, k].axhline(sgn * 500 / gain, color="k", linestyle="--", linewidth=0.8)
    ax[1, k].set_xlabel("Time (s)")
    for a in ax[:, k]:
        a.grid(True)
ax[0, 0].set_ylabel("ECG (mV)")
ax[1, 0].set_ylabel("Quantization error (uV)")
fig.suptitle("Figure 1. Lead II quantized at 4, 8 and 12 bits (full-range scaling) and the quantization error")

# %% [markdown]
# ### Figure 2: SQNR versus bit depth
# The theory for a full-scale sinusoid is $6.02 b + 1.76$ dB. For a signal of crest factor $C$ that
# uses the whole range (its peak at full scale), the step is $\Delta = 2 x_{max} / 2^b$ and the SQNR
# becomes $6.02 b + 4.77 - 20 \log_{10} C$ dB.
# What to look for: the measured SQNRs grow by 6 dB per bit, as the theory says, but lie about 10 dB
# (EEG) and 13 dB (ECG) below the sinusoid line: the EEG and the ECG have crest factors of 4.6 and
# 6.6 (a sinusoid 1.41), so their typical samples use a small part of the range. The crest-factor
# lines match the measurements from 4 bits on.
# %%
bit_range = np.arange(2, 17)
sqnr = {name: np.array([quantize(x, b)[1] for b in bit_range]) for name, x in (("ECG", ecg), ("EEG", eeg))}
fig, ax = plt.subplots(figsize=(11, 6), layout="constrained")
ax.plot(bit_range, 6.02 * bit_range + 1.76, "k-", label="full-scale sinusoid: 6.02 b + 1.76 dB")
for (name, v), c in zip(sqnr.items(), ("C0", "C1")):
    ax.plot(bit_range, v, "o", color=c, label=f"{name}, measured")
    ax.plot(bit_range, 6.02 * bit_range + 4.77 - 20 * np.log10(crest[name]), "--", color=c,
            label=f"{name}, theory with its crest factor ({crest[name]:.2f})")
ax.set_xlabel("Bits")
ax.set_ylabel("SQNR (dB)")
ax.legend()
ax.grid(True)
ax.set_title("Figure 2. Signal to quantization noise ratio versus bit depth")

# %% [markdown]
# ### Figure 3: the choice of the scaling (8 bits)
# Four ways of setting the range of the 8-bit integers: the full range of the signal ('max_scale'),
# a robust range at the 99th percentile of the absolute amplitude ('clip'), a fixed range of +/-1 mV
# such as a fixed ADC gain ('clip'), and a soft tanh saturation at 3 standard deviations ('tanh_sat').
# What to look for: the full range keeps the R-waves at the cost of a coarser step; the narrower
# ranges give a finer step for the small waves, but clip (red dots) or compress the R-waves, and the
# SQNR, which includes this distortion, drops.
# %%
xc = ecg - ecg.mean()
p99 = np.percentile(np.abs(xc), 99)
cases = (("full range (max_scale)", "max_scale", None), (f"99th percentile, +/-{p99:.2f} mV (clip)", "clip", p99),
         ("fixed range, +/-1 mV (clip)", "clip", 1.0), ("tanh saturation at 3 SD (tanh_sat)", "tanh_sat", None))
two_beats = (t >= 2.3) & (t < 4.3)
fig, ax = plt.subplots(4, 1, sharex=True, sharey=True, figsize=(14, 11), layout="constrained")
for a, (title, method, level) in zip(ax, cases):
    y, snr, gain, _ = quantize(ecg, 8, method, level)
    a.plot(t[two_beats], ecg[two_beats], "k", linewidth=1.5, label="original")
    a.plot(t[two_beats], y[two_beats], "C0", linewidth=1, label="8 bits")
    if level is not None:
        clipped = two_beats & (np.abs(xc) > level)
        a.plot(t[clipped], y[clipped], "r.", markersize=4, label="clipped samples")
    a.set_title(f"{title}: step {1000 / gain:.3g} uV, SQNR {snr:.1f} dB")
    a.set_ylabel("ECG (mV)")
    a.legend(loc="upper right")
    a.grid(True)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 3. The scaling choice at 8 bits")

# %% [markdown]
# ### Figure 4: the distribution of the quantization error (8 bits)
# What to look for: with a full-range scaling and no clipping, the error is uniform between
# $-\Delta/2$ and $\Delta/2$ (the model of the dashed line), which gives the error power $\Delta^2/12$
# used by the theory of Figure 2.
# %%
y, _, gain, _ = quantize(ecg, 8)
err = 1000 * (y - ecg)                       # uV
step = 1000 / gain                           # uV
fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
ax.hist(err, bins=40, density=True, color="C0", alpha=0.7, label="measured error")
ax.plot([-step / 2, -step / 2, step / 2, step / 2], [0, 1 / step, 1 / step, 0], "k--", label="uniform model")
ax.set_xlabel("Quantization error (uV)")
ax.set_ylabel("Probability density (1/uV)")
ax.legend()
ax.grid(True)
ax.set_title(f"Figure 4. Error histogram at 8 bits (step {step:.2f} uV): RMS {np.std(err):.2f} uV, "
             f"model {step / np.sqrt(12):.2f} uV")

# %% [markdown]
# ### Figure 5: how many bits are enough? R-peaks and R-wave amplitudes
# The R-peaks of the quantized ECG are detected by `peak_det_likelihood` and matched to those of the
# original ECG (within 10 ms); the R-wave amplitude error is measured at the R-peaks of the original.
# What to look for: the R-peaks are all found from 4 bits on, but the R-wave amplitudes need more:
# their error falls below 10 uV (the 0.01 mV resolution of a typical ECG amplitude measurement)
# only from 7 bits on.
# %%
_, _, ref, _ = peak_det_likelihood(np.atleast_2d(ecg), fs)
ref = np.asarray(ref, dtype=int).ravel()
tol = round(0.010 * fs)                      # matching tolerance (samples)
f1, amp_err = np.zeros(len(bit_range)), np.zeros(len(bit_range))
for k, bits in enumerate(bit_range):
    y = quantize(ecg, bits)[0]
    _, _, det, _ = peak_det_likelihood(np.atleast_2d(y), fs)
    det = np.asarray(det, dtype=int).ravel()
    tp = sum(len(det) > 0 and np.min(np.abs(det - r)) <= tol for r in ref)
    f1[k] = 2 * tp / (len(ref) + len(det))
    amp_err[k] = 1000 * np.median(np.abs(y[ref] - ecg[ref]))
print(f"R-peak F1 score per bit depth (bits {bit_range[0]} to {bit_range[-1]}):", np.round(f1, 2))
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(11, 7), layout="constrained")
ax[0].plot(bit_range, f1, "o-")
ax[0].set_ylabel("R-peak F1 score")
ax[0].set_ylim(0, 1.05)
ax[1].semilogy(bit_range, amp_err, "o-", label="median R-wave amplitude error")
ax[1].axhline(10, color="k", linestyle="--", label="10 uV")
ax[1].set_ylabel("Amplitude error (uV)")
ax[1].set_xlabel("Bits")
ax[1].legend()
for a in ax:
    a.grid(True)
fig.suptitle(f"Figure 5. R-peak detection and R-wave amplitudes versus bit depth ({len(ref)} beats, lead II)")

# %% [markdown]
# ## Round trip through a binary file
# The 12-bit integers are written with `write_binary_signal` and read back with `read_binary_signal`.
# What to look for: the integers and the sampling frequency are read back exactly; the gain and the
# offset are not stored in this format (nor the units), so they must be kept with the file to restore
# the physical values, whose error is then the quantization error only.
# %%
y12, _, gain12, q12 = quantize(ecg, 12)
bias12 = ecg.mean()
fname = os.path.join(tempfile.gettempdir(), "oset_quantized_ecg.bin")
write_binary_signal(np.atleast_2d(q12.astype(float)), fs, fname)
q_read, fs_read, _ = read_binary_signal(fname)
os.remove(fname)
restored = bias12 + np.ravel(q_read) / gain12
print(f"integers identical: {int(np.array_equal(np.ravel(q_read), q12))} | fs identical: {int(fs_read == fs)}")
print(f"maximum error of the restored ECG: {1000 * np.max(np.abs(restored - ecg)):.3f} uV "
      f"(half the step: {500 / gain12:.3f} uV)")
plt.show()
