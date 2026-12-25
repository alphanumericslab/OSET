"""Sensitivity of the ECG segments (beat, QRS, T, P) to dimension reduction by PCA, ICA and PiCA.

Multilead ECG channels are highly redundant, and dimension reduction (keeping only the strongest
components) is used for compression, denoising and source separation. The ECG segments do not
carry the same energy: the QRS complex dominates the signal power, while the P and T waves are
much weaker. A reduction that preserves the overall signal can therefore distort the P and T
waves considerably.

This example measures the sensitivity of each ECG segment (whole beat, QRS complex, T wave and P
wave) to the removal of dimensions by three linear decompositions:

* PCA (principal component analysis): the components of smallest variance are removed first;
* ICA (JADE): the last components returned by `jade_r` are removed first;
* PiCA (periodic component analysis, `pica`): the least periodic components
  (with respect to the R-peaks) are removed first.

The measure is the segment-wise SNR of the reconstruction, in dB (equivalently, the normalized
mean square error is -SNR). The analysis is repeated on the 15 leads of a PTB record and on its 11
main principal components (which removes the exact redundancy of the standard leads).

What to look for: the QRS SNR stays high long after the P and T waves are lost. PCA is the best
possible linear reduction of the whole data (it minimizes the total mean square error for a given
number of kept dimensions: the Eckart-Young theorem), and on this record it also gives the best
SNR on every segment. Among the source-separation methods, PiCA
(Sameni, Jutten and Shamsollahi, "Multichannel electrocardiogram decomposition using periodic
component analysis", IEEE Trans. Biomed. Eng. 55(8):1935-1940, 2008,
[doi:10.1109/TBME.2008.919714](https://doi.org/10.1109/TBME.2008.919714)), which ranks the
components by their periodicity with the heart beat, keeps the low-energy P and T waves with
fewer components than ICA (JADE).

Python twin of matlab/examples/bss/example_dimension_reduction_sensitivity.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r, pica
from oset.ecg import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data and preprocessing
# A 15-lead PTB record (12 standard leads and 3 Frank leads), 1 kHz: the baseline wander is removed
# (lowpass at 1.5 Hz subtracted), the signal is lowpass filtered at 150 Hz, and the first 10 s are
# kept. The amplitudes are in mV. The R-peaks are detected on the 15 leads together by
# `peak_det_likelihood` (the consensus peaks); `peaks` is the impulse train of the R-peaks.
# %%
rec = load_sample("ecg_0007")
fs = rec["fs"]
data = rec["data"]
data = data - lp_filter_zero_phase(data, 1.5 / fs)
data = lp_filter_zero_phase(data, 150 / fs)
data = data[:, :int(10 * fs)]
N = data.shape[1]
r_peaks = np.asarray(peak_det_likelihood(data, fs)[2], dtype=int)  # 0-based R-peak indexes
peaks = np.zeros(N)
peaks[r_peaks] = 1
print(f"{len(r_peaks)} R-peaks in {N / fs:.0f} s")

# %% [markdown]
# ## ECG segment windows
# Binary masks of the whole beat, the QRS complex, the T wave and the P wave, defined by fixed
# offsets (in samples) around each R-peak.
# %%
# ECG segments around the R-peaks (in samples; MATLAB 1-based bounds converted to 0-based)
QRSstart, QRSstop, Tstart, Tstop, Pstart, Pstop = -60, 65, 80, 345, -220, -90
window = np.zeros((4, N))  # the whole beat, QRS, T and P waves
for i in np.flatnonzero(peaks) + 1:  # MATLAB indexes
    window[0, max(i + Pstart, 1) - 1:min(i + Tstop, N)] = 1
    window[1, max(i + QRSstart, 1) - 1:min(i + QRSstop, N)] = 1
    window[2, max(i + Tstart, 1) - 1:min(i + Tstop, N)] = 1
    window[3, max(i + Pstart, 1) - 1:max(i + Pstop, 1)] = 1

# %% [markdown]
# What to look for: one beat of lead V2 with the four segment windows shaded (the whole-beat window
# spans the P onset to the T end). The fixed offsets fit this record's beat: the P, QRS and T waves
# each fall inside their window.
# %%
lead = 7  # 0-based: V2
r0 = r_peaks[len(r_peaks) // 2]
seg = np.arange(r0 - 300, r0 + 450)
tt = (seg - r0) / fs * 1000  # ms from the R-peak
fig, ax = plt.subplots(figsize=(14, 4), layout="constrained")
ax.plot(tt, data[lead, seg], "k", lw=1.5)
for (lo, hi), name, col in (((QRSstart, QRSstop), "QRS", "C1"), ((Tstart, Tstop), "T", "C2"),
                            ((Pstart, Pstop), "P", "C3")):
    ax.axvspan(lo, hi, color=col, alpha=0.25, label=f"{name} window")
ax.axvline(0, color="r", ls="--", lw=1, label="R-peak")
ax.set_xlabel("time from the R-peak (ms)")
ax.set_ylabel("V2 (mV)")
ax.set_title("The ECG segment windows around one beat (whole beat: P onset to T end)")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.grid(True)
plt.show()

# %% [markdown]
# ## Reduced data
# The 11 main principal components of the 15 leads (eigenvectors with a deterministic sign
# convention).
# %%
# the 11 main principal components of the 15 leads (redundant standard leads)
_, V = np.linalg.eigh(np.cov(data))
imax = np.argmax(np.abs(V), axis=0)
V = V * np.sign(V[imax, np.arange(V.shape[1])])
data_reduced = (V.T @ data)[:3:-1]


# %% [markdown]
# ## Dimension reduction and segment SNR
# For each method, the components are estimated once; then $i = 1, \dots, L$ components are set to
# zero, the data are reconstructed with the mixing matrix, and the SNR of each segment is computed.
# %%
def decompose(data, peaks, method):
    """Components s0, mixing matrix A and whether the components to remove come first (PCA)."""
    if method == "PCA":
        _, V = np.linalg.eigh(np.cov(data))
        return V.T @ data, V, True   # the smallest eigenvalues first
    if method == "ICA":
        W = jade_r(data)
        return W @ data, np.linalg.pinv(W), False
    s0, _, A = pica(data, peaks)
    return s0, A, False


def reconstruct(s0, A, first, i):
    """The data rebuilt after removing i dimensions."""
    s = s0.copy()
    if first:
        s[:i] = 0
    else:
        s[s.shape[0] - i:] = 0
    return A @ s


def dim_reduction_snr(data, peaks, window, method):
    """SNR (dB) of the four segments after removing i = 1, ..., L dimensions (rows: i)."""
    L = data.shape[0]
    snr = np.zeros((L, 4))
    s0, A, first = decompose(data, peaks, method)
    for i in range(1, L + 1):
        data2 = reconstruct(s0, A, first, i)
        for g in range(4):
            I = np.flatnonzero(window[g])
            d = data[:, I].ravel(order="F")
            d2 = data2[:, I].ravel(order="F")
            snr[i - 1, g] = 20 * np.log10(np.std(d, ddof=1) / np.std(d - d2, ddof=1))
    return snr


methods = ["PCA", "ICA", "PiCA"]
snr_full = np.stack([dim_reduction_snr(data, peaks, window, m) for m in methods], axis=2)
snr_reduced = np.stack([dim_reduction_snr(data_reduced, peaks, window, m) for m in methods], axis=2)

# %% [markdown]
# ## Results
# What to look for: one panel per segment, the SNR of the reconstruction (dB) versus the number of
# removed dimensions, one line per method. The SNR falls as dimensions are removed, and it is lower
# for the weak P and T waves than for the QRS complex. PCA is on top (it is MSE-optimal for the
# whole data), PiCA second and ICA last.
# %%
lbl = ["Total ECG", "QRS", "T wave", "P wave"]
for snr, name in ((snr_full, "the 15 leads"), (snr_reduced, "the 11 main principal components")):
    I = np.arange(1, snr.shape[0])  # removing all the dimensions leaves nothing: not shown
    fig, ax = plt.subplots(1, 4, figsize=(14, 4), sharey=True, layout="constrained")
    for g in range(4):
        for m, method in enumerate(methods):
            ax[g].plot(I, snr[I - 1, g, m], "o-", color=f"C{m}", ms=4, label=method)
        ax[g].set_title(lbl[g])
        ax[g].set_xlabel("dimensions removed")
        ax[g].grid(True)
    ax[0].set_ylabel("segment SNR (dB)")
    ax[-1].legend(loc="upper right")
    fig.suptitle(f"Segment SNR versus the number of removed dimensions, {name}")
    plt.show()

# %% [markdown]
# The normalized mean square error in dB is minus the SNR, so the same curves read upside down give
# the error. PiCA ranks the components by periodicity rather than by energy, which keeps the
# beat-locked P and T waves better than ICA (whose ordering of the components is arbitrary), but
# not better than PCA here.

# %% [markdown]
# ## One beat after removing 8 of the 15 dimensions
# What to look for: lead V2 of one beat, original (black) and rebuilt from the 7 kept components of
# each method. PCA and PiCA lie on the original beat; the ICA reconstruction keeps the QRS complex
# but adds noise to the low-amplitude P wave, ST segment and T wave.
# %%
n_removed = 8
fig, ax = plt.subplots(figsize=(14, 4.4), layout="constrained")
ax.plot(tt, data[lead, seg], "k", lw=2.5, label="original")
for m, method in enumerate(methods):
    rec_m = reconstruct(*decompose(data, peaks, method), n_removed)
    ax.plot(tt, rec_m[lead, seg], color=f"C{m}", lw=1.2, label=f"{method}, {15 - n_removed} components kept")
ax.set_xlabel("time from the R-peak (ms)")
ax.set_ylabel("V2 (mV)")
ax.set_title(f"Lead V2 rebuilt after removing {n_removed} of the 15 dimensions")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.grid(True)
plt.show()

# %% [markdown]
# The differences between the methods show on the low-amplitude parts of the beat, where the
# removed components weigh the most relative to the signal.
