r"""Spectral embedding of multichannel ECG beats with Laplacian eigenmaps of beat covariances.

An exploratory experiment (Reza Sameni, 2020; the original header reads "A test script for
Laplacian Eigen-maps for ECG signals"). Each beat of a 15-channel ECG is cut around its R-peak and
summarized by its spatial covariance matrix $C_k$ (15 by 15). The beats are taken in sliding
windows of $K$ = 7 consecutive beats, and `laplacian_eigenmap` embeds the 7 matrices of each window
in three steps:

1. Distance: $\delta_{ij} = \sum_n \log^2 \lambda_n$, where $\lambda_n$ are the generalized
   eigenvalues of the pair $(C_i, C_j)$: the squared affine-invariant Riemannian distance (Pennec,
   Fillard & Ayache, 2006). It is zero for $C_i = C_j$, and it does not change when every $C_k$ is
   replaced by $A C_k A^T$ with the same invertible matrix $A$ (the same mixing of the channels),
   or multiplied by the same constant.
2. Similarity: $W_{ij} = \exp(-\delta_{ij}/\epsilon)$, with $\epsilon = \kappa$ times the median
   of the 21 distances between distinct beats of the window ($\kappa$ = 1 here).
3. Embedding (Belkin & Niyogi, 2003): eigendecomposition of $D^{-1/2} W D^{-1/2}$, where $D$ is
   the diagonal matrix of the row sums of $W$. Its eigenvalues $d_1 = 1 \ge d_2 \ge \dots$ are in
   descending order, with eigenvectors $V$ (7 by 7); $1 - d_m$ are the eigenvalues of the
   normalized graph Laplacian $I - D^{-1/2} W D^{-1/2}$. The first eigenvector is trivial; row $i$
   of $V(:, 2{:}3)$ gives the 2-D embedding coordinates of beat $i$ of the window.

Because $\epsilon$ is the median distance of each window, $W$, $d$ and $V$ depend only on the
distances relative to their median: a large $d_2$ (close to 1) means the beats of the window form
two well-separated groups, a small one that they are evenly spread.

What to look for: the distance matrix and the 2-D embedding of one window (similar beats are close),
the eigenvalues $d_2$ to $d_5$ along the record, and the numerical check of the invariance to a
mixing of the channels.

References: M. Belkin and P. Niyogi, "Laplacian eigenmaps for dimensionality reduction and data
representation," Neural Computation, 15(6):1373-1396, 2003, doi:10.1162/089976603321780317;
X. Pennec, P. Fillard and N. Ayache, "A Riemannian framework for tensor computing," International
Journal of Computer Vision, 66(1):41-66, 2006, doi:10.1007/s11263-005-3222-z.

Python twin of matlab/examples/ecg/example_laplacian_eigenmap.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import filtfilt
from oset.ecg import peak_det_likelihood
from oset.generic import laplacian_eigenmap
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and R-peaks
# The sample record `ecg_0011`: 15 channels (12 standard leads and the 3 Frank leads), 60 s at 1 kHz,
# in mV, from the PTB Diagnostic ECG Database. The baseline (a zero-phase lowpass at 3 Hz) is
# subtracted from every channel. The R-peaks are detected on lead I (channel 1) with
# `peak_det_likelihood` (the consensus peaks). Each beat spans 0.3 s before to 0.4 s after its
# R-peak (701 samples).
#
# What to look for: one R-peak (red dot) on every beat of lead I.
# %%
rec = load_sample("ecg_0011")
data = rec["data"]
fs = rec["fs"]
f_cut = 3.0  # cut-off of the baseline filter (Hz)
w_before_R, w_after_R = 0.3, 0.4  # beat window around the R-peak (s)
refch = 0  # lead I
N, T = data.shape
wlenL = int(mround(w_before_R * fs))
wlenR = int(mround(w_after_R * fs))
x = data - lp_filter_zero_phase(data, f_cut / fs)  # baseline wander removal
peak_indexes = np.asarray(peak_det_likelihood(x[refch], fs)[2], dtype=int)  # consensus R-peaks (0-based)
peak_indexes = peak_indexes[(peak_indexes - wlenL >= 0) & (peak_indexes + wlenR < T)]  # whole beats only
rr = np.diff(peak_indexes) / fs
print(f"{len(peak_indexes)} beats, RR {rr.min():.2f} to {rr.max():.2f} s (mean {rr.mean():.2f} s)")

t = np.arange(T) / fs
zoom = t < 10
pz = peak_indexes[peak_indexes < np.sum(zoom)]
plt.figure(figsize=(14, 3.5), layout="constrained")
plt.plot(t[zoom], x[refch, zoom], "k", lw=0.8, label="lead I (baseline removed)")
plt.plot(t[pz], x[refch, pz], "r.", ms=10, label="R-peaks")
plt.grid(True)
plt.xlim(0, 10)
plt.xlabel("time (s)")
plt.ylabel("lead I (mV)")
plt.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2)
plt.title("Lead I and its R-peaks (first 10 s)", loc="left")

# %% [markdown]
# ## Beat-wise spatial covariance matrices
# For beat $k$ and each channel, the 701 samples of the beat are taken and the channel's value at the
# R-peak sample is subtracted. With $X_k$ the 15 by 701 matrix of these segments, $C_k = X_k X_k^T$
# (in mV$^2$; a common scale factor would not change the distances). All matrices must be positive
# definite (a singular one gives infinite distances): their smallest eigenvalue is printed.
# %%
L = len(peak_indexes)
C = np.zeros((N, N, L))  # beat-wise spatial covariance matrices
for k, p in enumerate(peak_indexes):
    X = x[:, p - wlenL:p + wlenR + 1] - x[:, [p]]
    C[:, :, k] = X @ X.T
eig_min = min(np.linalg.eigvalsh(C[:, :, k]).min() for k in range(L))
print(f"smallest eigenvalue of the {L} matrices: {eig_min:.2e} mV^2 (positive definite)")

# %% [markdown]
# ## One window: distances and embedding
# The first window (beats 1 to 7): (a) the matrix of squared Riemannian distances $\delta_{ij}$
# between its beats (dimensionless); (b) the 2-D embedding of the 7 beats, the rows of
# $V(:, 2{:}3)$, each point labelled by its beat number (eigenvectors are defined up to a sign: each
# is given the sign that makes its largest entry positive). The eigenvalues $d$ of the window are
# printed.
#
# What to look for: beats with a small distance in (a) are close in (b); the embedding is a picture
# of the distance matrix, not of time (consecutive beats need not be neighbours). The distances are
# large (tens) although the beats look alike: every generalized eigenvalue counts equally in
# $\delta_{ij}$, and the 12 standard leads are linearly dependent (only 8 are independent), so 4 or
# more directions of each $C_k$ hold only the noise and the 0.001 mV rounding of the record (the
# smallest eigenvalue printed above); their beat-to-beat changes dominate the distances.
# %%
K = 7  # beats per window
kappa = 1.0  # kernel scale, relative to the median distance
V1, d1, delta1 = laplacian_eigenmap(C[:, :, :K], kappa)[:3]
V1 = V1 * np.sign(V1[np.argmax(np.abs(V1), axis=0), np.arange(K)])  # eigenvector signs: largest entry positive
print("eigenvalues d of the first window:", np.array2string(d1, precision=3))
fig, ax = plt.subplots(1, 2, figsize=(13, 5.8), layout="constrained")
im = ax[0].imshow(delta1, cmap="viridis")
for i in range(K):
    for j in range(K):
        ax[0].text(j, i, f"{delta1[i, j]:.2f}", ha="center", va="center", fontsize=9,
                   color="w" if delta1[i, j] < 0.6 * delta1.max() else "k")
ax[0].set_xticks(range(K), [str(i + 1) for i in range(K)])
ax[0].set_yticks(range(K), [str(i + 1) for i in range(K)])
ax[0].set_xlabel("beat")
ax[0].set_ylabel("beat")
ax[0].set_title("(a) Squared Riemannian distances $\\delta_{ij}$")
fig.colorbar(im, ax=ax[0], label="$\\delta_{ij}$ (dimensionless)")
ax[1].plot(V1[:, 1], V1[:, 2], "o", color="C0", ms=9)
for i in range(K):
    ax[1].annotate(str(i + 1), (V1[i, 1], V1[i, 2]), textcoords="offset points", xytext=(7, 7),
                   fontsize=12, fontweight="bold")
ax[1].set_xlabel("embedding coordinate 1: $V(i, 2)$")
ax[1].set_ylabel("embedding coordinate 2: $V(i, 3)$")
ax[1].set_title("(b) 2-D Laplacian-eigenmap embedding of the 7 beats")
ax[1].grid(True)
ax[1].margins(0.15)
fig.suptitle("The first window of 7 beats: distance matrix and embedding", fontsize=14)

# %% [markdown]
# ## Laplacian eigenmaps over sliding windows of 7 beats
# The windows of beats $n-6$ to $n$, for $n$ = 7 to the last beat, advance one beat at a time;
# each gives $d(:, n)$ and $V(:, :, n)$ (the first 6 columns stay NaN). (a) The eigenvalues $d_2$
# to $d_5$ of each window (dimensionless, log scale), plotted at the time of its last R-peak.
# (b) For reference, the RMS of the 15 channels at each sample, smoothed by a 1 s moving average
# (forward and backward), in mV.
#
# What to look for: the eigenvalues fluctuate from window to window around stable levels, with no
# trend or jump: this record has no change of beat morphology; the RMS is nearly constant too (its
# drop at the two ends is an edge effect of the smoothing).
# %%
d = np.full((K, L), np.nan)
V = np.full((K, K, L), np.nan)
for n in range(K - 1, L):
    V[:, :, n], d[:, n] = laplacian_eigenmap(C[:, :, n - K + 1:n + 1], kappa)[:2]
wlen = round(fs)  # 1 s moving average
nrm = filtfilt(np.ones(wlen), [wlen], np.sqrt(np.mean(x ** 2, axis=0)))
fig, ax = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True, layout="constrained")
for m in range(1, 5):
    ax[0].semilogy(t[peak_indexes], d[m], ".-", color=f"C{m - 1}", label=f"$d_{m + 1}$")
ax[0].set_ylabel("eigenvalue (dimensionless)")
ax[0].legend(loc="center left", bbox_to_anchor=(1.0, 0.5))
ax[0].set_title("(a) Eigenvalues $d_2$ to $d_5$ of each window of 7 beats (at its last R-peak)")
ax[0].grid(True, which="both")
ax[1].plot(t, nrm, "k", lw=1)
ax[1].set_ylabel("smoothed RMS (mV)")
ax[1].set_xlabel("time (s)")
ax[1].set_title("(b) RMS of the 15 channels, 1 s moving average")
ax[1].grid(True)
ax[1].set_xlim(0, t[-1])
fig.suptitle("Laplacian-eigenmap eigenvalues along the record", fontsize=14)

# %% [markdown]
# ## Invariance to a mixing of the channels
# Every $C_k$ of the first window is replaced by $A C_k A^T$, with the same invertible 15 by 15
# matrix $A$ (a fixed matrix: the identity plus 0.3 times a matrix of sines; its condition number
# is printed), and the embedding is recomputed. The largest differences of the distances, the
# eigenvalues and the eigenvectors (up to their sign) are printed.
#
# What to look for: the differences are about a millionth of the values or less (round-off,
# amplified by the poor conditioning of the $C_k$): the Riemannian distance, and so the whole
# embedding, does not see a linear mixing of the channels (e.g. another lead system or electrode
# placement).
# %%
ii = np.arange(1, N + 1)
A = np.eye(N) + 0.3 * np.sin(np.outer(ii, ii))  # an invertible mixing of the channels
C_mixed = np.einsum("ab,bck,dc->adk", A, C[:, :, :K], A)  # A C_k A^T for every k
V1m, d1m, delta1m = laplacian_eigenmap(C_mixed, kappa)[:3]
sg = np.sign(np.sum(V1 * V1m, axis=0))  # eigenvector signs
print(f"condition number of A: {np.linalg.cond(A):.1f}")
print(f"max |delta difference| = {np.max(np.abs(delta1m - delta1)):.1e} (max delta {delta1.max():.2f})")
print(f"max |d difference| = {np.max(np.abs(d1m - d1)):.1e}")
print(f"max |V difference| (up to sign) = {np.max(np.abs(V1m * sg - V1)):.1e}")
plt.show()

# %% [markdown]
# ## Things to try
# Change the window length `K` or the kernel scale `kappa`. Keep only the 8 independent leads (I, II,
# V1-V6) and compare the distances. Replace a few beats by beats of another record (or add noise to
# them) and see the distances, the embedding and $d_2$ react.
