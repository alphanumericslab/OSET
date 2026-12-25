"""Matching the ICA components of two halves of a recording: SVD alignment and permutation searches.

When ICA is applied separately to different segments of a recording (for example, in sliding
windows or in different sessions), the components are returned in an arbitrary order and with
arbitrary signs. Before comparing or concatenating the components of different segments, they
must be matched: this is the permutation (and sign) ambiguity of ICA.

This example applies JADE to the two halves of a fetal ECG recording (the DaISy data set: 8
abdominal and thoracic channels) and compares several ways of matching the components of the
second half to those of the first, using their cross-covariance matrix $C_{12} = x_1 x_2^T / N$:

* the orthogonal Procrustes alignment $Q = V U^T$ from the SVD $C_{12} = U S V^T$, which finds the
  rotation that best maps one set of components onto the other;
* a random permutation, kept only if it increases the trace of the cross-covariance;
* a greedy search that swaps columns while the trace increases.

What to look for: after alignment, the cross-covariance matrix is close to diagonal (the matched
components are correlated). Note that the Procrustes solution is a general rotation and may mix
components; the permutation searches only reorder them.

Python twin of matlab/examples/bss/example_permutation_correction.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.bss import jade_r
from oset.plot import plot_multichannel_data

# %% [markdown]
# ## ICA of the two halves
# JADE is applied independently to each half; `x1` and `x2` hold the estimated components.
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
half = data.shape[1] // 2
x1 = jade_r(data[:, :half]) @ data[:, :half]
x2 = jade_r(data[:, half:]) @ data[:, half:]
L, N = x1.shape

# %% [markdown]
# ## Alignment by the SVD of the cross-covariance
# The components of each half, and those of the second half rotated by $Q^T$: three figures of eight
# stacked panels (one per component; time in s, amplitudes in the arbitrary units of the ICA
# components). What to look for: the components of the two halves come in a different order (the
# fetal and maternal beats are not in the same panels); after the rotation, the panels of the second
# half resemble those of the first.
# %%
# alignment by SVD of the cross-covariance
C12 = x1 @ x2.T / N
U, S, Vt = np.linalg.svd(C12)
Q = Vt.T @ U.T
x22 = Q.T @ x2
C1 = x1 @ x2.T / N
C2 = x1 @ x22.T / N
plot_multichannel_data(x1, 8, "b", fs, "First half")
plot_multichannel_data(x2, 8, "r", fs, "Second half")
plot_multichannel_data(x22, 8, "m", fs, "Second half aligned to the first")

# %% [markdown]
# ## Permutation searches
# A random permutation and a greedy column swap search, both judged by the trace of the
# cross-covariance.
# %%
# a random permutation, kept if it increases the trace of the cross-covariance
Cx0 = C12
Cx = Cx0
I = np.argsort(rand(1, L).ravel(), kind="stable")
Cxtmp = x1 @ (np.eye(L)[:, I] @ x2).T / N
if np.trace(Cxtmp) > np.trace(Cx0):
    Cx = Cxtmp

# the orthogonal alignment of the covariance and a greedy column swap search
Cy = Q @ Cx0
Cz = Cx0.copy()
for _ in range(10):
    for i in range(L):
        temp = Cz.copy()
        J = int(np.argmax(temp[i]))
        temp[:, [i, J]] = temp[:, [J, i]]
        if np.trace(temp) > np.trace(Cz):
            Cz[:, [i, J]] = Cz[:, [J, i]]


# %% [markdown]
# ## Results
# The cross-covariance matrices before and after the alignments, as gray-level images: a bright
# diagonal means that the components are matched. Each matrix is mapped to gray levels by
# $32 (C - \min C) / \max C$ (the legacy display scale, unitless); the colorbar gives the gray levels
# (0 black, 64 white), shared by the four panels. Rows: the components of the second half; columns:
# those of the first half (1-based, as in MATLAB).
#
# What to look for: light cells are large positive covariances, black cells large negative ones (a
# component matched with the opposite sign: the sign ambiguity of ICA). In the raw cross-covariance (a)
# the matched pairs are scattered over the matrix; after the SVD alignment (b) and in $Q C_{12}$ (c)
# the diagonal stands out from a dark background (the remaining black cells are pairs of opposite
# signs); the greedy column swaps (d) only reorder the columns of (a), so they change it little here.
# %%
def scaled(C):
    return 32 * (C - C.min()) / C.max()


fig, ax = plt.subplots(2, 2, figsize=(10, 9.5), layout="constrained")
ticks = np.arange(L)
for a, C, title in zip(ax.ravel(), (C1, C2, Cy, Cz),
                       ("(a) Cross-covariance $C_{12}$", "(b) After the SVD alignment",
                        "(c) $Q\\, C_{12}$", "(d) After the greedy column swaps")):
    im = a.imshow(scaled(C).T, cmap="gray", vmin=0, vmax=64)
    a.set_title(title, pad=8)
    a.set_xticks(ticks, ticks + 1)
    a.set_yticks(ticks, ticks + 1)
    a.set_xlabel("component of the first half")
    a.set_ylabel("component of the second half")
fig.get_layout_engine().set(w_pad=0.2, h_pad=0.2, wspace=0.08, hspace=0.08)  # space between the panels
fig.colorbar(im, ax=ax, shrink=0.8, label="gray level (unitless)")
fig.suptitle("Cross-covariance of the ICA components of the two halves", fontsize=14)
plt.show()
