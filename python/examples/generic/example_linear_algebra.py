"""Signal subspace dimension, subspace angles, generalized eigenvectors, polar decomposition and spherical coordinates of a multichannel ECG.

The linear-algebra tools of OSET on an 8-channel maternal/fetal ECG: the number of signals in the
channels (dimension_estimation), the angles between the subspaces of the abdominal and the thoracic
channels (column_subspace_angle, subspace_principal_angles), the generalized eigenvectors of a pair
of covariance matrices (gevd_spd in MATLAB), the polar decomposition of a cross-covariance matrix
(polar_decomposition) and the spherical coordinates of points (cartesian_spherical_transform).

Multichannel recordings are mixtures of a few sources (here the maternal and the fetal hearts) and
noise. The eigenvalues of the channel covariance tell how many sources there are; the angles
between subspaces tell how similar the patterns seen by two groups of channels are; the
generalized eigenvectors of two covariance matrices give the directions that maximize their ratio
(the core of the periodic and spectral component analyses of OSET); the polar decomposition writes
a matrix as a rotation times a stretch; and spherical coordinates give the length and direction of
vectors, such as a cardiac dipole.

What to look for: eigenvalues that fall by four decades over the eight channels, of which the
information criteria (which assume a white noise of equal power in all channels) count almost all as
signals with 2500 samples, while a few dominate; small principal angles (cosines close to 1) for patterns shared by both channel groups;
the generalized eigenvalues in descending order; and the exact round trips of the decompositions.
Try the other ENS rule ('mp') of dimension_estimation, or other channel groups.

Notes on MATLAB/Python: gevd_spd is a MATLAB-only helper (docs/language_gaps.csv); in Python the same
steps are the private module oset.generic.linear_algebra._gevd, and this twin solves the generalized
eigenvalue problem with scipy.linalg.eigh, which gives the same eigenvalues.

Python twin of matlab/examples/generic/example_linear_algebra.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.generic.linear_algebra import (
    cartesian_spherical_transform,
    column_subspace_angle,
    dimension_estimation,
    polar_decomposition,
    subspace_principal_angles,
)
from oset.plot import plot_multichannel_data

# %% [markdown]
# ## Data
# The 8-channel DaISy record fetal_ecg_0001 (10 s, fs = 250 Hz; channels 1-5 abdominal, 6-8
# thoracic; amplitude units not documented, written "a.u." below), with the mean of each channel
# removed.
#
# What to look for: the first 5 s of the eight channels. The maternal beats (about 1.3 per second) are
# in every channel, largest in the thoracic ones (6-8); the smaller and faster fetal beats are visible
# in some abdominal channels (e.g. 1 and 2); channel 4 also carries a slow, respiration-like
# drift.
# %%
rec = load_sample("fetal_ecg_0001")
x = rec["data"]
x = x - x.mean(axis=1, keepdims=True)
print(f"{x.shape[0]} channels x {x.shape[1]} samples, fs = {rec['fs']:g} Hz")
plot_multichannel_data(x, 8, "k", rec["fs"], "The 8 channels (a.u.): 1-5 abdominal, 6-8 thoracic", [0, 5])
plt.show()

# %% [markdown]
# ## Number of signals
# dimension_estimation returns the eigenvalues of the covariance matrix, the AIC, MDL and NEW
# criteria for k = 0, 1, ... signals (the estimate minimizes each one; index k + 1 in MATLAB) and,
# from the noise variance, the effective number of signals ENS. The noise variance is taken as the
# mean of the three smallest eigenvalues (the channels are dominated by noise there).
#
# What to look for: left, the eigenvalues on a logarithmic scale with the ENS threshold (one dominant
# maternal source, then a slow decay over four decades); right, the AIC and MDL criteria against the
# candidate number of signals k, on a logarithmic scale, with their minima circled: both fall steadily
# and are smallest at k = 7, the largest value they can take with 8 channels. The criteria assume a
# white noise of equal power in all channels; with the unequal noise of these channels they count
# almost every eigenvalue as a signal, and the eigenvalue plot is the more useful guide here.
# %%
ev = np.sort(np.linalg.eigvalsh(np.cov(x)))
noisevar = np.mean(ev[:3])  # a.u.^2: the noise floor
lam, AIC, MDL, NEW, ENSTh, ENS, _ = dimension_estimation(x, noisevar)
print("eigenvalues (a.u.^2):", " ".join(f"{v:.1f}" for v in np.ravel(lam)))
print(f"estimated number of signals: AIC {int(np.argmin(AIC))}, MDL {int(np.argmin(MDL))}, "
      f"effective number of signals {int(ENS)}")
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
ax[0].semilogy(np.arange(1, len(np.ravel(lam)) + 1), np.ravel(lam), "o-")
ax[0].axhline(noisevar * ENSTh, color="r", ls="--", label="ENS threshold")
ax[0].grid(True); ax[0].set_xlabel("eigenvalue index"); ax[0].set_ylabel("eigenvalue (a.u.^2)"); ax[0].legend()
ax[0].set_title("Eigenvalues: one dominant source, then a slow decay to the noise floor", fontsize=10)
for crit, lbl, mk, col in ((np.ravel(AIC), "AIC", "o-", "C0"), (np.ravel(MDL), "MDL", "s-", "C1")):
    k_ = np.arange(len(crit))
    ax[1].semilogy(k_, crit, mk, color=col, label=lbl)
    kmin = int(np.argmin(crit))
    ax[1].plot(kmin, crit[kmin], "o", ms=14, mfc="none", mec="r", mew=2)
ax[1].plot([], [], "o", ms=10, mfc="none", mec="r", mew=2, label="minimum")
ax[1].grid(True, which="both"); ax[1].set_xlabel("candidate number of signals k"); ax[1].set_ylabel("criterion")
ax[1].legend()
ax[1].set_title(f"Information criteria: minimal at k = {int(np.argmin(AIC))} (AIC) and {int(np.argmin(MDL))} (MDL)",
                fontsize=10)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Angles between subspaces
# The 3 dominant temporal patterns of the abdominal channels (left singular vectors of the channels,
# one column per pattern) are the columns of A, the 2 dominant temporal patterns of the thoracic
# channels those of B; Vb holds the spatial patterns (channel weights) of the thoracic channels.
# column_subspace_angle gives the angles between every column of A and every column of B (they
# depend on the signs of the columns: the largest entry of each column is made positive, since
# singular vectors are defined up to a sign); subspace_principal_angles gives the cosines of the
# principal angles between the two subspaces, which do not depend on the bases.
# %%


def fix_signs(V):
    """The entry of largest magnitude of each column is made positive (singular vectors are defined up to a sign)."""
    i = np.argmax(np.abs(V), axis=0)
    return V * np.sign(V[i, np.arange(V.shape[1])])


Ua = np.linalg.svd(x[:5].T, full_matrices=False)[0]
Ub, _, VbT = np.linalg.svd(x[5:].T, full_matrices=False)
A = fix_signs(Ua[:, :3])
B = fix_signs(Ub[:, :2])
Vb = fix_signs(VbT.T)
_, tmin, tmax, _, _ = column_subspace_angle(A, B)
cos_t, _, _ = subspace_principal_angles(A, B)
print(f"column_subspace_angle: min {tmin:.1f}, max {tmax:.1f} degrees")
print("subspace_principal_angles (cos):", " ".join(f"{v:.3f}" for v in np.ravel(cos_t)))

# %% [markdown]
# ## Generalized eigenvectors
# gevd_spd solves C1 w = lambda C0 w for the covariance C0 of the channels and the symmetrized
# covariance C1 at a lag of 4 samples (16 ms): the first rows of W are the most "smooth"
# combinations of the channels (largest lagged correlation). gevd_spd is a MATLAB helper of the
# source separation methods (in Python, the private module oset.generic.linear_algebra._gevd; the
# Python twin solves the same problem with scipy.linalg.eigh). The figure shows the first three
# components (the smoothest: a slow, respiration-like activity, then the ECG beats) and the last one
# (the least correlated at the lag: the sharpest spikes and the noise), with their generalized
# eigenvalues.
# %%
lag = 4  # samples (16 ms at 250 Hz): within the QRS complex
C0 = x @ x.T / x.shape[1]
C1 = x[:, lag:] @ x[:, :-lag].T / (x.shape[1] - lag)
C1 = (C1 + C1.T) / 2
gev, Wt = eigh(C1, C0)
order = np.argsort(gev)[::-1]
gev, W = gev[order], Wt[:, order].T
print("generalized eigenvalues:", " ".join(f"{v:.4f}" for v in gev))
y = W @ x
fig, ax = plt.subplots(4, 1, figsize=(14, 9.2), sharex=True)
for a, k in zip(ax, (0, 1, 2, 7)):
    a.plot(np.arange(x.shape[1]) / rec["fs"], y[k], lw=0.8); a.grid(True); a.set_ylabel("component (a.u.)")
    a.set_title(f"component {k + 1}: generalized eigenvalue {gev[k]:.2f} (lag-4 correlation)", fontsize=10)
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Polar decomposition
# polar_decomposition writes the 4 x 4 cross-covariance between channels 1-4 and channels 5-8 as
# Q*P, with Q orthogonal (a rotation or reflection) and P symmetric positive semidefinite (a
# stretch).
# %%
M = x[:4] @ x[4:8].T / x.shape[1]
Q, P = polar_decomposition(M)
print(f"polar_decomposition: |Q*P - M| = {np.linalg.norm(Q @ P - M, 2):.2e}, "
      f"|Q'*Q - I| = {np.linalg.norm(Q.T @ Q - np.eye(4), 2):.2e}, "
      f"eigenvalues of P {' '.join(f'{v:.3f}' for v in np.sort(np.linalg.eigvalsh((P + P.T) / 2))[::-1])}")

# %% [markdown]
# ## Spherical coordinates
# cartesian_spherical_transform converts points (one per row) to spherical coordinates [r, angles]
# (radians) and back; 'CARTtoSPHR-ISO' gives the physics convention [r, theta, phi] of 3-vectors,
# with theta measured from the z axis. The first two spatial patterns of the thoracic channels (the
# columns of Vb) are 3-vectors: their directions are printed.
# %%
pts = np.vstack([[1, 1, np.sqrt(2)], [0, 0, 1], [1, -1, 0], Vb[:, :2].T])
sph = cartesian_spherical_transform(pts, "CARTtoSPHR")
back = cartesian_spherical_transform(sph, "SPHRtoCART")
iso = cartesian_spherical_transform(pts, "CARTtoSPHR-ISO")
print("[r, phi1, phi2] of (1, 1, sqrt(2)):", " ".join(f"{v:.4f}" for v in sph[0]))
print("ISO [r, theta, phi] of the thoracic patterns:", " ".join(f"{v:.4f}" for v in np.ravel(iso[3:5])))
print(f"round-trip error: {np.max(np.abs(back - pts)):.2e}")
plt.show()
