"""Independent (JADE), principal and periodic (PiCA) components of a 15-lead ECG and of its 11 PCs.

Three linear decompositions $s = W x$ of a multilead ECG $x$ (here the 15 leads of a PTB record),
each with its own criterion for the separating matrix $W$:

* PCA: orthogonal components ordered by decreasing variance (the eigenvectors of the covariance);
* ICA (JADE, Cardoso & Souloumiac, 1993): statistically independent components, found by the joint
  diagonalization of fourth-order cumulant matrices; ICA gives no natural order (nor sign or scale);
* PiCA (periodic component analysis, Sameni, Jutten & Shamsollahi, 2008): components ordered by
  their periodicity with the heart beat, measured from the R-peaks; the first one is the most
  ECG-like.

The decompositions are repeated on the 11 main principal components of the leads, which removes the
exact redundancy of the 12 standard leads (only 8 of them are independent) and the noise subspace.

What to look for: the variance of the leads is concentrated in three principal components (the
dominant cardiac dipole); PiCA ranks the components from the most periodic (the ECG) to noise; the
independent components split the beat into parts (most of them parts of the QRS complex, a few the T
wave), and their order is arbitrary. Periodicity is not power: the first three periodic components
are the most periodic, not the dipole; it is the first three principal components that span the
vectorcardiogram (VCG) of the Frank leads.

References: J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non-Gaussian signals," IEE
Proceedings F, 140(6):362-370, 1993, doi:10.1049/ip-f-2.1993.0054; R. Sameni, C. Jutten and M. B.
Shamsollahi, "Multichannel electrocardiogram decomposition using periodic component analysis," IEEE
Trans. Biomed. Eng., 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714.

Python twin of matlab/examples/ecg/example_ecg_ica_pca_pica_components.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r, pica, pica_matrices
from oset.ecg import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data and R-peaks
# The 15 leads of a PTB record (12 standard leads and the 3 Frank leads vx, vy, vz; 1 kHz, in mV),
# baseline removed (a zero-phase lowpass at 1.5 Hz subtracted) and lowpass filtered at 150 Hz. The
# R-peaks, needed by PiCA, are detected on lead II with `peak_det_likelihood` (the consensus peaks).
#
# What to look for: the R-peaks (red dots) sit on every QRS complex, on the small r wave of lead II
# (whose QRS is mostly a deep S wave); the four leads show different projections of the same beats.
# %%
rec = load_sample("ecg_0007")
fs = rec["fs"]
names = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6", "vx", "vy", "vz"]
data = rec["data"]
data = data - lp_filter_zero_phase(data, 1.5 / fs)
data = lp_filter_zero_phase(data, 150 / fs)
n_ch, n_s = data.shape
t = np.arange(n_s) / fs
r = np.asarray(peak_det_likelihood(data[1], fs)[2], dtype=int)  # consensus R-peaks (0-based)
peaks = np.zeros(n_s)
peaks[r] = 1  # R-peak impulse train, the input of PiCA
print(f"{len(r)} R-peaks, mean RR {np.mean(np.diff(r)) / fs * 1000:.0f} ms")

win = t < 3  # the first 3 s of the leads
rw = r[r < np.sum(win)]
fig, ax = plt.subplots(4, 1, figsize=(14, 9.6), sharex=True, layout="constrained")
for a, k in zip(ax, (1, 7, 10, 12)):  # II, V2, V5, vx
    a.plot(t[win], data[k, win], "k", lw=0.8)
    a.plot(t[rw], data[k, rw], "r.", ms=8, label="R-peaks (detected on lead II)")
    a.set_ylabel(f"{names[k]} (mV)")
    a.grid(True)
ax[0].legend(loc="lower right", bbox_to_anchor=(1, 1))  # above the first panel
ax[-1].set_xlabel("time (s)")
fig.suptitle("Four of the 15 leads (first 3 s), with the R-peaks detected on lead II", fontsize=14)

# %% [markdown]
# ## Decompositions of the 15 leads
# The principal components are sign-normalized (largest entry of each eigenvector positive) so that
# MATLAB and Python give the same components. ICA has no natural order: for the comparison, the
# independent components are ranked by the same periodicity as PiCA, the Rayleigh quotient
# $p = w^T A_1 w / w^T B w$ of the PiCA matrices (`pica_matrices`; 1 for a perfectly periodic
# component, near 0 for noise). For display, every component is given the sign that makes its
# largest beat-averaged deflection positive and is scaled to unit standard deviation (the scale of
# ICA and PiCA components is arbitrary). The table lists, per component, the share of the variance
# of each PC, the periodicity of each IC and PiC, and the energy of the mean beat of each IC in a QRS
# window (R-peak $\pm$ 60 ms) and a T-wave window (150-400 ms after the R-peak).
# %%
A1, B = pica_matrices(data, peaks)  # lagged covariance (one beat apart) and covariance of the leads


def periodicity(W, A1, B):
    """Periodicity (Rayleigh quotient of the PiCA matrices A1, B) of the rows of W."""
    return np.array([w @ A1 @ w / (w @ B @ w) for w in W])


evals, V = np.linalg.eigh(np.cov(data))
imax = np.argmax(np.abs(V), axis=0)
V = V * np.sign(V[imax, np.arange(n_ch)])
W_pca = V.T[::-1]  # decreasing variance
evals = evals[::-1]
W_ica = jade_r(data)
p_ica = periodicity(W_ica, A1, B)
order = np.argsort(-p_ica, kind="stable")
W_ica, p_ica = W_ica[order], p_ica[order]  # ranked by periodicity
W_pica = pica(data, peaks)[1]
p_pica = periodicity(W_pica, A1, B)

bw = np.arange(round(-0.25 * fs), round(0.45 * fs))  # beat window: -250 to +450 ms around the R-peak
rb = r[(r + bw[0] >= 0) & (r + bw[-1] < n_s)]


def mean_beat(s):
    return np.mean([s[:, k + bw] for k in rb], axis=0)


def normalize(s):
    """Unit standard deviation, largest beat-averaged deflection positive."""
    s = s / np.std(s, axis=1, ddof=1, keepdims=True)
    m = mean_beat(s)
    return s * np.sign(m[np.arange(len(s)), np.argmax(np.abs(m), axis=1)])[:, None]


s_pca, s_ica, s_pica = normalize(W_pca @ data), normalize(W_ica @ data), normalize(W_pica @ data)
tb = bw / fs
qrs, twave = np.abs(tb) <= 0.06, (tb >= 0.15) & (tb <= 0.40)  # QRS and T-wave windows
m_ica = mean_beat(s_ica)
e_qrs, e_t = np.sum(m_ica[:, qrs] ** 2, axis=1), np.sum(m_ica[:, twave] ** 2, axis=1)
print(" #  PCA var (%)  IC periodicity  PiC periodicity  IC beat energy QRS / T")
for i in range(n_ch):
    print(f"{i + 1:2d}  {100 * evals[i] / evals.sum():10.4f}  {p_ica[i]:14.3f}  {p_pica[i]:15.3f}"
          f"  {e_qrs[i]:14.1f} / {e_t[i]:5.1f}")

# %% [markdown]
# ## How much each component carries
# (a) The share of the total variance of each principal component (log scale). (b) The periodicity of
# the periodic components, in the PiCA order. (c) The periodicity of the independent components,
# ranked in the same way. (d) The energy of the mean beat of each (unit-variance) independent
# component in the QRS and T-wave windows.
#
# What to look for: three principal components hold almost all of the variance (the dominant cardiac
# dipole), and the last PCs hold almost none (the redundancy of the 12 standard leads); the PiCA
# periodicity decreases steadily, and its last components (about 12-15) have a periodicity near 0:
# they are noise. The independent components are less periodic than the first periodic components;
# most of them have their beat energy in the QRS window, a few in the T-wave window, and the last
# ones carry little beat energy.
# %%
k = np.arange(1, n_ch + 1)
fig, ax = plt.subplots(2, 2, figsize=(14, 8), layout="constrained")
ax[0, 0].bar(k, 100 * evals / evals.sum(), color="C0")
ax[0, 0].set_yscale("log")
ax[0, 0].set_ylabel("share of the variance (%)")
ax[0, 0].set_title("(a) PCA: variance of each principal component")
ax[0, 1].bar(k, p_pica, color="C2")
ax[0, 1].set_ylabel("periodicity p (dimensionless)")
ax[0, 1].set_title("(b) PiCA: periodicity of each periodic component")
ax[1, 0].bar(k, p_ica, color="C1")
ax[1, 0].set_ylabel("periodicity p (dimensionless)")
ax[1, 0].set_title("(c) ICA: periodicity of each independent component (ranked)")
ax[1, 1].bar(k - 0.2, e_qrs, 0.4, color="C3", label="QRS window (R $\\pm$ 60 ms)")
ax[1, 1].bar(k + 0.2, e_t, 0.4, color="C4", label="T window (150-400 ms)")
ax[1, 1].set_ylabel("mean-beat energy (a.u.)")
ax[1, 1].set_title("(d) ICA: QRS and T-wave energy of the mean beat of each IC")
ax[1, 1].legend(loc="upper right")
for a in ax.ravel():
    a.set_axisbelow(True)
    a.set_xticks(k)
    a.set_xlabel("component number")
    a.grid(True, axis="y", which="both")
for a in (ax[0, 1], ax[1, 0]):
    a.set_ylim(-0.1, 1)
fig.suptitle("Variance (PCA), periodicity (PiCA, ICA) and QRS / T content (ICA) of the 15 components",
             fontsize=14)

# %% [markdown]
# The 15 leads have three dominant principal components; PiCA orders its components by
# periodicity, which the independent components do not follow.
#
# ## The first three components of each method, over two beats
# The first three components of PCA, ICA (ranked by periodicity) and PiCA, on the same two beats
# (dimensionless: unit standard deviation over the record).
#
# What to look for: the first principal and periodic components look like an ECG lead (P, QRS and T);
# the following ones mix waves; the first independent components are dominated by parts of the QRS
# complex.
# %%
seg = np.arange(r[2] - round(0.3 * fs), r[4] - round(0.3 * fs))  # two beats
fig, ax = plt.subplots(3, 3, figsize=(14, 7.5), sharex=True, layout="constrained")
for j, (s, lbl, c) in enumerate(((s_pca, "PC", "C0"), (s_ica, "IC", "C1"), (s_pica, "PiC", "C2"))):
    for i in range(3):
        ax[i, j].plot(t[seg], s[i, seg], c, lw=1)
        ax[i, j].set_ylabel(f"{lbl} {i + 1} (a.u.)")
        ax[i, j].grid(True)
    ax[-1, j].set_xlabel("time (s)")
ax[0, 0].set_title("PCA (decreasing variance)")
ax[0, 1].set_title("ICA (JADE, ranked by periodicity)")
ax[0, 2].set_title("PiCA (decreasing periodicity)")
fig.suptitle("The first three components of each method, over two beats", fontsize=14)

# %% [markdown]
# ## All the components, over two beats
# The 15 components of each method over the same two beats, offset vertically (unit standard
# deviation each, numbered from the top).
#
# What to look for: in PCA the beat is in PCs 1-3, PCs 4-11 are wave residues (small in mV, see the
# variance above, but visible at unit standard deviation) and PCs 12-15 are noise; in ICA the beat is
# spread over many components (QRS parts and T waves); in PiCA the beat fills the first components,
# and the last ones (about 10-15, periodicity near 0) are noise.
# %%


def stacked(a, s, title, c):
    """Components of s over the segment, offset vertically and numbered from the top."""
    for i in range(len(s)):
        a.plot(t[seg], s[i, seg] / 4 - i, c, lw=0.8)
    a.set_yticks(-np.arange(len(s)), [str(i + 1) for i in range(len(s))])
    a.set_ylim(-len(s) + 0.2, 1.5)
    a.set_xlabel("time (s)")
    a.set_title(title)
    a.grid(True, axis="x")


fig, ax = plt.subplots(1, 3, figsize=(14, 9), sharey=True, layout="constrained")
stacked(ax[0], s_pca, "PCA", "C0")
stacked(ax[1], s_ica, "ICA (ranked by periodicity)", "C1")
stacked(ax[2], s_pica, "PiCA", "C2")
ax[0].set_ylabel("component number (offset traces, a.u.)")
fig.suptitle("The 15 components of each method over two beats", fontsize=14)

# %% [markdown]
# ## Decompositions of the 11 main principal components
# ICA and PiCA of the 11 main principal components (PCs 12-15, a negligible share of the variance,
# are dropped), displayed in the same way.
#
# What to look for: with the noise subspace removed there are fewer noise components: the ECG is
# still in the first periodic components, and the independent components are again parts of the QRS
# complex and the T wave.
# %%
s2 = W_pca[:11] @ data
A2, B2 = pica_matrices(s2, peaks)  # the PiCA matrices of the 11 PCs
W_ica2 = jade_r(s2)
p_ica2 = periodicity(W_ica2, A2, B2)
s_ica2 = normalize((W_ica2 @ s2)[np.argsort(-p_ica2, kind="stable")])
W_pica2 = pica(s2, peaks)[1]
s_pica2 = normalize(W_pica2 @ s2)
print("periodicity of the PiCs of the 11 PCs:", np.array2string(periodicity(W_pica2, A2, B2), precision=3))
fig, ax = plt.subplots(1, 2, figsize=(14, 7), sharey=True, layout="constrained")
stacked(ax[0], s_ica2, "ICA of the 11 main PCs (ranked by periodicity)", "C1")
stacked(ax[1], s_pica2, "PiCA of the 11 main PCs", "C2")
ax[0].set_ylabel("component number (offset traces, a.u.)")
fig.suptitle("Independent and periodic components of the 11 main principal components (two beats)",
             fontsize=14)

# %% [markdown]
# ## The first three principal and periodic components and the Frank leads
# (a) The vectorcardiogram (VCG) loop of the Frank leads vx, vy, vz (mV) over the two beats; the
# loops of (b) the first three principal components and (c) the first three periodic components
# (a.u.) over the same samples. The share of the variance of the Frank leads that a linear
# combination of each set of three components explains (least squares) is printed.
#
# What to look for: the first three principal components draw the VCG loop in rotated and scaled
# coordinates (they explain almost all of the Frank leads: the dominant cardiac dipole); the first
# three periodic components draw a noisier loop and explain only part of the Frank leads, since PiCA
# ranks the components by periodicity, not by power (its whitening also amplifies the noise of the
# low-power directions).
# %%
frank = data[12:15]
for s, lbl in ((s_pca, "principal"), (s_pica, "periodic")):
    X = s[:3].T
    res = frank.T - X @ np.linalg.lstsq(X, frank.T, rcond=None)[0]
    print(f"Frank leads explained by the first 3 {lbl} components: "
          f"{100 * (1 - np.sum(res ** 2) / np.sum(frank ** 2)):.1f} % of their variance")
fig = plt.figure(figsize=(14, 6), layout="constrained")
for j, (xyz, lbl, title, c) in enumerate(((frank, ("vx (mV)", "vy (mV)", "vz (mV)"), "(a) Frank leads (VCG)", "C0"),
                                          (s_pca[:3], ("PC 1 (a.u.)", "PC 2 (a.u.)", "PC 3 (a.u.)"),
                                           "(b) First three principal components", "C0"),
                                          (s_pica[:3], ("PiC 1 (a.u.)", "PiC 2 (a.u.)", "PiC 3 (a.u.)"),
                                           "(c) First three periodic components", "C2"))):
    a = fig.add_subplot(1, 3, j + 1, projection="3d")
    a.plot(*xyz[:, seg], c, lw=1)
    a.set_box_aspect(None, zoom=0.8)  # room for the axis labels
    a.set_xlabel(lbl[0])
    a.set_ylabel(lbl[1])
    a.set_zlabel(lbl[2])
    a.set_title(title)
fig.suptitle("VCG loop of the Frank leads and loops of the first three principal and periodic components "
             "(two beats)", fontsize=14)
plt.show()

# %% [markdown]
# PCA concentrates the power of the cardiac dipole (the VCG) in its first three components;
# PiCA, guided only by the R-peaks, ranks the components by how periodic they are, and ICA splits
# the beat into independent parts in no particular order.
