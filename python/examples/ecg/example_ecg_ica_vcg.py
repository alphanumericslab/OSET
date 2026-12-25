"""Independent components (JADE) of a 15-lead adult ECG and their directions in the VCG space.

The vectorcardiogram (VCG, here the Frank leads vx, vy, vz, channels 13-15 of the PTB records) is
the trajectory of the heart's electrical dipole in 3-D. ICA (JADE, Cardoso & Souloumiac, 1993) of
the multilead ECG $x$ returns components $s = W x$ and a mixing matrix $A = W^{+}$ with
$x \approx A s$: column $j$ of $A$ is the pattern with which component $j$ appears on the leads. Its
three Frank-lead entries are a direction in the VCG space, which gives a geometric interpretation
of the independent components: each one is the projection of the dipole on a direction of its own.

This example applies JADE to 10 s of a 15-lead PTB record (8 components), and to the content of
the record above 50 Hz (6 components), where the components capture the high-frequency features of
the QRS complex and the noise.

What to look for: most independent components are parts of the QRS complex, one is the T wave and
one the P wave; their directions (numbered arrows) fan out around the QRS loop of the VCG.

Reference: J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non-Gaussian signals," IEE
Proceedings F, 140(6):362-370, 1993, doi:10.1049/ip-f-2.1993.0054.

Python twin of matlab/examples/ecg/example_ecg_ica_vcg.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r
from oset.ecg import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data
# A 15-lead PTB record (12 standard leads and the Frank leads vx, vy, vz; 1 kHz, in mV), 50 s. The
# baseline wander is removed (a zero-phase lowpass at 0.7 Hz subtracted), so that the VCG loops of
# consecutive beats overlap and no component is spent on the drift. The R-peaks are detected on the
# three Frank leads with `peak_det_likelihood` (the consensus peaks); they set the beat windows.
# %%
rec = load_sample("ecg_0009")
fs = rec["fs"]
data = rec["data"][:, 100:50100]
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline removed

# %% [markdown]
# ## Part 1: independent components of the leads
# JADE extracts 8 components from 10 s of the 15 leads (the 15 leads are first reduced to their 8
# main principal directions). The components are scaled to unit standard deviation and given the
# sign that makes their largest beat-averaged deflection positive (the scale and sign of ICA
# components are arbitrary); the columns of $A$ are scaled and signed in the same way, so that
# $x = A s$ still holds. The energy of the mean beat of each component in a P-wave window (250-80
# ms before the R-peak), a QRS window (R-peak $\pm$ 60 ms) and a T-wave window (150-400 ms after the
# R-peak) is printed, and each component is labelled by the window with the most energy.
#
# What to look for: in the stacked components, which are QRS parts (sharp deflections at the
# R-peaks), which is the T wave (a broad wave about 0.3 s after each R-peak) and which is the P wave
# (a small wave about 0.2 s before each R-peak).
# %%
x1 = x[:, :int(10 * fs)]
n_s = x1.shape[1]
t = np.arange(n_s) / fs
r = np.asarray(peak_det_likelihood(x1[12:15], fs)[2], dtype=int)  # consensus R-peaks (0-based)
bw = np.arange(round(-0.25 * fs), round(0.45 * fs))  # beat window: -250 to +450 ms around the R-peak
rb = r[(r + bw[0] >= 0) & (r + bw[-1] < n_s)]
tb = bw / fs
windows = {"P wave": (tb >= -0.25) & (tb <= -0.08), "QRS": np.abs(tb) <= 0.06,
           "T wave": (tb >= 0.15) & (tb <= 0.40)}  # P-wave, QRS and T-wave windows


def normalize(W, sig):
    """Components W @ sig with unit standard deviation and largest beat-averaged deflection positive,
    with the matching mixing matrix."""
    s = W @ sig
    A = np.linalg.pinv(W)
    g = np.std(s, axis=1, ddof=1)
    s, A = s / g[:, None], A * g
    m = np.mean([s[:, k + bw] for k in rb], axis=0)  # mean beats
    sg = np.sign(m[np.arange(len(s)), np.argmax(np.abs(m), axis=1)])
    return s * sg[:, None], A * sg, m * sg[:, None]


s1, A1, m1 = normalize(jade_r(x1, 8), x1)
energy = np.array([np.sum(m1[:, w] ** 2, axis=1) for w in windows.values()])  # windows x components
kind = [list(windows)[k] for k in np.argmax(energy, axis=0)]
print("IC   mean-beat energy:      P       QRS         T   label")
for i in range(len(s1)):
    print(f"{i + 1:2d}   {energy[0, i]:21.1f} {energy[1, i]:9.1f} {energy[2, i]:9.1f}   {kind[i]}")

fig, ax = plt.subplots(figsize=(14, 8), layout="constrained")
for i in range(len(s1)):
    ax.plot(t, s1[i] / 8 - i, color=f"C{i}", lw=0.8)
ax.plot(t[r], np.full(len(r), 1.2), "rv", ms=7, label="R-peaks")
ax.set_yticks(-np.arange(len(s1)), [f"IC {i + 1} ({kind[i]})" for i in range(len(s1))])
ax.set_ylim(-len(s1) + 0.3, 1.5)
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("independent component (offset traces, a.u.)")
ax.grid(True, axis="x")
ax.legend(loc="lower right", bbox_to_anchor=(1, 1))
ax.set_title("The 8 independent components of 10 s of the 15 leads, labelled by their dominant wave")

# %% [markdown]
# The independent components split the beat: most are parts of the QRS complex, one is the
# T wave, one the P wave, and the weakest ones mix waves with noise.
#
# ## Directions of the independent components in the VCG space
# The VCG loop of two beats (Frank leads, mV) in the three planes: frontal (vx, vy), horizontal
# (vx, vz) and sagittal (vz, vy). Each arrow is the direction of an independent component, the
# Frank-lead part of its column of $A$, normalized to a common 3-D length (90% of the largest
# excursion of the loop) and numbered as in the previous figure; its sign is that of the positive
# deflection of the component. Each panel shows the projection of these 3-D arrows, so an arrow
# that is short in one plane points mostly out of it.
#
# What to look for: the QRS components point in several directions around the large QRS loop (ICA
# describes the rotation of the dipole during the QRS by a few fixed directions); the directions of
# the T-wave and P-wave components are those of the smaller T and P loops near the origin.
# %%
seg = np.arange(r[3] - round(0.3 * fs), r[5] - round(0.3 * fs))  # two beats
planes = ((0, 1, "(a) Frontal plane"), (0, 2, "(b) Horizontal plane"), (2, 1, "(c) Sagittal plane"))
lead_lbl = ("vx (mV)", "vy (mV)", "vz (mV)")


def vcg_planes(vcg, A, title, numbers):
    """VCG loop in the three planes, with the normalized directions of the columns of A."""
    u = A[12:15] / np.linalg.norm(A[12:15], axis=0)  # unit directions in the VCG space
    L = 0.9 * np.max(np.linalg.norm(vcg, axis=0))
    fig, ax = plt.subplots(1, 3, figsize=(14, 5.2), layout="constrained")
    for a, (h, v, ttl) in zip(ax, planes):
        a.plot(vcg[h], vcg[v], "k", lw=0.8, label="VCG loop")
        for j in range(u.shape[1]):
            a.annotate("", xy=(L * u[h, j], L * u[v, j]), xytext=(0, 0),
                       arrowprops={"arrowstyle": "-|>", "color": f"C{j}", "lw": 1.8})
            a.text(1.08 * L * u[h, j], 1.08 * L * u[v, j], numbers[j], color=f"C{j}", fontsize=11,
                   fontweight="bold", ha="center", va="center")
        a.set_xlim(-1.2 * L, 1.2 * L)
        a.set_ylim(-1.2 * L, 1.2 * L)
        a.set_aspect("equal")
        a.set_xlabel(lead_lbl[h])
        a.set_ylabel(lead_lbl[v])
        a.set_title(ttl)
        a.grid(True)
    ax[0].legend(loc="lower left", fontsize=9)
    fig.suptitle(title, fontsize=14)


vcg_planes(x1[12:15, seg], A1, "VCG loop (two beats) and the directions of the 8 independent components",
           [str(j + 1) for j in range(A1.shape[1])])

# %% [markdown]
# ## Part 2: independent components above 50 Hz
# The content of the 50 s above 50 Hz (the record minus its zero-phase lowpass at 50 Hz), and 6
# independent components of it, scaled and signed as above, over the same two beats.
#
# What to look for: the high-frequency content is concentrated in the QRS complex (a few tens of
# ms per beat); some components hold the high-frequency QRS content (bursts at every QRS), the
# others are noise between the beats.
# %%
hf = x - lp_filter_zero_phase(x, 50 / fs)  # content above 50 Hz
s2, A2, m2 = normalize(jade_r(hf, 6), hf)
fig, ax = plt.subplots(figsize=(14, 6.5), layout="constrained")
for i in range(len(s2)):
    ax.plot(t[seg], s2[i, seg] / 12 - i, color=f"C{i}", lw=0.8)
ax.plot(t[r[3:5]], np.full(2, 1.2), "rv", ms=7, label="R-peaks")
ax.set_yticks(-np.arange(len(s2)), [f"IC {i + 1}" for i in range(len(s2))])
ax.set_ylim(-len(s2) + 0.3, 1.6)
ax.set_xlim(t[seg[0]], t[seg[-1]])
ax.set_xlabel("time (s)")
ax.set_ylabel("independent component (offset traces, a.u.)")
ax.grid(True, axis="x")
ax.legend(loc="lower right", bbox_to_anchor=(1, 1))
ax.set_title("The 6 independent components of the content above 50 Hz (two beats)")

# %% [markdown]
# ## Directions of the high-frequency components in the VCG space
# The high-frequency VCG (the Frank leads above 50 Hz, mV) of the same two beats, with the
# directions of the 6 high-frequency components, drawn as before.
#
# What to look for: the high-frequency VCG is a small, irregular trajectory (notches and slurs of
# the QRS and noise, a few tens of $\mu$V); its components point in directions of their own, not
# along those of the QRS components above.
# %%
vcg_planes(hf[12:15, seg], A2, "High-frequency VCG (two beats) and the directions of its 6 independent components",
           [str(j + 1) for j in range(A2.shape[1])])
plt.show()

# %% [markdown]
# The mixing vectors of ICA are directions in the VCG space; the independent components of
# the ECG are the projections of the cardiac dipole on a few such directions.
