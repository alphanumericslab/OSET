r"""ICA (JADE) of simulated loops, as the ECG vector loops.

The cardiac electrical activity is often represented by the vectorcardiogram (VCG): the
trajectory of the heart's equivalent dipole in 3-D, which forms loops during each beat. Body
surface ECG leads are, to a first approximation, linear projections (mixtures) of the VCG, so it
is natural to ask what ICA recovers when it is applied to mixtures of loop-shaped signals.

This example simulates two scenarios with a limacon loop ($r = a(1 - b \sin t)$):

1. a planar (2-D) loop with very slow random-walk noise, mixed into three channels;
2. a 3-D loop with lowpass random-walk noise.

The coordinates of a loop are not independent sources: they are deterministic functions of the
same angle $t$. The ICA model therefore does not hold, and JADE (Cardoso and Souloumiac, IEE Proc.
F 140(6), 1993, [doi:10.1049/ip-f-2.1993.0054](https://doi.org/10.1049/ip-f-2.1993.0054)) can only
return the directions that make the projections as non-Gaussian as possible. The example checks
this claim by comparing each estimated source with the true generators (the loop coordinates).

What to look for: in a single noise draw, some generators may be matched well by an ICA source
and others not; repeating the experiment over many noise draws shows that the match is not
reliable. In scenario 1 the two in-plane coordinates come out rotated by an angle that changes
with the (tiny) noise; in scenario 2 the coordinates $x$ and $z$ compete for one ICA source. ICA of ECG loops is a geometric decomposition of the
loops, not a separation of independent generators. Try changing the noise levels or the loop
parameters `a` and `b`.

Python twin of matlab/examples/bss/example_ica_simulated_loops.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import colon, randn
from oset.bss import jade_r
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## The loop
# A limacon in polar coordinates, sampled over ten turns with a step of 0.01 rad in the angle $t$
# (the "time" of the example). The coordinates are unitless (a.u.).
# %%
a, b = 2, 2
t = colon(0, 0.01, 20 * np.pi)
r = a * (1 - b * np.sin(t))
x, y = r * np.cos(t), r * np.sin(t)

# %% [markdown]
# ## Scenario 1: a planar loop mixed in 3-D
# The third coordinate is a slow random walk only, so the mixture is close to rank 2. JADE
# returns the separating matrix `W1`; its pseudo-inverse `A1` gives the source directions.
# %%
# scenario 1: a planar loop with slow random-walk noise, mixed in 3-D
x1 = x + 0.0001 * np.cumsum(randn(1, len(t)).ravel())
y1 = y + 0.0002 * np.cumsum(randn(1, len(t)).ravel())
z1 = 0.0001 * np.cumsum(randn(1, len(t)).ravel())
A0 = np.array([[1, 1, -2], [1, 1, 1], [-0.2, 1, 1]])
data1 = A0 @ np.vstack([x1, y1, z1])
W1 = jade_r(data1)
s1 = W1 @ data1
A1 = np.linalg.pinv(W1)

# %% [markdown]
# ## Scenario 2: a 3-D loop
# A third coordinate $z = 2 \cos t$ makes the loop three-dimensional; each channel gets its own
# lowpass-filtered random-walk noise (baseline-like drift).
# %%
# scenario 2: a 3-D loop with lowpass random-walk noise
z = 2 * np.cos(t)
A0 = np.array([[-1, 1, -2], [1, 1, 1], [-0.2, 1, 1]])
xyz = A0 @ np.vstack([x, y, z])
data2 = np.zeros_like(xyz)
for k in range(3):
    data2[k] = xyz[k] + 0.05 * lp_filter_zero_phase(np.cumsum(randn(1, len(t)).ravel()), 0.001)
W2 = jade_r(data2)
s2 = W2 @ data2
A2 = np.linalg.pinv(W2)

# %% [markdown]
# ## Matching the ICA sources to the true generators
# The true generators are the coordinates before mixing: $(x_1, y_1, z_1)$ in scenario 1 (the
# planar loop and the random-walk third coordinate) and $(x, y, z)$ in scenario 2. The absolute
# correlation coefficients $|\rho(\text{generator}_i, \text{source}_j)|$ are computed, and each
# generator is paired with its most correlated ICA source (greedy assignment), whose sign and scale
# are then fitted by least squares.
# %%
def match_sources(S, Shat):
    """Absolute correlations |rho(s_i, shat_j)| and the estimates reordered, signed and scaled to S."""
    m = S.shape[0]
    C = np.abs(np.corrcoef(S, Shat)[:m, m:])
    order = np.zeros(m, dtype=int)
    Cw = C.copy()
    for _ in range(m):
        i, j = np.unravel_index(np.argmax(Cw), Cw.shape)
        order[i] = j
        Cw[i, :] = -1
        Cw[:, j] = -1
    Sm = np.zeros_like(S)
    for i, j in enumerate(order):
        yy = Shat[j] - Shat[j].mean()
        xx = S[i] - S[i].mean()
        Sm[i] = (yy @ xx) / (yy @ yy) * yy + S[i].mean()
    return C, order, Sm


gen1 = np.vstack([x1, y1, z1])
gen2 = np.vstack([x, y, z])
scen = [("Scenario 1 (planar loop)", data1, s1, A1, gen1, ["$x_1$", "$y_1$", "$z_1$"]),
        ("Scenario 2 (3-D loop)", data2, s2, A2, gen2, ["$x$", "$y$", "$z$"])]
match = [match_sources(g, s) for _, _, s, _, g, _ in scen]
for (name, *_), (C, order, _) in zip(scen, match):
    print(name)
    print("  |corr(generator i, ICA source j)|:\n", np.round(C, 3))
    print("  matched ICA source of each generator:", order + 1)

# %% [markdown]
# ## The data and the ICA directions
# What to look for: the three 2-D projections of the mixtures of each scenario, with the ICA
# directions (the columns of $A = W^{-1}$ normalized to unit length, red: one arrow per source,
# drawn from the data mean in both senses; a short arrow points out of the plane of the
# projection). The directions follow the geometry of the loop (its symmetry axis and its extent),
# not the original coordinate axes, which are not orthogonal after mixing.
# %%
pairs = ((0, 1), (0, 2), (1, 2))
for name, dd, s, A, g, lab in scen:
    mn = dd.mean(axis=1)
    L = 0.5 * np.max(np.ptp(dd, axis=1))  # arrow half-length: half the largest extent of the data
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.8), layout="constrained")
    for ax, (i, j) in zip(axs, pairs):
        ax.plot(dd[i], dd[j], ".", color="C0", markersize=1)
        for k in range(3):
            v = L * A[[i, j], k] / np.linalg.norm(A[:, k])  # projection of the unit direction
            ax.annotate("", xy=mn[[i, j]] + v, xytext=mn[[i, j]] - v,
                        arrowprops={"arrowstyle": "<->", "color": "r", "lw": 2})
            ax.text(*(mn[[i, j]] + 1.1 * v), f"{k + 1}", color="r", fontsize=11)
        ax.set_xlabel(f"channel {i + 1} (a.u.)")
        ax.set_ylabel(f"channel {j + 1} (a.u.)")
        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(True)
    fig.suptitle(f"{name}: the mixtures and the three ICA directions (numbered)")
    plt.show()

# %% [markdown]
# The ICA directions are oblique to each other and to the loop: they are the axes along which the
# projections of the loop are the most non-Gaussian. In scenario 1, channels 1 and 2 differ only
# by the tiny third coordinate, so their projection collapses onto a line.

# %% [markdown]
# ## ICA sources versus true generators
# What to look for: for each true generator (black), its matched ICA source (red, dashed), over the
# same window (the first three turns, $0 \le t < 6\pi$). A matched source that lies on its generator
# (correlation close to 1) is a true recovery; a source that only partly follows it is a mixture
# of several generators.
# %%
win = t < 6 * np.pi
for (name, dd, s, A, g, lab), (C, order, Sm) in zip(scen, match):
    fig, axs = plt.subplots(3, 1, figsize=(14, 6.9), sharex=True, layout="constrained")
    for i, ax in enumerate(axs):
        ax.plot(t[win], g[i, win], "k", lw=2, label="true generator")
        ax.plot(t[win], Sm[i, win], "r--", lw=1.2, label="matched ICA source (scaled)")
        ax.set_ylabel(f"{lab[i]} (a.u.)")
        ax.set_title(f"{lab[i]} and ICA source {order[i] + 1}: |correlation| = {C[i, order[i]]:.3f}", fontsize=10)
        ax.grid(True)
    axs[0].legend(loc="lower left", bbox_to_anchor=(0.0, 1.15), ncol=2)
    axs[-1].set_xlabel("loop angle t (rad)")
    fig.suptitle(f"{name}: each true generator and its best-matching ICA source")
    plt.show()

# %% [markdown]
# In a single draw, some generators may be matched well and others not, and which ones depends
# on the noise draw: the repeated draws below show how much the match varies.

# %% [markdown]
# ## The correlation matrices
# What to look for: a permutation of the identity (one entry close to 1 in each row and each
# column) would mean that ICA separated the generators in this draw.
# %%
fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
for ax, (name, *_, lab), (C, *_) in zip(axs, scen, match):
    im = ax.imshow(C, vmin=0, vmax=1, cmap="viridis")
    for i in range(3):
        for j in range(3):
            ax.text(j, i, f"{C[i, j]:.2f}", ha="center", va="center", color="k" if C[i, j] > 0.5 else "w")
    ax.set_xticks(range(3), [f"ICA {j + 1}" for j in range(3)])
    ax.set_yticks(range(3), lab)
    ax.set_xlabel("ICA source")
    ax.set_ylabel("true generator")
    ax.set_title(name)
fig.colorbar(im, ax=axs, label="|correlation coefficient|")
fig.suptitle("Correlation between the loop coordinates and the ICA sources (one noise draw)")
plt.show()

# %% [markdown]
# A single draw can look like a separation or not; only repeating the experiment tells.

# %% [markdown]
# ## Repeated noise draws
# Both scenarios are repeated `n_trials` = 50 times with new noise draws (the loop and the mixing
# matrices are unchanged), and the absolute correlation of each generator with its matched ICA
# source is collected.
# %%
n_trials = 50
mc = np.zeros((2, n_trials, 3))  # scenario, trial, generator
A01 = np.array([[1, 1, -2], [1, 1, 1], [-0.2, 1, 1]])
A02 = np.array([[-1, 1, -2], [1, 1, 1], [-0.2, 1, 1]])
for k in range(n_trials):
    g1 = np.vstack([x + 0.0001 * np.cumsum(randn(1, len(t)).ravel()),
                    y + 0.0002 * np.cumsum(randn(1, len(t)).ravel()),
                    0.0001 * np.cumsum(randn(1, len(t)).ravel())])
    d1 = A01 @ g1
    C, order, _ = match_sources(g1, jade_r(d1) @ d1)
    mc[0, k] = C[np.arange(3), order]
    d2 = A02 @ gen2
    for c in range(3):
        d2[c] = d2[c] + 0.05 * lp_filter_zero_phase(np.cumsum(randn(1, len(t)).ravel()), 0.001)
    C, order, _ = match_sources(gen2, jade_r(d2) @ d2)
    mc[1, k] = C[np.arange(3), order]
for s_, (name, *_) in enumerate(scen):
    print(f"{name}: median matched |corr| per generator {np.round(np.median(mc[s_], axis=0), 3)}, "
          f"min {np.round(mc[s_].min(axis=0), 3)}")

# %% [markdown]
# What to look for: each dot is one draw (spread horizontally for readability), the black bar is
# the median. A generator that ICA recovers would sit at 1 in every draw. The dotted line is
# $1/\sqrt{2} \approx 0.71$, the correlation of a coordinate with a direction rotated by 45 degrees.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 4.6), sharey=True, layout="constrained")
jitter = 0.08 * np.linspace(-1, 1, n_trials)
for s_, (ax, (name, *_, lab)) in enumerate(zip(axs, scen)):
    for i in range(3):
        ax.plot(i + jitter, mc[s_, :, i], "o", color=f"C{i}", markersize=4, alpha=0.7)
        ax.plot([i - 0.2, i + 0.2], [np.median(mc[s_, :, i])] * 2, "k", lw=2.5)
    ax.axhline(1 / np.sqrt(2), color="k", ls=":", lw=1)
    ax.set_xticks(range(3), lab)
    ax.set_xlabel("true generator")
    ax.set_title(f"{name}, {n_trials} noise draws")
    ax.grid(True, axis="y")
axs[0].set_ylabel("|correlation| with the matched ICA source")
axs[0].set_ylim(0, 1.02)
fig.suptitle("Over repeated noise draws, ICA does not reliably recover the loop coordinates")
plt.show()

# %% [markdown]
# In scenario 1 the third coordinate (the random walk) is isolated, but the two in-plane
# coordinates come out rotated by an angle that changes from draw to draw (their correlations
# spread down towards 0.71): the loop alone does not fix the ICA rotation within its plane. In
# scenario 2, $y$ is matched in most draws, whereas $x$ and $z = 2\cos t$ compete for the same
# ICA source: $z$ takes it in almost every draw, leaving $x$ with a poor match. The rows of the
# correlation matrices spread over several ICA sources because the coordinates of a loop are not
# independent: there are no independent sources for ICA to recover.
