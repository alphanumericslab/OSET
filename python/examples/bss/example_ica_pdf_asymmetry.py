r"""Effect of an asymmetric data distribution on ICA (JADE): a folded noisy rose curve.

ICA assumes independent sources, but practical ICA algorithms only use a few statistics of the
data: JADE uses the second- and fourth-order cumulants. Odd-order statistics (such as the
skewness of an asymmetric distribution) are ignored, so the estimated directions depend on how
the data distribution deviates from the model.

This example builds a noisy two-dimensional "rose" curve ($r = \sin^4 2t$ in polar
coordinates), folds it to the upper half-plane, which makes its distribution asymmetric, and
compares the ICA directions of the folded data with those of the data symmetrized by adding its
mirror image $-x$.

What to look for: for the symmetrized data the ICA directions align with the symmetry axes of the
petals; for the asymmetric data they do not. In ECG analysis, the vectorcardiogram loops are
asymmetric, so this effect matters when ICA is applied to multilead ECG.

Reference for JADE: J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non-Gaussian signals",
IEE Proc. F 140(6):362-370, 1993, [doi:10.1049/ip-f-2.1993.0054](https://doi.org/10.1049/ip-f-2.1993.0054).

Python twin of matlab/examples/bss/example_ica_pdf_asymmetry.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import colon, randn
from oset.bss import jade_r

# %% [markdown]
# ## Data
# The rose curve with additive Gaussian noise; the second coordinate is folded with an absolute
# value.
# %%
t = np.append(colon(0, 0.001, 16 * np.pi), 0.0)
r = np.sin(2.0 * t) ** 4
d = np.vstack([r * np.cos(t), r * np.sin(t)])
d = d + 0.04 * randn(*d.shape)
d[1] = np.abs(d[1])  # fold to the upper half-plane (asymmetric distribution)

# %% [markdown]
# ## ICA of the asymmetric and the symmetrized data
# The columns of the mixing matrix $A = W^{-1}$ (pseudo-inverse) are the estimated source
# directions, drawn as arrows from the data mean (asymmetric case) or from the origin (symmetrized
# case).
# %%
mn = d.mean(axis=1)
A_asym = np.linalg.pinv(jade_r(d))                    # ICA of the asymmetric data
A_sym = np.linalg.pinv(jade_r(np.hstack([d, -d])))    # ICA of the data and its mirror image

# %% [markdown]
# ## Skewness of the coordinates
# The skewness $E[(x - \mu)^3] / \sigma^3$ of each coordinate measures the asymmetry of its
# distribution (0 for a symmetric one). Folding makes $x_2$ strongly skewed; the mirror image makes
# both coordinates exactly symmetric.
# %%
def skew(v):
    """Skewness of each row of v."""
    d = v - v.mean(axis=1, keepdims=True)
    return np.mean(d ** 3, axis=1) / np.mean(d ** 2, axis=1) ** 1.5


print("skewness of (x_1, x_2), asymmetric data: ", np.round(skew(d), 3))
print("skewness of (x_1, x_2), symmetrized data:", np.round(skew(np.hstack([d, -d])), 3))

# %% [markdown]
# ## Results
# What to look for: the data (blue), its mirror image (green, symmetrized case only) and the ICA
# directions (black arrows, from the data mean). Left: the asymmetric data, where the ICA directions
# do not follow the axes of the petals (here they lie along the coordinate axes). Right: the
# symmetrized data, where they follow the axes of the petals.
# %%
fig, axs = plt.subplots(1, 2, figsize=(13, 6.4), layout="constrained")
sk_a, sk_s = skew(d), skew(np.hstack([d, -d]))
for ax, A, title, center, mirror in (
        (axs[0], A_asym, f"Asymmetric data (skewness of $x_2$: {sk_a[1]:.2f}):\nthe ICA directions miss the petals",
         mn, False),
        (axs[1], A_sym, f"Symmetrized data (skewness of $x_2$: {abs(sk_s[1]):.2f}):\nthe ICA directions follow the petals",
         np.zeros(2), True)):
    ax.plot(d[0], d[1], "b.", markersize=1)
    if mirror:
        ax.plot(-d[0], -d[1], "g.", markersize=1)
    for k in range(2):
        for sgn in (1, -1):
            ax.quiver(center[0], center[1], sgn * A[0, k], sgn * A[1, k], angles="xy", scale_units="xy",
                      scale=0.5, color="k")
    ax.plot(center[0], center[1], "ro")
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_aspect("equal")
    ax.grid(True)
    ax.set_xlabel("$x_1$ (a.u.)")
    ax.set_ylabel("$x_2$ (a.u.)")
    ax.set_title(title)
plt.show()

# %% [markdown]
# The petals are the same in both data sets; the mirror image only removes the asymmetry (the
# skewness), which JADE does not measure. Yet the directions change: on asymmetric data the ICA
# directions are set by the mismatch between the data and the ICA model, not by the petals.
