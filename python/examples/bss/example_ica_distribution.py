r"""ICA (JADE) of three sources with different distributions mixed by a fixed matrix.

Independent component analysis (ICA) models multichannel data as an instantaneous linear mixture
$x(t) = A s(t)$ of statistically independent sources $s(t)$, and estimates a separating matrix $W$
such that $\hat{s}(t) = W x(t)$ recovers the sources. ICA cannot recover the order, the sign or
the scale of the sources (they are absorbed by the unknown mixing matrix), and it requires at most
one Gaussian source: independence is measured by higher-order statistics, which vanish for
Gaussian variables.

This example mixes three sources with very different amplitude distributions (a smooth
periodic wave, a binary square wave and filtered uniform noise) and separates them with JADE
(joint approximate diagonalization of eigenmatrices, `jade_r`; Cardoso and Souloumiac, "Blind
beamforming for non-Gaussian signals", IEE Proc. F 140(6), 1993,
[doi:10.1049/ip-f-2.1993.0054](https://doi.org/10.1049/ip-f-2.1993.0054)), which uses
fourth-order cumulants. The estimates are then matched to the true sources (order, sign and
scale), and the experiment is repeated with two Gaussian sources, which JADE cannot separate.

What to look for: each matched estimate overlays its true source, and the matrix of absolute
correlations between true and estimated sources is a permutation of the identity; with two
Gaussian sources, only the non-Gaussian one is recovered and the two Gaussian ones stay mixed.
Try changing the mixing matrix `A` (e.g. making two rows nearly equal, which makes the mixture
ill-conditioned).

Python twin of matlab/examples/bss/example_ica_distribution.m.
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import ellip, ellipord, lfilter

from oset._compat import rand, randn
from oset.bss import jade_r

# %% [markdown]
# ## The sources
# Three sources of 1000 samples: $s_1$ a squared sinusoid (smooth, periodic, sub-Gaussian), $s_2$
# a square wave (binary, strongly sub-Gaussian) and $s_3$ uniform noise lowpass filtered by an
# elliptic filter (close to Gaussian after the filtering, which averages the samples). The sources
# are unitless (a.u.); time is the sample index.
# %%
Wp, Ws, Rp, Rs = 0.2, 0.25, 0.5, 60          # elliptic lowpass filter of the noise source
N, Wn = ellipord(Wp, Ws, Rp, Rs)
b_lp, a_lp = ellip(N, Rp, Rs, Wn)

N = 1000
n = np.arange(N)
s1 = np.sin(2 * np.pi * 0.003 * n) ** 2
s2 = (np.floor(n / 53) % 2 != 0).astype(float)  # square wave
s3 = lfilter(b_lp, a_lp, 0.3 * (rand(1, N).ravel() - 0.5))
S = np.vstack([s1, s2, s3])

# %% [markdown]
# ## Mixing and separation
# The sources are mixed by a fixed 3 x 3 matrix and separated by JADE. `jade_r` returns the
# separating matrix $W$; the estimated sources are $\hat{s} = W x$.
# %%
A = np.array([[1, 2, 3], [1, -1, 4], [3, 2, 5]], dtype=float)
X = A @ S
W = jade_r(X)
Shat = W @ X


# %% [markdown]
# ## Matching the estimates to the sources
# Since ICA leaves order, sign and scale undetermined, the estimates are compared with the true
# sources through the matrix of absolute correlation coefficients $|\rho(s_i, \hat{s}_j)|$. Each
# true source is paired with its most correlated estimate (greedy assignment), whose sign and
# scale are then fitted by least squares on the zero-mean signals (the mean is also undetermined).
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
        y = Shat[j] - Shat[j].mean()
        x = S[i] - S[i].mean()
        Sm[i] = (y @ x) / (y @ y) * y + S[i].mean()
    return C, order, Sm


C, order, Smatched = match_sources(S, Shat)
print("estimate matched to each source:", order + 1)
print("|corr(s_i, matched estimate)|:", np.round(C[np.arange(3), order], 4))

# %% [markdown]
# ## Sources, mixtures and matched estimates
# What to look for: each row is one source. The middle column (the mixtures) shows that every
# sensor sees a blend of all three sources; in the right column the matched JADE estimate (red,
# dashed) lies on the true source (black).
# %%
fig, axs = plt.subplots(3, 3, figsize=(14, 7.2), sharex=True, layout="constrained")
for i in range(3):
    axs[i, 0].plot(n, S[i], "k", lw=1)
    axs[i, 0].set_ylabel(f"$s_{i + 1}$ (a.u.)")
    axs[i, 1].plot(n, X[i], "C0", lw=1)
    axs[i, 1].set_ylabel(f"$x_{i + 1}$ (a.u.)")
    axs[i, 2].plot(n, S[i], "k", lw=1.5, label="true source")
    axs[i, 2].plot(n, Smatched[i], "r--", lw=1, label="matched JADE estimate")
    axs[i, 2].set_ylabel(f"$s_{i + 1}$, $\\hat{{s}}_{order[i] + 1}$ (a.u.)")
for ax in axs.flat:
    ax.grid(True)
for ax in axs[-1]:
    ax.set_xlabel("sample index n")
axs[0, 0].set_title("True sources")
axs[0, 1].set_title("Mixtures x = A s")
axs[0, 2].set_title("Matched JADE estimates")
axs[0, 2].legend(loc="lower left", bbox_to_anchor=(0.0, 1.12), ncol=2, fontsize=9)
fig.suptitle("JADE recovers the three non-Gaussian sources from their mixtures")
plt.show()

# %% [markdown]
# The matched estimates are indistinguishable from the true sources, although the mixtures look
# nothing like them.

# %% [markdown]
# ## The scatter plot of the mixtures
# What to look for: the binary source $s_2$ splits the mixture cloud into two parallel, thin slabs
# (one per level of the square wave), each slab being the image of the $(s_1, s_3)$ plane under
# $A$. Since $s_3$ is small, the slabs look like two parallel strips stretched along the image of
# the $s_1$ axis. ICA finds the directions of these edges.
# %%
ax = plt.figure(figsize=(6.5, 6)).add_subplot(projection="3d")
for lev, col in ((0, "C0"), (1, "C1")):
    k = s2 == lev
    ax.plot(X[0, k], X[1, k], X[2, k], ".", color=col, markersize=2, label=f"$s_2 = {lev}$")
ax.set_xlabel("$x_1$ (a.u.)")
ax.set_ylabel("$x_2$ (a.u.)")
ax.set_zlabel("$x_3$ (a.u.)")
ax.legend(loc="upper left")
ax.set_title("The binary source splits the mixtures into two slabs")
plt.show()

# %% [markdown]
# The two colours (the two levels of $s_2$) occupy two parallel strips: the distribution of the
# mixtures is not a filled parallelepiped, because one source only takes two values.

# %% [markdown]
# ## Two Gaussian sources: where ICA fails
# The smooth wave and the filtered noise are replaced by two independent white Gaussian sources
# (unit variance); the square wave is kept. The same mixing matrix and JADE are applied, over 100
# independent draws of the Gaussian sources (`n_trials`). For comparison, the original
# non-Gaussian experiment is also repeated 100 times with new draws of the filtered uniform noise.
# Since any rotation of two independent Gaussian sources is still a pair of independent Gaussian
# sources, JADE returns an arbitrary rotation of them, set by the sampling fluctuations of their
# cumulants: the matched correlation is then $\max(|\cos\theta|, |\sin\theta|)$ for an arbitrary
# angle $\theta$, anywhere between $1/\sqrt{2} \approx 0.71$ (a 45 degree error) and 1.
# %%
n_trials = 100
corr_gauss = np.zeros((n_trials, 2))     # matched |corr| of the two Gaussian sources
corr_square = np.zeros(n_trials)         # matched |corr| of the square wave (with Gaussian sources)
corr_nongauss = np.zeros((n_trials, 3))  # matched |corr| of the three non-Gaussian sources
for k in range(n_trials):
    Sg = np.vstack([randn(1, N).ravel(), s2, randn(1, N).ravel()])
    Cg, og, _ = match_sources(Sg, jade_r(A @ Sg) @ (A @ Sg))
    cm = Cg[np.arange(3), og]
    corr_gauss[k] = cm[[0, 2]]
    corr_square[k] = cm[1]
    Sk = np.vstack([s1, s2, lfilter(b_lp, a_lp, 0.3 * (rand(1, N).ravel() - 0.5))])
    Ck, ok, _ = match_sources(Sk, jade_r(A @ Sk) @ (A @ Sk))
    corr_nongauss[k] = Ck[np.arange(3), ok]
print(f"non-Gaussian sources: min matched |corr| over {n_trials} trials = {corr_nongauss.min():.3f}")
print(f"two Gaussian sources: matched |corr| median {np.median(corr_gauss):.3f}, "
      f"range {corr_gauss.min():.3f}-{corr_gauss.max():.3f}; square wave min {corr_square.min():.3f}")

# %% [markdown]
# What to look for: (a) for the first experiment, every row of the correlation matrix has one entry
# close to 1 (a permutation). (b) Over the repeated draws, the matched correlations of the
# non-Gaussian sources and of the square wave all stay close to 1, whereas those of the two Gaussian
# sources spread between about 0.71 (dotted line) and 1: the Gaussian pair is not separated.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 5), layout="constrained", gridspec_kw={"width_ratios": [1, 1.6]})
im = axs[0].imshow(C, vmin=0, vmax=1, cmap="viridis")
for i in range(3):
    for j in range(3):
        axs[0].text(j, i, f"{C[i, j]:.2f}", ha="center", va="center", color="k" if C[i, j] > 0.5 else "w")
axs[0].set_xticks(range(3), [f"$\\hat{{s}}_{j + 1}$" for j in range(3)])
axs[0].set_yticks(range(3), [f"$s_{i + 1}$" for i in range(3)])
axs[0].set_xlabel("JADE estimate")
axs[0].set_ylabel("true source")
axs[0].set_title("(a) |correlation|, non-Gaussian sources: a permutation")
fig.colorbar(im, ax=axs[0], label="|correlation coefficient|", shrink=0.8)
bins = np.linspace(0.6, 1.0, 41)
axs[1].hist(corr_nongauss.ravel(), bins, color="C2", alpha=0.7, label="non-Gaussian sources $s_1, s_2, s_3$")
axs[1].hist(corr_square, bins, color="C1", alpha=0.7, label="square wave, with two Gaussian sources")
axs[1].hist(corr_gauss.ravel(), bins, color="C0", alpha=0.7, label="the two Gaussian sources")
axs[1].axvline(1 / np.sqrt(2), color="k", ls=":", label="$1/\\sqrt{2}$ (45 degree error)")
axs[1].set_xlabel("|correlation| between a source and its matched estimate")
axs[1].set_ylabel(f"count ({n_trials} draws)")
axs[1].set_yscale("log")
axs[1].grid(True)
axs[1].legend(loc="upper left")
axs[1].set_title("(b) Two Gaussian sources come out in an arbitrary rotation")
plt.show()

# %% [markdown]
# With non-Gaussian sources JADE recovers every source in every draw. With two Gaussian sources
# the square wave is still recovered, but the Gaussian pair comes out rotated by an arbitrary
# angle that changes from draw to draw: their matched correlations cover the whole range
# from 0.71 to 1.
