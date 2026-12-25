r"""The nearest orthogonal matrix (orthogonal Procrustes problem): SVD, matrix square root, recursions.

The orthogonal Procrustes problem asks for the orthogonal matrix $R$ nearest to a given matrix $M$
(in the Frobenius norm). Its solution is the orthogonal factor of the polar decomposition
$M = R H$ ($H$ symmetric positive definite): P. H. Schönemann, "A generalized solution of the
orthogonal Procrustes problem," Psychometrika 31(1):1-10, 1966,
[doi:10.1007/BF02289451](https://doi.org/10.1007/BF02289451). It can be computed in several ways:

* from the SVD $M = U S V^T$: $R_1 = U V^T$;
* by the matrix square root: $R_2 = M (M^T M)^{-1/2}$;
* by the recursion of this legacy example, $Q_{k+1} = 2 M (Q_k^{-1} M + M^T Q_k)^{-1}$ from $Q_0 = M$
  (pseudo-inverses), whose fixed point is $R$ ($R^{-1} M = M^T R = H$): $R_3$ after 10 iterations;
* by the Newton iteration $Z_{k+1} = (Z_k + Z_k^{-T})/2$ from $Z_0 = M$: N. J. Higham, "Computing
  the polar decomposition, with applications," SIAM J. Sci. Stat. Comput. 7(4):1160-1174, 1986,
  [doi:10.1137/0907079](https://doi.org/10.1137/0907079).

What to look for: the SVD and the square root agree to machine precision, the legacy recursion
does not: its error falls quadratically to about $10^{-10}$ and then grows again. Its fixed point is
unstable: in the basis of the singular vectors of $M$, a small error $E$ ($Q = R(I + E)$, $E$ skew)
becomes $E_{ij}(1 - \sigma_i/\sigma_j)/2$ at each step, so the rounding errors grow by up to
$(\sigma_{max}/\sigma_{min} - 1)/2$ per iteration, which exceeds 1 when $\sigma_{max}/\sigma_{min} > 3$.
The Newton iteration converges as fast and stays at machine precision. Try other N (the spread of
the singular values of a Gaussian matrix grows with N).

Python twin of matlab/examples/generic/example_orthogonal_procrustes.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn

# %% [markdown]
# ## Solutions of the orthogonal Procrustes problem
# A 5 x 5 Gaussian matrix M; the SVD and square root solutions, and 10 iterations of the legacy
# recursion.
# %%
N = 5
M = randn(N, N)
U, sv, Vt = np.linalg.svd(M)
R1 = U @ Vt                                  # the SVD approach
d, W = np.linalg.eigh(M.T @ M)
R2 = M @ (W @ np.diag(d ** -0.5) @ W.T)      # the square root method: M (M'M)^(-1/2)
n_iter = 10
Q = M
for _ in range(n_iter):                      # the legacy recursive method
    Q = 2 * M @ np.linalg.pinv(np.linalg.pinv(Q) @ M + M.T @ Q)
R3 = Q
print(f"singular values of M: {np.array2string(sv, precision=3)}; sigma_max/sigma_min = {sv[0] / sv[-1]:.1f}, "
      f"error growth factor (sigma_max/sigma_min - 1)/2 = {(sv[0] / sv[-1] - 1) / 2:.1f}")
print(f"|R1 - R2| = {np.abs(R1 - R2).max():.1e}, |R1 - R3| = {np.abs(R1 - R3).max():.1e}, "
      f"|R1' R1 - I| = {np.abs(R1.T @ R1 - np.eye(N)).max():.1e}")

# %% [markdown]
# ## Convergence of the two recursions
# The Frobenius distance to the SVD solution over 20 iterations of the legacy recursion and of the
# Newton iteration, on a logarithmic scale; the dotted line is the machine precision (eps) times
# $\sqrt{N}$.
#
# What to look for: both converge quadratically over the first iterations (the number of correct
# digits doubles); the legacy recursion then diverges, its error growing by about the factor
# $(\sigma_{max}/\sigma_{min} - 1)/2$ per iteration (its value after 10 iterations, $R_3$, is far from
# machine precision), while the Newton iteration stays at machine precision.
# %%
n_show = 20
err_legacy = np.zeros(n_show)
err_newton = np.zeros(n_show)
Q = M
Z = M
for k in range(n_show):
    Q = 2 * M @ np.linalg.pinv(np.linalg.pinv(Q) @ M + M.T @ Q)
    Z = (Z + np.linalg.inv(Z).T) / 2
    err_legacy[k] = np.linalg.norm(Q - R1)
    err_newton[k] = np.linalg.norm(Z - R1)
print(f"Newton iteration after {n_show} iterations: |R1 - Z| = {np.abs(R1 - Z).max():.1e}")
plt.figure(figsize=(10.5, 5.5))
it = np.arange(1, n_show + 1)
plt.semilogy(it, err_legacy, "o-", color="C3", label=r"legacy: $Q \leftarrow 2M(Q^{-1}M + M^TQ)^{-1}$")
plt.semilogy(it, err_newton, "s-", color="C0", label=r"Newton: $Z \leftarrow (Z + Z^{-T})/2$")
plt.axhline(np.finfo(float).eps * np.sqrt(N), color="k", ls=":", label=r"eps $\sqrt{N}$")
plt.axvline(n_iter, color="0.5", ls="--", lw=1)
plt.text(n_iter + 0.2, 1e-2, "$R_3$ (10 iterations)", color="0.3", fontsize=9)
plt.xticks(it[1::2])
plt.xlabel("iteration k")
plt.ylabel(r"$\|Q_k - R_1\|_F$")
plt.title("The legacy recursion is unstable; the Newton iteration is not", fontsize=11)
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.grid(True, which="both")
plt.tight_layout()
plt.show()
