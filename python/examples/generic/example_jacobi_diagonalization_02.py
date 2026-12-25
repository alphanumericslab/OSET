r"""The classical Jacobi algorithm for symmetric matrix diagonalization (largest entry first).

The classical Jacobi algorithm (Golub and Van Loan, Sec. 8.4) zeroes, at each step, the largest
off-diagonal entry of the symmetric matrix with a plane rotation. Each step reduces the
off-diagonal norm; compared with the cyclic version, it requires a search for the largest entry
but needs fewer rotations.

What to look for: the off-diagonal norm $\|\mathrm{off}(P)\|_F$ and the largest off-diagonal entry,
on a logarithmic scale, after each rotation: they fall until they reach the rounding floor (after
about 18 rotations), where the remaining entries are rounding errors of the rotations, below
machine precision times $\|A\|_F$; the off-diagonal energy $e$ (the squared norm, recorded by the legacy
example) is then about $10^{-30}$, the -300 dB floor of the legacy plot. The sorted diagonal of $P$
converges to the eigenvalues of $A$ as fast.

Ref: Golub and Van Loan, Matrix computations, JHU Press, 1996, Sec 8.4. Python twin of
matlab/examples/generic/example_jacobi_diagonalization_02.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _householder / _jacobi helpers
from _jacobi import A, rotation, sym_schur2

# %% [markdown]
# ## Rotations of the largest off-diagonal entry
# 25 rotations; the off-diagonal energy e (sum of the squared off-diagonal entries) is recorded after
# each one, with the largest off-diagonal entry and the error of the sorted diagonal of P against the
# eigenvalues of A.
# %%
N, ITR = 4, 25
P = A.copy()
U = np.eye(N)
e = np.zeros(ITR)
largest = np.zeros(ITR)  # the largest off-diagonal entry after each rotation
eig_err = np.zeros(ITR)  # max |sorted diag(P) - eig(A)|
lam = np.linalg.eigvalsh(A)
for k in range(ITR):
    B = np.triu(np.abs(P), 1)
    j, i = divmod(int(np.argmax(B.T == B.max())), N)  # MATLAB find (column-major): first match
    Uk = rotation(N, i, j, *sym_schur2(P[i, i], P[j, j], P[i, j]))
    P = Uk.T @ P @ Uk
    e[k] = np.sum((P - np.diag(np.diag(P))) ** 2)
    largest[k] = np.max(np.triu(np.abs(P), 1))
    eig_err[k] = np.max(np.abs(np.sort(np.diag(P)) - lam))
    U = U @ Uk
print("P =\n", P, "\nU =\n", U, "\neig(A) =", lam)
print(f"off-diagonal energy at the end: {e[-1]:.1e} ({10 * np.log10(e[-1]):.0f} dB); "
      f"eps*||A||_F = {np.finfo(float).eps * np.linalg.norm(A):.1e}")

# %% [markdown]
# ## Convergence
# What to look for: the off-diagonal norm (the square root of e), the largest off-diagonal entry and
# the eigenvalue error all fall to the rounding floor. There, the largest entry of the upper triangle
# (the one the algorithm searches and zeroes) keeps falling, while the norm stays near $10^{-15}$: in
# floating point, $U_k^T P U_k$ is not exactly symmetric, and the rounding errors left in the lower
# triangle (about $10^{-16}$ each) are never searched; that floor is the precision of the arithmetic.
# %%
rot = np.arange(1, ITR + 1)
plt.figure(figsize=(10.5, 5.5))
plt.semilogy(rot, np.sqrt(e), "o-", color="C1", label=r"$\|\mathrm{off}(P)\|_F = \sqrt{e}$")
plt.semilogy(rot, largest, "^-", color="C2", ms=5, label="largest off-diagonal entry")
plt.semilogy(rot, eig_err, "s-", color="C4", ms=5, label=r"max |sorted diag(P) - eig(A)|")
plt.axhline(np.finfo(float).eps * np.linalg.norm(A), color="k", ls=":", label=r"eps $\|A\|_F$")
plt.xlabel("rotation")
plt.ylabel("magnitude (same units as A)")
plt.title("The classical Jacobi algorithm converges to the rounding floor in about 18 rotations", fontsize=11)
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.grid(True, which="both")
plt.tight_layout()
plt.show()
