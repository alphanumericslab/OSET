r"""Jacobi's cyclic-by-row algorithm for symmetric matrix diagonalization (error per sweep and pair).

The Jacobi method diagonalizes a symmetric matrix by a sequence of plane (Givens) rotations, each
of which zeroes one off-diagonal pair $(p, q)$; the rotation angle comes from the symmetric 2 x 2
Schur decomposition (`sym_schur2`). The cyclic-by-row version visits all the pairs in a fixed order
in each sweep (Golub and Van Loan, Matrix Computations, Sec. 8.4). The product of the rotations
gives the eigenvectors, and the diagonal of the result the eigenvalues. Jacobi rotations are also
the building block of joint diagonalization algorithms such as JADE.

What to look for: the off-diagonal norm $\|\mathrm{off}(P)\|_F$ (the Frobenius norm of the
off-diagonal part) after each rotation, on a logarithmic scale, with the ends of the sweeps marked:
it falls slowly in the first sweep and then quadratically (the number of correct digits roughly
doubles per sweep) down to the rounding floor; the classical algorithm (largest entry first,
example_jacobi_diagonalization_02) on the same matrix gets there in fewer rotations (18 against 22),
at the cost of a search for the largest entry before each rotation. The matrix
images show the off-diagonal entries vanish sweep after sweep; after four sweeps, the diagonal of
$P$ matches the eigenvalues of $A$.

Ref: Golub and Van Loan, Matrix computations, JHU Press, 1996, Sec 8.4. Python twin of
matlab/examples/generic/example_jacobi_diagonalization_01.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _householder / _jacobi helpers
from _jacobi import A, rotation, sym_schur2

# %% [markdown]
# ## Cyclic-by-row sweeps
# A 4 x 4 symmetric matrix A, four sweeps of 6 rotations (the pairs (1,2), (1,3), ..., (3,4)). The
# off-diagonal energy (the sum of the squared off-diagonal entries) is recorded after each rotation (e)
# and the matrix after each sweep.
# %%
N, ITR = 4, 4
P = A.copy()
U = np.eye(N)
e = np.zeros(ITR * N * (N - 1) // 2)  # off-diagonal energy after each rotation
r = 0
P_sweeps = [A.copy()]
for k in range(ITR):
    for i in range(N - 1):
        for j in range(i + 1, N):
            Uk = rotation(N, i, j, *sym_schur2(P[i, i], P[j, j], P[i, j]))
            P = Uk.T @ P @ Uk
            e[r] = np.sum((P - np.diag(np.diag(P))) ** 2)
            r += 1
            U = U @ Uk
    P_sweeps.append(P.copy())
off_cyclic = np.sqrt(e)  # off-diagonal Frobenius norm after each rotation
print("P =\n", P, "\nU =\n", U, "\neig(A) =", np.linalg.eigvalsh(A))
print("sorted diagonal of P - eig(A):", np.sort(np.diag(P)) - np.linalg.eigvalsh(A))

# %% [markdown]
# ## The classical algorithm on the same matrix, for comparison
# %%
P_c = A.copy()
off_classical = []
for k in range(len(off_cyclic)):
    B = np.triu(np.abs(P_c), 1)
    j, i = divmod(int(np.argmax(B.T == B.max())), N)  # MATLAB find (column-major): first match
    Uk = rotation(N, i, j, *sym_schur2(P_c[i, i], P_c[j, j], P_c[i, j]))
    P_c = Uk.T @ P_c @ Uk
    off_classical.append(np.linalg.norm(P_c - np.diag(np.diag(P_c))))

# %% [markdown]
# ## Convergence
# What to look for: the cyclic sweeps (dots; the dashed lines mark the end of each sweep) and the
# classical algorithm (squares) both reach the rounding floor, of the order of machine precision times
# $\|A\|_F$ (dotted): the classical algorithm after 18 rotations, the cyclic one after 22, early in its
# fourth sweep. Within a sweep the norm hardly changes when a rotation zeroes an entry that was already
# small; the last entry rotated in a sweep (pair (3,4)) is then the smallest one (next figure).
# %%
rot = np.arange(1, len(off_cyclic) + 1)
n_pairs = N * (N - 1) // 2
plt.figure(figsize=(10.5, 5.5))
plt.semilogy(rot, off_cyclic, "o-", color="C0", label="cyclic-by-row")
plt.semilogy(rot, off_classical, "s-", color="C1", ms=5, label="classical (largest entry first)")
for k in range(1, ITR + 1):
    plt.axvline(k * n_pairs + 0.5, color="0.5", ls="--", lw=1)
    plt.text(k * n_pairs - n_pairs / 2 + 0.5, 3e2, f"sweep {k}", ha="center", fontsize=9, color="0.3")
plt.axhline(np.finfo(float).eps * np.linalg.norm(A), color="k", ls=":", label=r"eps $\|A\|_F$")
plt.ylim(1e-17, 1e3)
plt.xlabel("rotation")
plt.ylabel(r"$\|\mathrm{off}(P)\|_F$")
plt.title("Quadratic convergence of the Jacobi sweeps, down to the rounding floor", fontsize=11)
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
plt.grid(True, which="both")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The matrix after each sweep
# $\log_{10}|P_{ij}|$ for A and after each cyclic sweep (shared colour scale; entries below
# $10^{-16}$ are clipped).
#
# What to look for: the diagonal keeps the energy (it converges to the eigenvalues of A, in no
# particular order) while the off-diagonal entries fall by orders of magnitude at each sweep.
# %%
fig, ax = plt.subplots(1, ITR + 1, figsize=(14, 3.4), layout="constrained")
for k, Pk in enumerate(P_sweeps):
    im = ax[k].imshow(np.log10(np.maximum(np.abs(Pk), 1e-16)), vmin=-16, vmax=2, cmap="viridis")
    ax[k].set_title("A" if k == 0 else f"after sweep {k}", fontsize=10)
    ax[k].set_xticks(range(N), [str(v) for v in range(1, N + 1)])
    ax[k].set_yticks(range(N), [str(v) for v in range(1, N + 1)])
fig.colorbar(im, ax=ax, label=r"$\log_{10}|P_{ij}|$")
fig.suptitle("The off-diagonal entries vanish sweep after sweep")
plt.show()
