r"""Householder's 1958 reflection nulling all but one entry of a matrix column.

A Householder reflection $H = I - 2 u u^T$ (with $\|u\| = 1$) reflects vectors about the hyperplane
orthogonal to $u$. With a suitable $u$, it maps a given vector $a$ onto a multiple of a unit vector
$v$, so that all but one entry of $a$ become zero. Householder (1958) used successive reflections to
triangularize matrices; this is the basis of the QR decomposition.

This example builds the reflection that maps column 2 of a 4 x 4 matrix onto the second unit
vector, and applies it to the matrix.

What to look for: $\det H = -1$ (a reflection), and column 2 of $B = H^T A$ has a single nonzero
entry.

Ref: Householder, A. S. "Unitary triangularization of a nonsymmetric matrix." Journal of the ACM
5.4 (1958): 339-342. Python twin of matlab/examples/generic/example_householder_triangularization_01.m.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _householder / _jacobi helpers
from _householder import A, householder

# %% [markdown]
# ## The reflection of one column
# %%
col = 1  # MATLAB column 2
H = householder(A[:, col], np.eye(4)[:, col])
d = np.linalg.det(H)
B = H.T @ A
print("d =", d, "\nA =\n", A, "\nB = H'A =\n", B)
