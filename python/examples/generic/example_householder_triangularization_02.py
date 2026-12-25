"""Householder reflections nulling the off-diagonal entries of a matrix column or row.

Householder reflections (see `example_householder_triangularization_01`) can null all the entries of a
column but one (when applied from the left, $H^T A$) or all the entries of a row but one (when
applied from the right, $A H$). This example does both for a 4 x 4 matrix.

What to look for: column 2 of $B$ and row 3 of $C$ have a single nonzero entry; both reflections
have a determinant of $-1$.

Ref: Householder, A. S. "Unitary triangularization of a nonsymmetric matrix." Journal of the ACM
5.4 (1958): 339-342. Python twin of matlab/examples/generic/example_householder_triangularization_02.m.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _householder / _jacobi helpers
from _householder import A, householder

# %% [markdown]
# ## Nulling a column and a row
# %%
col, row = 1, 2  # MATLAB column 2 and row 3
I4 = np.eye(4)
H = householder(A[:, col], I4[:, col])  # null a column
det_col = np.linalg.det(H)
B = H.T @ A
H = householder(A[row, :], I4[row, :])  # null a row
det_row = np.linalg.det(H)
C = A @ H
print("det_col =", det_col, "\nB =\n", B, "\ndet_row =", det_row, "\nC =\n", C)
