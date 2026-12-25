"""Matrix triangularization by successive Householder reflections (upper by columns, lower by rows).

Applying Householder reflections successively to the columns of a matrix makes it upper
triangular (the QR decomposition: $A = Q R$ with $Q$ the product of the reflections); applying them
to the rows makes it lower triangular. This example triangularizes a 4 x 4 matrix both ways.

What to look for: $B$ is upper triangular and $C$ is lower triangular (up to round-off errors).

Ref: Householder, A. S. "Unitary triangularization of a nonsymmetric matrix." Journal of the ACM
5.4 (1958): 339-342. Python twin of matlab/examples/generic/example_householder_triangularization_03.m.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _householder / _jacobi helpers
from _householder import A, householder

# %% [markdown]
# ## Upper and lower triangularization
# %%
N = 4
I4 = np.eye(N)
B = A.copy()
for col in range(N):  # column-wise (upper-triangular)
    a = B[:, col].copy()
    a[:col] = 0  # leave the previous rows untouched
    B = householder(a, I4[:, col]).T @ B
print(f"B =\n{B}")
C = A.copy()
for row in range(N):  # row-wise (lower-triangular)
    a = C[row, :].copy()
    a[:row] = 0  # leave the previous columns untouched
    C = C @ householder(a, I4[row, :])
print(f"C =\n{C}")
