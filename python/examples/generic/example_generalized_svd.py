"""Generalized SVD with row and column metrics: A = U S V' with U'XU = I and V'YV = I.

The generalized singular value decomposition (GSVD) of a matrix $A$ with a row metric $X$ and a
column metric $Y$ (positive definite matrices) is $A = U S V^T$ with $U^T X U = I$ and
$V^T Y V = I$, instead of the orthonormality of the ordinary SVD. It is used, for example, in
correspondence analysis and in constrained subspace methods. This example computes the GSVD of a
random 3 x 5 matrix and checks the reconstruction and the two constraints.

What to look for: the reconstruction error is at machine precision, and the constraint matrices are
identity matrices.

Python twin of matlab/examples/generic/example_generalized_svd.m.
"""
import numpy as np

from oset._compat import randn
from oset.generic.linear_algebra import generalized_svd

# %% [markdown]
# ## Random matrix and metrics
# %%
m, n = 3, 5                     # row and column dimensions
A = randn(m, n)                 # the matrix used in SVD
x = randn(m, m)
X = x @ x.T                     # the PD row-wise constraint matrix
y = randn(n, n)
Y = y @ y.T                     # the PD column-wise constraint matrix
print("eig(X) =", np.linalg.eigvalsh(X), "\neig(Y) =", np.linalg.eigvalsh(Y))

# %% [markdown]
# ## GSVD and checks
# %%
U, S, V = generalized_svd(A, X, Y)
print("S =\n", S)
print("reconstruction error =\n", A - U @ S @ V.T)
print("row constraint U'XU =\n", U.T @ X @ U)
print("column constraint V'YV =\n", V.T @ Y @ V)
