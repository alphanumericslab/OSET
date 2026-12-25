"""Subspace mapping (scaling + rotation) between random subspaces: single-shot vs iterative.

`subspace_mapping` finds the scaling and rotation that best map one set of vectors (a subspace) onto
another. This Monte Carlo experiment compares the single-shot solution with the iterative one on
1000 pairs of random subspaces (32-dimensional data, 3-dimensional subspaces) and reports the mapping
errors.

What to look for: the error distributions of the two methods and their means; the iterative method
gives equal or smaller errors in every trial (the printed minimum of e1 - e2 is not negative), at a
higher computational cost. The errors stay large because independent random subspaces cannot be
mapped closely onto each other by a scaling and a rotation.

Python counterpart of matlab/examples/generic/example_subspace_mapping.m.
"""
import time

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn
from oset.generic.linear_algebra import subspace_mapping

# %% [markdown]
# ## Monte Carlo comparison
# %%
ITR, K, dim1, dim2 = 10, 1000, 32, 3
e1, e2 = np.zeros(K), np.zeros(K)
tic = time.time()
for k in range(K):
    A = randn(dim1, dim2)
    B = randn(dim1, dim2)
    e1[k] = subspace_mapping(A, B, 1, "rotate")[2]
    e2[k] = subspace_mapping(A, B, ITR, "rotate")[2]
print(f"Elapsed time is {time.time() - tic:.2f} seconds.")

# %% [markdown]
# ## Results
# %%
fig, ax = plt.subplots(2, 1)
ax[0].plot(e1, "bx", markersize=10, label="Single-shot")
ax[0].plot(e2, "ro", markersize=10, label=f"{ITR}-iteration", fillstyle="none")
ax[0].legend()
ax[0].set_ylabel("Frobenius Error")
ax[0].set_title("Subspace Mapping Convergence")
ax[1].plot(e1 - e2, "ko", markersize=8, fillstyle="none")
ax[1].set_ylabel("Delta Error (Single - Iterative)")
for axx in ax:
    axx.grid(True)
    axx.set_xlabel("Monte Carlo trial")
print("e1_mean =", e1.mean(), "\ne2_mean =", e2.mean(), "\nmin(e1 - e2) =", (e1 - e2).min())
plt.show()
