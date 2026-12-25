"""Time-warping matrices: a fixed-length mapping and a knot-preserving warping of a random walk.

Time warping stretches or compresses a signal in time, for example to align beats of different
lengths. `warping_transform` returns a linear warping matrix $M$ (output length x input length), so
that the warped signal is $y = M x$:

* given an input and an output length, it maps the whole interval (example 1);
* given input and output knots, it maps each knot onto the corresponding output knot and
  interpolates in between (example 2), so that chosen points (e.g. the R-peaks) stay aligned.

What to look for: the warped random walk keeps its shape between the knots and passes through the
knot values at the mapped positions (the printed values at the knots are equal).

Python twin of matlab/examples/generic/example_warping_transform.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn
from oset.generic.resampling import warping_transform

# %% [markdown]
# ## Example 1: fixed-length mapping
# A 57 x 50 matrix that maps a 50-sample signal onto 57 samples (quadratic interpolation).
# %%
M1 = warping_transform(50, 57, 2)          # fixed-length mapping, quadratic interpolation
print("size of M1:", M1.shape)

# %% [markdown]
# ## Example 2: knot-preserving warping of a random walk
# The knots at samples 1, 500 and 1000 of the input are mapped onto samples 1, 1100 and 2000 of the
# output: the first half of the walk is stretched by 2.2 and the second half by 1.8. The input and
# the warped walk are plotted against their own sample indexes, with the knots.
# %%
in_knots = np.array([0, 499, 999])         # 0-based knot indexes (MATLAB [1, 500, 1000])
out_knots = np.array([0, 1099, 1999])
M = warping_transform(in_knots, out_knots, 2)
input_vector = np.cumsum(randn(1000, 1).ravel())
warped_vector = M @ input_vector
print("input at the knots: ", input_vector[in_knots], "\nwarped at the knots:", warped_vector[out_knots])

fig, ax = plt.subplots(2, 1)
ax[0].plot(input_vector, label="input")
ax[0].plot(in_knots, input_vector[in_knots], "kx", markersize=18, label="knots")
ax[1].plot(warped_vector, "C1", label="warped")
ax[1].plot(out_knots, warped_vector[out_knots], "kx", markersize=18, label="mapped knots")
ax[1].set_xlabel("Sample")
for a in ax:
    a.grid(True)
    a.legend()
    a.set_ylabel("Amplitude")
plt.show()
