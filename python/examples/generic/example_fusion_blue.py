"""Fusion of several methods' estimates of one quantity by the best linear unbiased estimator (BLUE).

Three methods estimate the same quantity (e.g. the QRS onset of a beat, in ms) with different
biases, spreads and correlated errors. fusion_blue_fit calibrates their fusion from training errors
(robust biases, SDs and error covariance), fusion_blue combines new estimates with the BLUE weights
(with an optional outlier gate), and fusion_blue_load writes, reads and checks the calibration as a
JSON file.

When several methods measure the same quantity, their estimates can be combined: after removing
the bias of each method, the weighted mean with the weights w = C^-1 1 / (1' C^-1 1) (C the
covariance of the errors of the methods) has the smallest variance of all unbiased linear
combinations (Aitken, 1936). Correlated methods (here a and b, which share part of their error)
bring less independent information than their SDs suggest, and the BLUE weights account for it. A
method that has no estimate for a record (NaN) is left out of the fusion of that record, and an
outlier gate can leave out a method far from the others.

What to look for: the robust biases of the calibration (close to the simulated ones) and its robust
SDs (median absolute deviations scaled for Gaussian errors: for these sums of uniform errors, a
little above the SDs of the simulated total errors, 4.5, 5 and 6 ms); the correlated training errors
of a and b; the weights of each observation (summing to 1), the outlying value of method c left out
by the gate; and the fused RMS error below that of every single method and of the fusions that
ignore the correlation (equal weights, inverse-variance weights: the latter does worse than equal
weights here). Try other correlations or a
smaller training set.

Python twin of matlab/examples/generic/example_fusion_blue.m.
"""
import json
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import rand
from oset.generic.random import rng
from oset.generic.statistics import fusion_blue, fusion_blue_fit, fusion_blue_load

# %% [markdown]
# ## Training errors
# The errors (ms) of three methods on 300 training records are simulated: a and b share a common
# error of SD 4 ms, and each method has its own bias (2, -4 and 1 ms) and its own error (SD 2, 3 and
# 6 ms). The random numbers are uniform (rand after rng(0), the same in MATLAB and Python), scaled to
# the given SDs. Method b has no estimate (NaN) for records 1, 10, 19, ... (every 9th record), and the
# first record of c is an outlier of 150 ms.
# %%
rng(0)


def unif(n, sd):
    """n uniform errors of zero mean and SD sd."""
    return sd * np.sqrt(12) * (np.ravel(rand(n, 1)) - 0.5)


n = 300  # training records
common = unif(n, 4)  # ms: the error shared by a and b
errors = np.column_stack([2 + common + unif(n, 2), -4 + common + unif(n, 3), 1 + unif(n, 6)])  # ms, records x methods
errors[::9, 1] = np.nan  # b has no estimate for records 1, 10, 19, ...
errors[0, 2] = 150.0  # ms: an outlier
cal = fusion_blue_fit(errors, ["a", "b", "c"], quantity="qrs_onset", units="ms", reference="simulated truth")
print(f"mode {cal['mode']} | records per method {' '.join(str(int(v)) for v in cal['n_records'])} "
      f"| covariance records {cal['n_covariance']}")
print("bias (ms)", " ".join(f"{v:.2f}" for v in cal["bias"]))
print("SD (ms)  ", " ".join(f"{v:.2f}" for v in cal["sd"]))

# %% [markdown]
# ## The training errors of the methods
# What to look for: the training errors of a against b (left) lie along a diagonal: they share the
# common error, so a large error of a usually comes with a large error of b (correlation printed in
# the title). The errors of a and c (right) are uncorrelated. The outlier of c (150 ms) and the
# records where b has no estimate are left out of these plots.
# %%
ok = ~np.isnan(errors[:, 1]) & (np.abs(errors[:, 2]) < 100)  # complete records without the outlier
fig, ax = plt.subplots(1, 2, figsize=(12, 5.8), layout="constrained")
for a_, j, col in ((ax[0], 1, "C1"), (ax[1], 2, "C2")):
    r_ = np.corrcoef(errors[ok, 0], errors[ok, j])[0, 1]
    a_.plot(errors[ok, 0], errors[ok, j], "o", ms=3, color=col, alpha=0.7)
    a_.set_xlabel("error of method a (ms)")
    a_.set_ylabel(f"error of method {'abc'[j]} (ms)")
    a_.set_title(f"a and {'abc'[j]}: correlation {r_:.2f}", fontsize=10)
    a_.set_aspect("equal", adjustable="datalim")
    a_.grid(True)
fig.suptitle("Training errors: a and b share an error, c is independent")
plt.show()

# %% [markdown]
# ## Fusing new estimates
# Three observations of a quantity of true value 100 ms: in the second, c has no estimate (NaN); in
# the third, c is an outlier (60 ms off). fusion_blue removes the biases and weights the methods; with
# gate = 40 ms, a method farther than 40 ms from the median of the bias-corrected estimates is left
# out.
# %%
truth = 100.0  # ms
x = truth + np.array([[2.0, -4.0, 1.0], [3.5, -6.0, np.nan], [2.0, -4.0, 60.0]])  # ms
gate = 40.0  # ms: far beyond the spread of the methods (SDs of a few ms)
est, w, info = fusion_blue(x, cal)
est_g, w_g, info_g = fusion_blue(x, cal, gate=gate)
for k in range(3):
    print(f"observation {k + 1}: {est[k]:.2f} ms (weights {' '.join(f'{v:.3f}' for v in w[k])}), "
          f"with the gate {est_g[k]:.2f} ms (weights {' '.join(f'{v:.3f}' for v in w_g[k])})")
print("fused SD (ms)", " ".join(f"{v:.2f}" for v in np.sqrt(info["variance"])))
print("gated out in the last observation (1: gated):", " ".join(str(int(v)) for v in info_g["gated"][-1]))

# %% [markdown]
# ## Error of the fusion on test records
# 2000 test records are simulated as the training ones (without missing values and outliers). The
# RMS error of the fused estimate is compared with that of each bias-corrected method, and the figure
# shows the distributions of their errors (1 ms bins).
# %%
m = 2000  # test records
c2 = unif(m, 4)
test = truth + np.column_stack([2 + c2 + unif(m, 2), -4 + c2 + unif(m, 3), 1 + unif(m, 6)])
fused, _, _ = fusion_blue(test, cal, gate=gate)
corrected = test - np.asarray(cal["bias"])
for name, col in zip("abc", corrected.T):
    print(f"method {name}: RMS error {np.sqrt(np.mean((col - truth) ** 2)):.2f} ms")
print(f"fused   : RMS error {np.sqrt(np.mean((np.ravel(fused) - truth) ** 2)):.2f} ms")
edges = np.arange(-20, 21, 1.0)  # ms: 1 ms bins
plt.figure(figsize=(12, 5))
for name, col in zip("abc", corrected.T):
    plt.hist(col - truth, bins=edges, histtype="step", lw=1.2, label=f"method {name} (bias-corrected)")
plt.hist(np.ravel(fused) - truth, bins=edges, color="k", alpha=0.3, label="BLUE fusion")
plt.grid(True); plt.xlabel("error (ms)"); plt.ylabel("number of test records"); plt.legend(loc="upper right")
plt.title("Test errors: the BLUE fusion has the narrowest distribution")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## BLUE weights against weights that ignore the correlation
# Two simpler fusions of the bias-corrected methods: equal weights (1/3 each) and inverse-variance
# weights ($w_i \propto 1/\sigma_i^2$, the BLUE of uncorrelated methods), against the BLUE weights of
# the calibration (those of an observation with all three methods).
#
# What to look for: left, the BLUE gives c (the independent method) more weight than its SD alone
# suggests and takes it from b, which adds little to a since their errors are shared; right, the test
# RMS errors. The BLUE is the lowest; the inverse-variance weights, which ignore the correlation, put
# 78 % of the weight on the correlated pair and do worse here than equal weights. All three fusions
# beat every single method; the gain of the BLUE over equal weights is small with these three
# methods (their SDs are similar), and grows with the spread of their SDs and correlations.
# %%
sd_cal = np.asarray(cal["sd"])
w_blue = np.ravel(w[0])  # the first observation has all three methods
w_inv = (1 / sd_cal ** 2) / np.sum(1 / sd_cal ** 2)
w_eq = np.full(3, 1 / 3)
rms = {f"method {nm}": np.sqrt(np.mean((col - truth) ** 2)) for nm, col in zip("abc", corrected.T)}
for lbl, wv in (("equal weights", w_eq), ("inverse variance", w_inv), ("BLUE", w_blue)):
    rms[lbl] = np.sqrt(np.mean((corrected @ wv - truth) ** 2))
    print(f"{lbl:16s} weights {' '.join(f'{v:.3f}' for v in wv)}: test RMS error {rms[lbl]:.2f} ms")
fig, ax = plt.subplots(1, 2, figsize=(14, 5), width_ratios=[1, 1.3], layout="constrained")
xb = np.arange(3)
for k, (lbl, wv, col) in enumerate((("equal weights", w_eq, "0.6"), ("inverse variance", w_inv, "C0"),
                                    ("BLUE", w_blue, "k"))):
    ax[0].bar(xb + (k - 1) * 0.27, wv, 0.27, color=col, label=lbl)
ax[0].set_xticks(xb, ["a", "b", "c"])
ax[0].set_xlabel("method")
ax[0].set_ylabel("weight")
ax[0].set_title("Weights: the BLUE moves weight from b (correlated with a) to c", fontsize=10)
ax[0].legend(loc="upper right", fontsize=8)
ax[0].grid(True, axis="y")
names_rms = list(rms)
cols = ["C0", "C1", "C2", "0.6", "C0", "k"]
ax[1].bar(range(len(names_rms)), [rms[k_] for k_ in names_rms], color=cols)
for i_, k_ in enumerate(names_rms):
    ax[1].text(i_, rms[k_] + 0.05, f"{rms[k_]:.2f}", ha="center", fontsize=9)
ax[1].set_xticks(range(len(names_rms)), names_rms, rotation=20)
ax[1].set_ylabel("test RMS error (ms)")
ax[1].set_title("Test RMS errors: the BLUE fusion is the most accurate", fontsize=10)
ax[1].grid(True, axis="y")
plt.show()

# %% [markdown]
# ## Saving and reading the calibration
# The calibration holds aggregate values only and is saved as plain JSON (jsonencode in MATLAB, json.dumps in Python); fusion_blue_load
# reads it back and checks it strictly against the schema, and refuses a calibration that does not
# follow it (here a wrong schema version).
# %%
with tempfile.TemporaryDirectory() as folder:
    file = Path(folder) / "calibration.json"
    file.write_text(json.dumps(cal, allow_nan=False))
    back = fusion_blue_load(file)
print(f"round trip equal: {int(back == cal)}")
broken = dict(back, schema_version=2)
try:
    fusion_blue_load(broken)
except ValueError:
    print("refused: a calibration of schema version 2")
