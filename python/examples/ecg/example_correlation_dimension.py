r"""Correlation integral C(r) and its log-log slope of a 15-lead ECG segment and of white noise.

The correlation dimension is a measure of the complexity of a dynamical system, computed from the
points of its trajectory in a state (phase) space [1]. The correlation integral $C(r)$ is the
probability that two points of the trajectory are at a distance less than $r$; it is estimated by the
fraction of the pairs of points closer than $r$. On a plot of $\log C(r)$ versus $\log r$, three
regions appear [1]: a null region, where no two points are closer than $r$; a saturation region,
where $C(r)$ no longer grows with $r$; and a scaling region between them, whose slope is the
correlation dimension.

With a single time series, the state space is usually reconstructed from delayed copies of the
signal (Takens' method of delays) [1]. Here, instead, each sample of the 15 leads of an ECG is used
directly as a point in 15 dimensions, and the result is compared with 15 channels of independent
Gaussian white noise of the same size.

What to look for: the white noise has a null region (in this run, no pair of points is closer than
0.5 mV, where $C(r) = 0$) and, at the smallest distances with enough pairs ($r$ about 0.8 to 1.1 mV),
local slopes of about 12 to 14; the slope then decreases towards the saturation region. The finite
local slopes of the ECG are all below 1.4 on the whole grid of distances. The grid (steps of 0.1 mV)
is coarse for the ECG: 14.5% of its pairs are already closer than the second grid point (0.1 mV),
so its null region and its smallest distances are not resolved, and this example does not give a
correlation dimension of the ECG. The first slopes of the noise, just above its null region, come
from one or a few pairs (one pair gives $C(r) = 2/(N(N-1))$) and change with the noise realization.

The comparison is meant to suggest that the ECG behaves as a lower-dimensional signal than white
noise: its local slopes stay far below those of the noise. This reading is tentative: a correlation
dimension estimate is subjective, as it depends on the choice of the distances $r$ (grid and range)
and of the scaling region read on the plot, and on the scale of the noise compared with the ECG.

The noise standard deviation `noise_std` (0.41 mV, from the legacy script) was tuned for this
record: with it, the largest absolute values of the ECG and of the noise are both about 1.6 to
1.7 mV in this run (the ECG leads have standard deviations of 0.05 to 0.23 mV). It is a parameter
set in the Data section, to be changed to see how the comparison depends on the noise scale.

Reference:
[1] S. Naghsh, M. Ataei, M. Yazdchi, M. Hashemi, "Chaos-based analysis of heart rate variability
time series in obstructive sleep apnea subjects," Journal of Medical Signals and Sensors,
10(1):53-59, 2020, doi:10.4103/jmss.JMSS_23_19 (section "Correlation dimension").

Python twin of matlab/examples/ecg/example_correlation_dimension.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import pdist

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import colon, randn
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data
# The first two seconds (2000 samples at fs = 1000 Hz) of the 15 leads (the 12 standard leads and the
# 3 Frank leads, in mV) of sample record ecg_0007 (PTB Diagnostic ECG Database). The baseline, estimated
# by a zero-phase lowpass filter (`lp_filter_zero_phase`) with a -3 dB cut-off at 1.5 Hz, is
# subtracted, and the same filter with a -3 dB cut-off at 150 Hz is then applied (both on the whole
# record, before the two seconds are taken). The white noise has the same size (15 x 2000) and a
# standard deviation of `noise_std` mV (0.41 mV, tuned for this record; change it to see its effect).
# %%
noise_std = 0.41  # standard deviation of the white noise (mV), tuned for this record
rec = load_sample("ecg_0007")
fs = rec["fs"]
data = rec["data"]
data = data - lp_filter_zero_phase(data, 1.5 / fs)
data = lp_filter_zero_phase(data, 150 / fs)
ecg = data[:, :int(2 * fs)]
noise = noise_std * randn(*ecg.shape)

# %% [markdown]
# ## Correlation integrals
# The Euclidean distances between all the $N(N-1)/2$ pairs of the $N$ samples (points in 15 dimensions)
# are computed once; $C(r)$ is the fraction of these distances smaller than $r$, on a grid of $r$ from
# 0.0001 mV to twice the largest absolute value of the signal, in steps of 0.1 mV.
# %%
results = []
for x in (ecg, noise):
    N = x.shape[1]
    D = np.sort(pdist(x.T))  # the distances of all pairs of samples
    r = colon(0.0001, 0.1, 2 * np.abs(x).max())
    C = np.searchsorted(D, r, side="left") * 2 / N / (N - 1)  # the fraction of distances < r
    results.append((r, C))

# %% [markdown]
# ## Results
# What to look for: both correlation integrals on the same axes (left), $\log C(r)$ versus $\log r$ with $r$ in
# mV, and their local slopes $\Delta \log C(r) / \Delta \log r$ between successive grid points (right). The
# grid points where $C(r) = 0$ ($\log C(r) = -\infty$) are not drawn. The three regions are marked for the noise:
# the null region (shaded, below its smallest pairwise distance), the scaling region, and the saturation region
# (shaded, from where its $C(r)$ reaches 0.99). The ECG curve starts at the second grid point
# (0.1 mV) and is already in its slow, saturating part.
# %%
C_ecg, C_noise = results[0][1], results[1][1]
D_noise = pdist(noise.T)
d_min = D_noise.min()  # mV: the smallest distance of the noise (end of its null region)
d_sat = results[1][0][np.argmax(C_noise >= 0.99)]  # mV: where C(r) of the noise reaches 0.99 (saturation)

fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for (r, C), name, col in zip(results, ("ECG (15 leads)", "white noise (15 channels)"), ("C0", "C3")):
    with np.errstate(divide="ignore", invalid="ignore"):  # log(0) in the null region
        ax[0].plot(np.log(r), np.log(C), "o-", color=col, ms=4, label=name)
        slope = np.diff(np.log(C)) / np.diff(np.log(r))
    ax[1].plot(r[:-1], slope, "o-", color=col, ms=4, label=name)
for a, xmin, xmax, yt in ((ax[0], np.log(d_min), np.log(d_sat), 0.45), (ax[1], d_min, d_sat, 0.95)):
    lo, hi = a.get_xlim()
    a.axvspan(lo, xmin, color="0.85", lw=0)
    a.axvspan(xmax, hi, color="0.85", lw=0)
    a.set_xlim(lo, hi)
    a.text(xmin, yt, "null | scaling", transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=8,
           bbox={"fc": "w", "ec": "none", "alpha": 0.8})
    a.text(xmax, yt, "scaling | saturation", transform=a.get_xaxis_transform(), ha="center", va="top",
           fontsize=8, bbox={"fc": "w", "ec": "none", "alpha": 0.8})
    a.grid(True, alpha=0.4)
    a.legend(loc="center right", fontsize=8)
ax[0].set_xlabel("log(r), r in mV")
ax[0].set_ylabel("log C(r)")
ax[0].set_title("Correlation integrals: the noise rises steeply, the ECG is nearly flat")
ax[1].set_xlabel("r (mV)")
ax[1].set_ylabel("local slope d log C(r) / d log r")
ax[1].set_title("Local slopes: about 12 to 14 for the noise, below 1.4 for the ECG")
plt.tight_layout()
plt.show()

# %% [markdown]
# Caption: the noise climbs steeply right after its null region (slopes of about 12 to 14, close to its 15
# dimensions) and then bends into saturation; the ECG stays flat with slopes below 1.4 over the same distances.
#
# ## Things to try
# A finer grid of $r$, or a logarithmic one (the legacy script has a commented-out logarithmic grid),
# to resolve the small distances of the ECG; a longer or shorter segment than two seconds (the number
# of pairs, and the computation, grow with the square of the number of samples).
