r"""Second-order blind identification (SOBI): separation by several time lags, compared with the single lag of
AMUSE, on Gaussian sources and on a fetal ECG recording.

Second-order methods separate mutually uncorrelated sources from their autocorrelations: after whitening, the
covariance of the data at a lag $\tau$ is diagonal in the source coordinates. `amuse` diagonalizes the covariance
at one lag, which fails when two sources have the same autocorrelation at that lag. `sobi` (Belouchrani et al.,
1997) jointly diagonalizes the covariances at several lags by Jacobi rotations, so that the sources only need to
differ at one of the lags. Neither method uses higher-order statistics: Gaussian sources are separable.

The example has two parts:

* two Gaussian sources with the same autocorrelation (0.5) at lag 1 and different ones at lag 2, mixed on two
  channels: the global matrix $G = W A$ (separating matrix times true mixing matrix) of each method shows
  whether each output holds one source;
* the eight channels of a maternal abdominal recording (DaISy): the SOBI components, ranked from the slowest.

What to look for: $|G|$ has one large entry per row for SOBI and mixed rows for AMUSE; in the recording, SOBI
gathers the fetal ECG in components of its own, apart from the maternal ECG.

Reference: A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and E. Moulines (1997), A blind source separation
technique using second-order statistics, IEEE Transactions on Signal Processing, 45(2), 434-444,
doi:10.1109/78.554307.

Python twin of matlab/examples/bss/example_sobi.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import randn
from oset.bss import amuse, sobi
from oset.plot import plot_multichannel_data

# %% [markdown]
# ## Two Gaussian sources that one lag cannot tell apart
# An AR(1) process $s_1(n) = 0.5\,s_1(n-1) + e_1(n)$ and an MA(1) process $s_2(n) = e_2(n) + e_2(n-1)$ have the same
# normalized autocorrelation at lag 1 (0.5); at lag 2 they differ (0.25 and 0). They are mixed by
# $A = [1, 0.6; -0.4, 1]$ (unitless amplitudes, 100000 samples).
# %%
N = 100000
e = randn(2, N + 1)
s = np.vstack([lfilter([1], [1, -0.5], e[0])[1:], e[1, 1:] + e[1, :-1]])
A = np.array([[1.0, 0.6], [-0.4, 1.0]])
x = A @ s
x = x - x.mean(axis=1, keepdims=True)
r1 = [np.mean(c[1:] * c[:-1]) / np.mean(c ** 2) for c in s]
r2 = [np.mean(c[2:] * c[:-2]) / np.mean(c ** 2) for c in s]
print(f"autocorrelation at lag 1: {r1[0]:.3f} and {r1[1]:.3f}; at lag 2: {r2[0]:.3f} and {r2[1]:.3f}")

# %% [markdown]
# ## AMUSE at lag 1 and SOBI with 5 lags
# The interference-to-signal ratio (ISR) of an output is the power of the other source in it, relative to that of
# its own source, read from the rows of $G$; the worst output is reported, in dB.
# %%
W_amuse = amuse(x, 1)[1]
W_sobi = sobi(x, 5)[1]
G_amuse = np.abs(W_amuse @ A)
G_sobi = np.abs(W_sobi @ A)


def isr_db(G):
    G2 = np.sort(G ** 2, axis=1)
    return 10 * np.log10(np.max(G2[:, :-1].sum(axis=1) / G2[:, -1]))


print(f"worst interference-to-signal ratio: AMUSE {isr_db(G_amuse):.1f} dB, SOBI {isr_db(G_sobi):.1f} dB")

# %% [markdown]
# ## The global matrices
# $|G| = |W A|$ of the two methods as gray-level images (unitless; white is 0, black is the largest entry), with
# the values written in the cells. Rows: outputs; columns: true sources. What to look for: each SOBI row has one
# dark cell and one near zero (one source per output); the AMUSE rows have two cells of comparable size (each
# output is still a mixture).
# %%
fig, ax = plt.subplots(1, 2, figsize=(8, 3.8), layout="constrained")
for a, G, title in zip(ax, (G_amuse, G_sobi), ("AMUSE, lag 1", "SOBI, lags 1 to 5")):
    im = a.imshow(G, cmap="gray_r", vmin=0, vmax=max(G_amuse.max(), G_sobi.max()))
    for (i, j), v in np.ndenumerate(G):
        a.text(j, i, f"{v:.2f}", ha="center", va="center", color="tab:red", fontsize=12)
    a.set_xticks([0, 1], ["source 1", "source 2"])
    a.set_yticks([0, 1], ["output 1", "output 2"])
    a.set_title(title)
fig.colorbar(im, ax=ax, shrink=0.8, label="|G| (unitless)")
fig.suptitle("Global matrix: SOBI isolates the sources, AMUSE does not")

# %% [markdown]
# ## SOBI of a fetal ECG recording
# The sample record fetal_ecg_0001 (DaISy: 8 channels, 10 s at 250 Hz; 5 abdominal and 3 thoracic leads, units not
# documented) holds the maternal ECG, the weaker and faster fetal ECG, and noise. SOBI with 20 lags (80 ms): the
# components are ranked by decreasing mean autocorrelation, the slowest first.
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
y, W, A_hat = sobi(data, 20)
lag_mean = [np.mean([np.mean(c[k:] * c[:-k]) for k in range(1, 21)]) for c in y]
print("mean autocorrelation of the components over the 20 lags:", ", ".join(f"{v:.2f}" for v in lag_mean))

# %% [markdown]
# ## The recording and its SOBI components
# Two figures of eight stacked panels: the channels (units of the record) and the SOBI components (unit variance,
# unitless), against time in s. What to look for: in the abdominal channels (1 to 5) the fetal beats are barely
# visible under the maternal ECG. Among the components, the first is the slow baseline; the maternal QRS
# complexes (about 1.4 per second) are in components 5 and 8, and the fetal ones (about 2.3 per second, the
# faster and narrower beats) stand alone in component 6.
# %%
plot_multichannel_data(data, 8, "b", fs, "Channels of fetal_ecg_0001")
plot_multichannel_data(y, 8, "r", fs, "SOBI components (20 lags), slowest first")
plt.show()
