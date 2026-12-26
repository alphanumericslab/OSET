r"""Matching the components of two source separation runs by waveform similarity: autocorrelation, spectrum and
event covariance similarities, and the mutual importance of the component pairs.

Blind source separation returns its components in an arbitrary order, with arbitrary signs and scales. When a long
recording is processed in segments (or by two algorithms), the components of two runs must be matched before they
can be compared or concatenated. When the same sensors are used, the mixing matrices can be compared; a
similarity of the *waveforms* is needed when they cannot (other sensors, another session), and is what this
example computes:

* `similarity_autocorr_spectral`, mode 'xcorr': correlation of the normalized autocorrelation functions;
* `similarity_autocorr_spectral`, mode 'spectral': cosine of the angle between the magnitude spectra;
* `similarity_sync_avg_cov`: similarity of the covariance matrices of the stacked beats of each component;
* `similarity_mutual_importance`: the product of the variance fractions of the two components, which tells the
  strong pairs from the weak ones.

None of the three similarities depends on the sign, scale or delay of a component. The example applies JADE to
the two halves of a 5 min maternal abdominal recording (5 channels) and matches the components of the second
half to those of the first. The reference matching comes from the mixing matrices, $|B_1 B_2^{+}|$, which is
available here because both halves use the same sensors.

What to look for: the largest entry of each row of a similarity matrix names the matched component; the
autocorrelation and spectral similarities find the five reference pairs; the event covariance similarity
sets the component that holds the maternal heartbeats apart from the four noise-like ones, which it matches less
reliably because they have no repeating event.

Python twin of matlab/examples/bss/example_component_similarity.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import (
    jade_r,
    similarity_autocorr_spectral,
    similarity_mutual_importance,
    similarity_sync_avg_cov,
)
from oset.generic.filters import butterworth_filter_zero_phase

# %% [markdown]
# ## JADE of the two halves
# The sample record fetal_ecg_0002 (five channels of maternal and fetal ECG, 300 s at 1000 Hz, units not
# documented) is band-pass filtered (1 to 100 Hz, zero-phase) and decimated to 250 Hz. JADE is applied to each
# half (150 s) separately: `y1` and `y2` are the components, of unit variance.
# %%
rec = load_sample("fetal_ecg_0002")
data = butterworth_filter_zero_phase(rec["data"], rec["fs"], [1, 100], "bandpass", 2)[:, ::4]
fs = rec["fs"] / 4  # Hz
half = data.shape[1] // 2
d1, d2 = data[:, :half], data[:, half:2 * half]
B1, B2 = jade_r(d1), jade_r(d2)
y1, y2 = B1 @ d1, B2 @ d2
L = y1.shape[0]

# %% [markdown]
# ## Reference matching from the mixing matrices
# $|B_1 B_2^{+}|$ is the gain from each component of the second half to each component of the first, through the
# sensors: close to a permutation matrix when the two runs found the same sources.
# %%
reference = np.abs(B1 @ np.linalg.pinv(B2))
match_ref = np.argmax(reference, axis=1)
print("reference matching (component of the second half for each component of the first, 1-based):", match_ref + 1)

# %% [markdown]
# ## Waveform similarities
# The autocorrelations are compared over the lags up to 1 % of the half (1.5 s, about two maternal beats); the
# spectra are estimated from the same lags, on 512 frequencies. For the event covariances, the peaks of each
# component are detected with an expected rate of 1.3 Hz (the maternal heart rate) and stacked in windows of
# 0.3 s.
# %%
S_xcorr = similarity_autocorr_spectral(y1, y2, "xcorr", 0.01)
S_spec = similarity_autocorr_spectral(y1, y2, "spectral", 0.01, 512)
S_cov = similarity_sync_avg_cov(y1, y2, fs, int(0.3 * fs) + 1, None, None, 1.3)
names = ("autocorrelation ('xcorr')", "spectrum ('spectral')", "event covariance")
for name, S in zip(names, (S_xcorr, S_spec, S_cov)):
    match = np.argmax(S, axis=1)
    print(f"{name}: matching {match + 1}, {np.sum(match == match_ref)} of {L} as the reference")

# %% [markdown]
# ## Mutual importance
# JADE components have unit variance, so their importance is in their mixing vectors: each component is scaled by
# the norm of its column of the mixing matrix (its amplitude at the sensors) before the variance fractions are
# taken.
# %%
a1 = np.linalg.norm(np.linalg.pinv(B1), axis=0)
a2 = np.linalg.norm(np.linalg.pinv(B2), axis=0)
M = similarity_mutual_importance(a1[:, None] * y1, a2[:, None] * y2)
strongest = np.unravel_index(np.argmax(M), M.shape)
print(f"strongest pair: components {strongest[0] + 1} and {strongest[1] + 1}, {100 * M[strongest]:.0f} % of the "
      "joint variance")

# %% [markdown]
# ## The matrices
# The reference $|B_1 B_2^{+}|$ and the three similarity matrices as gray-level images (unitless; each panel is
# scaled from its smallest entry, white, to its largest, black). Rows: components of the first half; columns:
# components of the second half (1-based). The red dot marks the largest entry of each row. What to look for: the
# red dots of the autocorrelation and spectral similarities are on the dark cells of the reference; in the event
# covariance similarity the first component (the maternal ECG, the only one with a repeating beat) is set apart
# from the four noise-like others, whose similarities are close to each other.
# %%
fig, ax = plt.subplots(1, 4, figsize=(15, 4.2), layout="constrained")
ticks = np.arange(L)
for a, S, title in zip(ax, (reference, S_xcorr, S_spec, S_cov),
                       ("Reference $|B_1 B_2^{+}|$", "Autocorrelation similarity", "Spectral similarity",
                        "Event covariance similarity")):
    a.imshow(S, cmap="gray_r")
    a.plot(np.argmax(S, axis=1), ticks, "o", color="tab:red", label="largest entry of the row")
    a.set_xticks(ticks, ticks + 1)
    a.set_yticks(ticks, ticks + 1)
    a.set_xlabel("component of the second half")
    a.set_title(title)
ax[0].set_ylabel("component of the first half")
ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), fontsize=8)
fig.suptitle("Matching the JADE components of two halves of a recording")

# %% [markdown]
# ## Importance of the pairs
# The mutual importance of the component pairs (unitless; the entries sum to 1), with the values in percent.
# What to look for: one pair carries most of the joint variance (the dominant maternal ECG components of the two
# halves); a wrong match among the pairs with a few percent or less costs little.
# %%
plt.figure(figsize=(5, 4.2))
plt.imshow(M, cmap="gray_r", vmin=0)
for (i, j), v in np.ndenumerate(M):
    plt.text(j, i, f"{100 * v:.0f}", ha="center", va="center", color="tab:red")
plt.xticks(ticks, ticks + 1)
plt.yticks(ticks, ticks + 1)
plt.xlabel("component of the second half")
plt.ylabel("component of the first half")
plt.colorbar(label="mutual importance (unitless)")
plt.title("Mutual importance of the pairs (%)")
plt.show()
