r"""One-to-one matching of the components of two source separation runs with component_matching_greedy, from a
similarity matrix of the JADE components of two halves of a maternal abdominal recording.

A similarity matrix between the components of two source separation runs (`similarity_autocorr_spectral`,
`similarity_sync_avg_cov`) says how alike each pair is; a matching is still needed, which pairs every component
of the first run with one component of the second. The simplest rule, the largest entry of each row, treats the
rows independently: two components of the first run can claim the same component of the second, and another
one is then left out. `component_matching_greedy` takes the largest entry of the whole matrix first, removes its
row and its column, and repeats: every component is used once, and the clearest pairs are fixed before the
doubtful ones.

The example separates the two halves of a 5 min maternal abdominal recording (5 channels) by JADE. The components
of the second half are then shuffled and some are inverted, as another run or another algorithm could return
them. The matching is computed from the event covariance similarity of the waveforms and checked against the
reference given by the mixing matrices, which is available here because both halves use the same sensors.

What to look for: the row-wise maximum of the event covariance similarity names one component of the second half
twice, so only four of the five pairs are right; the greedy matching is one-to-one and finds the five reference
pairs; after reordering, the largest similarities are on the diagonal.

Python twin of matlab/examples/bss/example_component_matching_greedy.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import component_matching_greedy, jade_r, similarity_sync_avg_cov
from oset.generic.filters import butterworth_filter_zero_phase

# %% [markdown]
# ## Two separations of the same sources
# The sample record fetal_ecg_0002 (five channels of maternal and fetal ECG, 300 s at 1000 Hz, units not
# documented) is band-pass filtered (1 to 100 Hz, zero-phase) and decimated to 250 Hz. JADE is applied to each
# half (150 s) separately. The components of the second half are put in the order 4, 1, 5, 3, 2 and the second
# and fourth of them are inverted: `y1` and `y2` are the two sets to match, of unit variance.
# %%
rec = load_sample("fetal_ecg_0002")
data = butterworth_filter_zero_phase(rec["data"], rec["fs"], [1, 100], "bandpass", 2)[:, ::4]
fs = rec["fs"] / 4  # Hz
half = data.shape[1] // 2
d1, d2 = data[:, :half], data[:, half:2 * half]
B1 = jade_r(d1)
shuffle = np.array([4, 1, 5, 3, 2]) - 1
signs = np.array([1.0, -1.0, 1.0, -1.0, 1.0])
B2 = signs[:, None] * jade_r(d2)[shuffle]
y1, y2 = B1 @ d1, B2 @ d2
L = y1.shape[0]

# %% [markdown]
# ## Reference matching from the mixing matrices
# $|B_1 B_2^{+}|$ is the gain from each component of the second half to each component of the first, through the
# sensors: close to a permutation matrix when the two runs found the same sources. Its greedy matching is the
# reference.
# %%
reference = np.abs(B1 @ np.linalg.pinv(B2))
P_ref, _ = component_matching_greedy(reference)
match_ref = np.argmax(P_ref, axis=1)
print("reference matching (component of the second half for each component of the first, 1-based):", match_ref + 1)

# %% [markdown]
# ## Similarity of the waveforms
# The event covariance similarity: the peaks of each component are detected with an expected rate of 1.3 Hz (the
# maternal heart rate) and stacked in windows of 0.3 s; the similarity of two components compares the covariance
# matrices of their stacks. It does not depend on the sign or the scale of a component.
# %%
S = similarity_sync_avg_cov(y1, y2, fs, int(0.3 * fs) + 1, None, None, 1.3)

# %% [markdown]
# ## Row-wise maximum and greedy matching
# `pairs` lists the matched (first half, second half) components in the order in which they were matched, from
# the most to the least similar pair; `permutation` has a 1 at each pair.
# %%
match_rows = np.argmax(S, axis=1)
permutation, pairs = component_matching_greedy(S)
match_greedy = np.argmax(permutation, axis=1)
similarity_of_pairs = S[pairs[:, 0], pairs[:, 1]]
print("row-wise maximum:", match_rows + 1, f"({np.sum(match_rows == match_ref)} of {L} as the reference;",
      f"{L - np.unique(match_rows).size} component(s) of the second half never selected)")
print("greedy matching: ", match_greedy + 1, f"({np.sum(match_greedy == match_ref)} of {L} as the reference)")
print("pairs in the order of the matching (1-based):", (pairs + 1).tolist())
print("their similarities:", np.round(similarity_of_pairs, 2))

# %% [markdown]
# ## The two matchings on the similarity matrix
# The similarity matrix as a gray-level image (unitless; white: smallest entry, black: largest). Rows: components
# of the first half; columns: components of the second half (1-based). What to look for: two red dots (row-wise
# maximum) share a column, and one column has no red dot; the blue squares (greedy matching) are one per row and
# per column, on the black crosses of the reference.
# %%
ticks = np.arange(L)
plt.figure(figsize=(6, 5))
plt.imshow(S, cmap="gray_r")
plt.plot(match_ref, ticks, "x", color="k", ms=16, mew=2, label="reference (mixing matrices)")
plt.plot(match_greedy, ticks, "s", mfc="none", mec="tab:blue", ms=13, mew=2, label="greedy matching")
plt.plot(match_rows, ticks, "o", color="tab:red", ms=6, label="largest entry of the row")
plt.xticks(ticks, ticks + 1)
plt.yticks(ticks, ticks + 1)
plt.xlabel("component of the second half")
plt.ylabel("component of the first half")
plt.colorbar(label="event covariance similarity (unitless)")
plt.title("Row-wise maximum against greedy matching")
plt.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=8)
plt.tight_layout()

# %% [markdown]
# ## Reordering the second set
# `permutation @ y2` puts the components of the second half in the order of the first; the signs are then set from
# the mixing vectors (columns of the pseudo-inverses of the separating matrices), whose inner product is negative
# when a component was inverted. The similarity matrix of the reordered components, with its values. What to look
# for: the largest value of every row and of every column is on the diagonal; the first component (the maternal
# ECG, the only one with a repeating beat) is the most distinct, the four others are close to each other, which is
# why their rows are easily confused.
# %%
y2_matched = permutation @ y2
A1 = np.linalg.pinv(B1)
A2_matched = np.linalg.pinv(B2) @ permutation.T
flip = np.sign(np.sum(A1 * A2_matched, axis=0))
y2_matched = flip[:, None] * y2_matched
S_matched = S @ permutation.T
print("signs applied to the reordered components:", flip.astype(int))

plt.figure(figsize=(5.5, 4.6))
plt.imshow(S_matched, cmap="gray_r")
for (i, j), v in np.ndenumerate(S_matched):
    plt.text(j, i, f"{v:.2f}", ha="center", va="center", color="tab:red")
plt.xticks(ticks, ticks + 1)
plt.yticks(ticks, ticks + 1)
plt.xlabel("component of the second half, reordered")
plt.ylabel("component of the first half")
plt.title("Similarity after the greedy matching")
plt.tight_layout()
plt.show()
