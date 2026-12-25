r"""ERP enhancement by nonstationary component analysis (NSCA): spatial filters ranked by evoked SNR.

An event-related potential (ERP) is spread over the electrodes with a fixed spatial pattern, while
the background EEG that buries it has other patterns. A linear combination of the channels (a
spatial filter) $y(t) = w^T x(t)$ can therefore raise the ERP above the background more than any
single channel. Nonstationary component analysis (NSCA, `nsca`) finds such combinations by a
generalized eigenvalue decomposition (GEVD) of two covariance matrices: it maximizes

$$\lambda(w) = \frac{w^T B w}{w^T C w},$$

the ratio of the energy of $y$ over one set of samples ($B$) to its energy over another ($C$).
Here $B$ is the covariance of the average response to the target stimuli (the stimulus-locked,
evoked part of the EEG, 0-800 ms after the stimuli) and $C$ the covariance of the whole record, so
$\lambda_k$ is the evoked signal-to-noise ratio of component $k$ and the components come out ranked
by it. Because the evoked part is averaged over the trials before the energy is measured, the
components follow the activity that repeats at every stimulus, not the ongoing EEG that happens to
be large after some stimuli. The same GEVD is the core of the deflation procedure of Sameni,
Jutten and Shamsollahi (2010) and of the ocular artifact removal of `example_eog_removal`.

What you will see: the data and the target windows; the generalized eigenvalues, the first three
above what random stimulus labels give; the target and non-target ERPs of the first
components against the best single channel; the spatial patterns of the components; and the ERP
reconstructed from the first components in channel space. Try `m` (the number of components kept)
or the non-target response as $B$.

Python twin of matlab/examples/eeg/example_erp_nsca.m.

References:
R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace decomposition,"
IEEE Transactions on Signal Processing, 58(4):2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm for removing
electroencephalogram ocular artifacts," Journal of Neuroscience Methods, 225:97-105, 2014,
doi:10.1016/j.jneumeth.2014.01.024.
J. M. Leski, "Robust weighted averaging," IEEE Transactions on Biomedical Engineering,
49(8):796-804, 2002, doi:10.1109/TBME.2002.800757.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _erp_data helper
from _erp_data import FS, erp_sample

from oset._compat import rand, rng
from oset.bss.nonstationary import nsca
from oset.generic.events import robust_weighted_average
from oset.generic.filters import lp_filter_zero_phase, lp_filter_zero_phase_2nd, notch_filter_iir
from oset.generic.quantization import mround

# %% [markdown]
# ## Data and preprocessing
# The whole P300 recording (16 EEG channels, 512 Hz, 262 s, 80 target and 400 non-target stimuli);
# the amplitude units of the record are not documented (amplitudes in $10^{-6}$ record units, see
# `example_erp_extractor_rwa`), and the electrode positions neither. As in the other ERP examples, zero-
# phase filters remove the drift (highpass at `f_highpass` = 0.1 Hz), the power line (notch at
# `f_line`: 50 Hz in Europe, Asia, Africa and Oceania, 60 Hz in the Americas; 50 Hz for this record)
# and the activity above the ERP band (lowpass at `f_lowpass` = 30 Hz).
#
# Artifact rejection: a stimulus whose response window (0-800 ms) has a peak amplitude above
# `k_reject` = 5 times the median peak of all the windows holds an electrode or movement artifact,
# not EEG (the ERPs are a few percent of the background). Such stimuli are discarded, and their
# windows are left out of the covariance of the record.
# %%
fs = FS
x, target_indexes, nontarget_indexes = erp_sample()
f_highpass = 0.1  # highpass cutoff (Hz)
f_line = 50.0     # power-line frequency (Hz): 50 Hz (Europe, Asia, Africa, Oceania) or 60 Hz (Americas)
q_notch = 30.0    # quality factor of the notch: -3 dB bandwidth f_line / q_notch = 1.7 Hz
f_lowpass = 30.0  # ERP lowpass cutoff (Hz)
x = x - x.mean(axis=1, keepdims=True)
x = x - lp_filter_zero_phase(x, f_highpass / fs)
x = notch_filter_iir(x, fs, f_line, q_notch)
x = lp_filter_zero_phase_2nd(x, f_lowpass / fs)
N, T = x.shape
scale = 1e6                   # amplitudes in 1e-6 record units
t = np.arange(T) / fs
post = int(mround(0.8 * fs))  # response window after the stimuli (samples)
pre = int(mround(0.2 * fs))   # pre-stimulus part of the trials (samples)
k_reject = 5                  # artifact rejection: peak above k_reject times the median peak
stimuli = np.sort(np.concatenate([target_indexes, nontarget_indexes]))
stimuli = stimuli[(stimuli - pre >= 0) & (stimuli + post <= T)]
peak = np.array([np.abs(x[:, i:i + post]).max() for i in stimuli])
rejected = stimuli[peak > k_reject * np.median(peak)]
keep = np.ones(T, dtype=bool)
for i in rejected:
    keep[i:i + post] = False
background = np.flatnonzero(keep)  # the samples of the record used for C
target_indexes = np.intersect1d(target_indexes, np.setdiff1d(stimuli, rejected))
nontarget_indexes = np.intersect1d(nontarget_indexes, np.setdiff1d(stimuli, rejected))
stimuli = np.sort(np.concatenate([target_indexes, nontarget_indexes]))
print(f"{len(rejected)} stimuli rejected (from {t[rejected].min():.1f} to {t[rejected].max():.1f} s); "
      f"{len(target_indexes)} target and {len(nontarget_indexes)} non-target trials kept")

# %% [markdown]
# ## The target windows
# The response window of each target stimulus (0 to 800 ms after it, shaded) on four seconds of the
# first channel; the non-target stimuli are marked in blue. The windows overlap the responses to
# the neighbouring stimuli: only the average over the trials isolates the target response.
# %%
t0, t1 = 20.0, 24.0           # excerpt (s)
I = (t >= t0) & (t < t1)
fig, ax = plt.subplots(figsize=(14, 3.5), layout="constrained")
for k, i in enumerate(target_indexes[(t[target_indexes] >= t0 - 0.8) & (t[target_indexes] < t1)]):
    ax.axvspan(t[i], t[i] + post / fs, color="r", alpha=0.15, label="target response window" if k == 0 else None)
for k, i in enumerate(nontarget_indexes[(t[nontarget_indexes] >= t0) & (t[nontarget_indexes] < t1)]):
    ax.axvline(t[i], color="b", linewidth=1, label="non-target stimulus" if k == 0 else None)
ax.plot(t[I], scale * x[0, I], "k", linewidth=0.8, label="EEG channel 1")
ax.set_xlim(t0, t1)
ax.set_xlabel("Time (s)")
ax.set_ylabel("$10^{-6}$ record units")
ax.set_title("Target response windows (0-800 ms after each target stimulus)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)


# %% [markdown]
# ## NSCA of the average target response against the record
# The average target response (robust weighted average of the trials, channel by channel) is
# appended to the record, so that `nsca` takes $B$ over the appended samples and $C$ over the
# record. `lambda_[k]` is then the evoked SNR of component $k$: the energy of its average target
# response over its energy in the record. To tell a real evoked component from what averaging as
# many stimuli gives, NSCA is repeated with 20 random draws of the same number of stimuli as
# "targets" (`rand`, from MATLAB's default random state in both languages).
# %%
def average_response(idx):
    """Robust weighted average of the responses (0-800 ms) to the stimuli idx, channels x post."""
    return np.vstack([robust_weighted_average(np.vstack([x[c, i:i + post] for i in idx]))[0] for c in range(N)])


def evoked_nsca(idx):
    """NSCA of the average response to the stimuli idx (B) against the record (C)."""
    xa = np.hstack([x, average_response(idx)])
    return nsca(xa, np.arange(T, T + post), background)


y, W, A, B, C, lambda_ = evoked_nsca(target_indexes)
y = y[:, :T]  # the components over the record (the appended samples dropped)
rng("default")
num_draws = 20
lambda_null = np.zeros((num_draws, N))
for r in range(num_draws):
    perm = np.argsort(rand(1, len(stimuli)).ravel(), kind="stable")
    lambda_null[r] = evoked_nsca(np.sort(stimuli[perm[:len(target_indexes)]]))[5]
null_max = lambda_null.max(axis=0)
print("generalized eigenvalues 1-4:", " ".join(f"{v:.4f}" for v in lambda_[:4]),
      "| largest of the random draws:", " ".join(f"{v:.4f}" for v in null_max[:4]))

# %% [markdown]
# ## The generalized eigenvalues
# The evoked SNR of the components, sorted, with the largest value of each rank over the random
# stimulus draws: the first three components exceed it and carry a response specific to the
# targets; from the fourth on, the eigenvalues are those of averaging any stimuli.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.semilogy(np.arange(1, N + 1), lambda_, "ko-", label="target stimuli")
ax.semilogy(np.arange(1, N + 1), null_max, "s--", color="0.5", label=f"largest of {num_draws} random draws")
ax.set_xticks(np.arange(1, N + 1))
ax.set_xlabel("Component (sorted by generalized eigenvalue)")
ax.set_ylabel(r"$\lambda_k$ (evoked SNR)")
ax.set_title("Generalized eigenvalues of the NSCA")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True, which="both")

# %% [markdown]
# ## Components against the best channel
# The target (red) and non-target (blue) ERPs, robust weighted averages from 200 ms before to 800 ms
# after the stimuli, of the first three components and of the channel with the largest evoked SNR
# (the same ratio as $\lambda$, computed per channel). Each signal is divided by its standard
# deviation over the record, so the curves are in the same, dimensionless units and their heights
# compare the evoked SNRs. The sign of a component is arbitrary. The first components separate the
# target and non-target responses far more than the best channel, whose evoked SNR is more than ten
# times lower (printed).
# %%
tt = 1000 * (np.arange(-pre, post)) / fs


def erp(s, idx):
    """RWA of the trials of s (one signal) from -200 to +800 ms, pre-stimulus mean removed."""
    X = np.vstack([s[i - pre:i + post] - s[i - pre:i].mean() for i in idx])
    return robust_weighted_average(X)[0]


avg_t = average_response(target_indexes)
snr_ch = avg_t.var(axis=1) / x[:, background].var(axis=1)  # evoked SNR of each channel
best = int(np.argmax(snr_ch))
print(f"evoked SNR: component 1 {lambda_[0]:.4f}, best channel ({best + 1}) {snr_ch[best]:.4f}")
fig, ax = plt.subplots(1, 4, figsize=(14, 4), sharey=True, layout="constrained")
for a, (s, name) in zip(ax, [(y[k], f"component {k + 1}") for k in range(3)] + [(x[best], f"channel {best + 1}")]):
    sd = np.std(s[background])
    a.axvspan(250, 500, color="0.9", zorder=0)
    a.plot(tt, erp(s, target_indexes) / sd, "r", linewidth=2, label="target")
    a.plot(tt, erp(s, nontarget_indexes) / sd, "b", linewidth=2, label="non-target")
    a.set_title(name)
    a.set_xlabel("Time after the stimulus (ms)")
    a.grid(True)
ax[0].set_ylabel("ERP / SD of the signal")
fig.legend(*ax[0].get_legend_handles_labels(), loc="outside right upper")
fig.suptitle("Target and non-target ERPs of the first NSCA components and of the best channel (shaded: 250-500 ms)")

# %% [markdown]
# ## Spatial patterns
# The columns of the mixing matrix $A = W^{-1}$: how much each component contributes to each channel
# (the electrode positions are not documented, so the patterns are drawn as bar charts over the
# channel numbers).
# %%
fig, ax = plt.subplots(1, 3, figsize=(14, 3.8), sharey=True, layout="constrained")
for k, a in enumerate(ax):
    a.bar(np.arange(1, N + 1), scale * A[:, k], color="0.4")
    a.set_xticks(np.arange(1, N + 1, 3))
    a.set_title(f"Spatial pattern of component {k + 1}")
    a.set_xlabel("Channel")
    a.grid(True, axis="y")
ax[0].set_ylabel("$10^{-6}$ record units")

# %% [markdown]
# ## ERP reconstructed from the first components
# Keeping the first `m` = 2 components and back-projecting them to the channels,
# $x_m(t) = A_{:,1:m}\, y_{1:m}(t)$, keeps the target-specific activity and removes the rest. The target
# ERPs of the raw channels (grey) and of the reconstruction (red) on four channels: the
# reconstruction keeps the evoked waves and drops the background that remains in the raw average.
# Channel 9, which the first two components hardly reach (see their spatial patterns), gets a flat
# reconstruction: its raw average is mostly background.
# %%
m = 2
x_rec = A[:, :m] @ y[:m]
fig, ax = plt.subplots(1, 4, figsize=(14, 4), sharey=True, layout="constrained")
for a, c in zip(ax, (0, 4, 8, 12)):
    a.axvspan(250, 500, color="0.9", zorder=0)
    a.plot(tt, scale * erp(x[c], target_indexes), color="0.5", linewidth=1.2, label="raw channel")
    a.plot(tt, scale * erp(x_rec[c], target_indexes), "r", linewidth=2, label=f"first {m} components")
    a.set_title(f"Channel {c + 1}")
    a.set_xlabel("Time after the stimulus (ms)")
    a.grid(True)
ax[0].set_ylabel("Target ERP ($10^{-6}$ record units)")
fig.legend(*ax[0].get_legend_handles_labels(), loc="outside right upper")
plt.show()
