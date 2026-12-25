r"""EOG artifact removal from EEG by iterative subspace denoising (deflation by NSCA).

Eye blinks and movements produce the electro-oculogram (EOG): large, slow, transient waves that
spread over the EEG electrodes, mostly the frontal ones. Their timing is easy to see on an EOG
reference channel, but their spatial spread is not a single source: the ocular activity occupies a
subspace of a few dimensions of the multichannel EEG. Sameni and Gouy-Pailler (2014) remove it by
an iterative deflation (Sameni, Jutten and Shamsollahi, 2010), implemented by `eog_canceller_nsca`.
Each iteration:

1. Detection: the moving power of the reference, $p(t) = \frac{1}{w}\sum_{\tau} r(t-\tau)^2$
   over a window $w$ of the duration of a blink, is thresholded ($th$); the samples above the
   threshold are the active EOG epochs $t_a$.
2. Decomposition: a generalized eigenvalue decomposition (`nsca`) finds the linear combinations of
   the channels $y(t) = B^T x(t)$ whose energy is the most concentrated in the active epochs, i.e.
   the ratio of their covariance over $t_a$ to their covariance over the whole record; the first
   components look the most like the EOG.
3. Dimension: the number $m$ of ocular components is the effective number of identifiable signals
   $\hat m_{\mathrm{eff}}$, the number of eigenvalues of the EEG covariance over the active
   epochs above the noise variance times $1 + \sqrt{n/T}$ ($n$ channels, $T$ samples).
4. Denoising: the first $m$ components are replaced by their residual after wavelet denoising (the
   smooth, large ocular wave is estimated and subtracted, the rest is kept), and the EEG is
   reconstructed; the other components are kept untouched.
5. The reference of the next iteration is the RMS of the $m$ ocular components.

The fraction of the EEG energy in the active epochs, $\Delta = \mathrm{tr}(\sum_{t_a} x x^T) /
\mathrm{tr}(\sum_t x x^T)$ (and its per-channel version $\delta_i$), decreases as the ocular
artifacts are removed and shows the convergence.

What to look for: the blinks of the frontal channels disappear after the first iteration and the
EEG between them is unchanged; the power is removed below a few Hz only; $\Delta$ falls after the
first iteration and then levels off, the sign that the iterations have converged. Try a fixed $m$
('fixed' with `num_noise_gevds`), the 'remove' shrinkage (one iteration), or another threshold
`th_value`.

Python twin of matlab/examples/eeg/example_eog_removal.m.

References:
R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm for removing
electroencephalogram ocular artifacts," Journal of Neuroscience Methods, 225:97-105, 2014,
doi:10.1016/j.jneumeth.2014.01.024.
R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace decomposition,"
IEEE Transactions on Signal Processing, 58(4):2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import filtfilt, prctile, pwelch, std, var
from oset.bss.nonstationary import nsca
from oset.eeg.artifacts import eog_canceller_nsca
from oset.generic.linear_algebra import dimension_estimation
from oset.generic.quantization import mround

# %% [markdown]
# ## Data
# 60 s of a 22-channel EEG (Fz to POz) with three EOG channels, at 250 Hz; the EOG channel `eog2`
# (the one with the clearest blinks) is the reference. The amplitude units of the record are not
# documented: the signals are plotted in record units. The record has no power-line interference (see
# the spectrum below: a notch at 50 Hz was applied at the acquisition), so no notch is needed here; otherwise a notch
# at the power-line frequency (50 Hz in Europe, Asia, Africa and Oceania, 60 Hz in the Americas)
# would come first, as in `example_eog_cancel_erp_ext_rwa`.
# %%
rec = load_sample("eeg_ecg_0002")
fs = rec["fs"]
names = rec["channel_names"]
EEG = rec["data"][:22]  # the 22 EEG channels
EOG = rec["data"][23]   # EOG reference (eog2)
EEG = EEG - EEG.mean(axis=1, keepdims=True)
EOG = EOG - EOG.mean()
n, T = EEG.shape
t = np.arange(T) / fs

# %% [markdown]
# ## Parameters
# The parameters keep the names of the paper: the power window $w$, the threshold $th$ and the
# number of ocular components $m$.
# %%
w = 0.3                       # power window (s): the duration of a blink
th_method = "envelope-prctile"
th_value = 75.0               # th: the 75th percentile of the envelope (the top 25% are active epochs)
m_method = "opt"              # m: the effective number of identifiable signals of each iteration
num_itr = 3                   # number of iterations
shrinkage = {"TPTR": "heursure", "SORH": "s", "SCAL": "mln", "NUM": 5, "WNAME": "sym5"}  # wden
adapt_reference = "top-few-gevd"  # next reference: the RMS of the m ocular components

# %% [markdown]
# ## EOG removal
# `eog_canceller_nsca` returns the denoised EEG and $\Delta$, $\delta$ of each iteration. It is run
# with 1, 2 and 3 iterations to show the output of each iteration (the iterations are deterministic,
# so the first $k$ iterations of the 3-iteration run are the $k$-iteration run).
# %%
outputs = []
for k in range(1, num_itr + 1):
    EEG_cleaned, Delta, delta = eog_canceller_nsca(EEG, EOG, fs, w, k, th_method, th_value, m_method,
                                                   "wden", shrinkage, adapt_reference, 0)
    outputs.append(EEG_cleaned)

# %% [markdown]
# ## Inside the iterations
# The detection and the dimension estimation of each iteration, recomputed from the function's
# input and outputs as `eog_canceller_nsca` does them: the power envelope $\sqrt{p(t)}$ (a moving RMS
# of $w$ seconds applied forward and backward), its threshold, the active epochs, the NSCA
# components and $\hat m_{\mathrm{eff}}$. For the dimension, each channel is divided by its
# standard deviation outside the active epochs, so that the background (EEG) variance $\sigma^2$
# is about 1; $\sigma^2$ is estimated as the variance of the first normalized channel outside the
# active epochs. The recomputed $\Delta$ equals the function's.
# %%
wl = int(mround(w * fs))
r = np.sqrt(EOG ** 2)  # reference: the RMS of the EOG channels (one channel here)
m_eff, Delta_check = [], []
for k in range(num_itr):
    xk = EEG if k == 0 else outputs[k - 1]
    env = np.sqrt(np.maximum(filtfilt(np.ones(wl), [wl], r ** 2), 0))
    thr = prctile(env, th_value)
    high = env > thr
    low = ~high
    Delta_check.append(np.trace(xk[:, high] @ xk[:, high].T) / np.trace(xk @ xk.T))
    y = nsca(xk, np.flatnonzero(high), np.arange(T))[0]
    xn = (xk - xk.mean(axis=1, keepdims=True)) / std(xk[:, low], axis=1)[:, None]
    sigma2 = var(xn[0, low])
    lam, _, _, _, ens_th, ens, _ = dimension_estimation(xn[:, high], sigma2)
    m_eff.append(min(int(ens), n - 1))
    if k == 0:  # kept for the plots of the first iteration
        r1, env1, thr1, high1 = r, env, thr, high
        lam1, ens_th1, sigma2_1, n_high1 = lam, ens_th, sigma2, int(high.sum())
    if m_eff[-1] > 0:
        r = np.sqrt(np.mean(y[:m_eff[-1]] ** 2, axis=0))  # adapted reference ('top-few-gevd')
print("iteration   Delta   m_eff")
for k in range(num_itr):
    print(f"{k + 1:9d}   {Delta[k]:.3f}   {m_eff[k]:5d}")
print(f"max |Delta recomputed - Delta of the function| = {np.max(np.abs(np.array(Delta_check) - Delta)):.1e}")

# %% [markdown]
# ## Detection of the active epochs (first iteration)
# The reference $r(t)$, its power envelope $\sqrt{p(t)}$ with the threshold, and the active-epoch
# pulse (1 in the active epochs $t_a$): every blink of the reference is covered by an active epoch.
# %%
fig, ax = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True, layout="constrained")
ax[0].plot(t, r1, "k", linewidth=0.6)
ax[0].set_ylabel("$|r(t)|$ (record units)")
ax[0].set_title(f"Reference EOG ({names[23]}), power envelope over w = {w:g} s and active epochs")
ax[1].plot(t, env1, "k", linewidth=1.5, label=r"$\sqrt{p(t)}$")
ax[1].axhline(thr1, color="r", linestyle="--", label=f"threshold ({th_value:g}th percentile)")
ax[1].set_ylabel(r"$\sqrt{p(t)}$ (record units)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[2].fill_between(t, high1.astype(float), step="mid", color="0.4")
ax[2].set_ylabel("Active epoch")
ax[2].set_yticks([0, 1])
ax[2].set_xlabel("Time (s)")
for a in ax:
    a.grid(True)

# %% [markdown]
# ## Dimension of the ocular subspace (first iteration)
# The sorted eigenvalues of the covariance of the normalized EEG over the active epochs, on a log
# scale, with the threshold $\sigma^2(1 + \sqrt{n/T})$ ($n$ = 22 channels, $T$ the number of active
# samples): the eigenvalues above it (red) are the effective number of identifiable signals
# $\hat m_{\mathrm{eff}}$, the ocular dimensions denoised in the first iteration. The large gap
# after the first eigenvalues shows the few dominant ocular dimensions.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.semilogy(np.arange(1, n + 1), lam1, "ko-", markerfacecolor="w")
ax.semilogy(np.arange(1, m_eff[0] + 1), lam1[:m_eff[0]], "ro", label=rf"$\hat m_{{eff}}$ = {m_eff[0]}")
ax.axhline(sigma2_1 * ens_th1, color="b", linestyle="--",
           label=rf"$\sigma^2(1+\sqrt{{n/T}})$, $\sigma^2$ = {sigma2_1:.2f}, T = {n_high1}")
ax.set_xticks(np.arange(1, n + 1, 3))
ax.set_xlabel("Eigenvalue rank")
ax.set_ylabel("Eigenvalue (normalized units)")
ax.set_title("Eigenvalues of the EEG covariance over the active epochs (first iteration)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True, which="both")

# %% [markdown]
# ## One frontal channel through the iterations
# Channel Fz before the removal and after each iteration, on the same scale, over 14 s with four
# ocular events: the first iteration removes the blinks; the next two change little, as $\Delta$
# shows below.
# %%
I = (t >= 14) & (t < 28)
fig, ax = plt.subplots(num_itr + 1, 1, figsize=(14, 10.5), sharex=True, sharey=True, layout="constrained")
for a, (sig, lbl) in zip(ax, [(EEG, "input")] + [(outputs[k], f"after iteration {k + 1}") for k in range(num_itr)]):
    a.plot(t[I], sig[0, I], "k", linewidth=0.7)
    a.set_ylabel("Fz (r.u.)")
    a.set_title(lbl, loc="left", fontsize=10)
    a.grid(True)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Channel Fz before and after each iteration")

# %% [markdown]
# ## Four channels before and after, around three blinks
# Fz, FCz, Cz and Pz (from front to back) before (grey) and after (black) the three iterations: the
# blinks are largest at the front and are removed on every channel, while the faster EEG activity
# is kept.
# %%
I = (t >= 14.5) & (t < 19.5)
chs = [names.index(c) for c in ("Fz", "FCz", "Cz", "Pz")]
fig, ax = plt.subplots(len(chs), 1, figsize=(14, 10), sharex=True, layout="constrained")
for a, c in zip(ax, chs):
    a.plot(t[I], EEG[c, I], color="0.65", linewidth=1.5, label="before")
    a.plot(t[I], EEG_cleaned[c, I], "k", linewidth=0.8, label="after")
    a.set_ylabel(f"{names[c]} (r.u.)")
    a.grid(True)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[0].set_title("EEG before and after the EOG removal")
ax[-1].set_xlabel("Time (s)")

# %% [markdown]
# ## Spectrum before and after
# Welch power spectral density of Fz (4-s Hamming windows, 50% overlap) before and after the
# removal: the change is confined to the low frequencies, where the EOG has its energy; the alpha
# and beta bands are unchanged. The printed numbers are the power changes in two bands.
# %%
wlen = int(mround(4 * fs))
P0, f = pwelch(EEG[0], wlen, wlen // 2, wlen, fs)
P1, _ = pwelch(EEG_cleaned[0], wlen, wlen // 2, wlen, fs)
for lo, hi in ((0.5, 4.0), (8.0, 30.0)):
    J = (f >= lo) & (f <= hi)
    print(f"Fz power {lo:g}-{hi:g} Hz: {10 * np.log10(P1[J].sum() / P0[J].sum()):.1f} dB after the removal")
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.semilogx(f[1:], 10 * np.log10(P0[1:]), color="0.5", linewidth=2, label="before")
ax.semilogx(f[1:], 10 * np.log10(P1[1:]), "k", linewidth=1, label="after")
ax.axvspan(0.5, 4, color="0.92", zorder=0, label="0.5-4 Hz")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (dB re 1 record unit$^2$/Hz)")
ax.set_title("Spectrum of Fz before and after the EOG removal")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True, which="both")

# %% [markdown]
# ## Convergence
# Left: $\delta_i$, the fraction of the energy of channel $i$ in the active epochs of each iteration;
# right: $\Delta$ for all channels and the number of ocular components $\hat m_{\mathrm{eff}}$ denoised
# in each iteration (2 in every iteration here). Both measures fall after the first iteration, which
# removes most of the ocular energy, and then level off: the active epochs are re-detected on the
# adapted reference in each iteration, so $\Delta$ may even rise slightly, and it does not fall to
# zero (a quarter of the record is active, and the active epochs also hold EEG). In practice the
# iterations are stopped when $\Delta$ stops falling.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [1.2, 1]}, layout="constrained")
im = ax[0].imshow(delta.T, aspect="auto", cmap="viridis", extent=[0.5, num_itr + 0.5, n + 0.5, 0.5])
ax[0].set_xticks(np.arange(1, num_itr + 1))
ax[0].set_yticks(np.arange(1, n + 1))
ax[0].set_yticklabels(names[:n], fontsize=8)
ax[0].set_xlabel("Iteration")
ax[0].set_title(r"$\delta_i$: energy fraction in the active epochs")
fig.colorbar(im, ax=ax[0], label=r"$\delta_i$ (dimensionless)")
ax[1].plot(np.arange(1, num_itr + 1), Delta, "ko-", linewidth=2)
for k in range(num_itr):
    ax[1].annotate(rf"$\hat m_{{eff}}$ = {m_eff[k]}", (k + 1, Delta[k]), textcoords="offset points", xytext=(8, 8))
ax[1].set_xticks(np.arange(1, num_itr + 1))
ax[1].set_xlim(0.7, num_itr + 0.6)
ax[1].set_xlabel("Iteration")
ax[1].set_ylabel(r"$\Delta$ (dimensionless)")
ax[1].set_title(r"$\Delta$ (all channels) and $\hat m_{eff}$")
ax[1].grid(True)
plt.show()
