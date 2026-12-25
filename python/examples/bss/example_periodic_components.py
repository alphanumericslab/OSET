"""Periodic and lagged second-order source separation of a maternal/fetal ECG mixture.

The maternal and fetal ECGs in abdominal recordings are quasi-periodic at two different heart rates. Several
second-order methods use this:

- `pica_matrices` and `calculate_time_lags`: the matrices of periodic component analysis (PiCA), the
  covariance of the samples one beat apart (at the same cardiac phase) and the zero-lag covariance; their
  generalized eigenvalues rate how periodic each component is (1: perfectly periodic);
- `pica_matrices_double_peaks`: the same matrices for two peak trains (maternal and fetal), to find the
  components most periodic at one rate and least at the other;
- `amuse`: the same decomposition with a fixed lag (in samples) instead of the beat-to-beat lag;
- `mica_projectors`: the projectors that map each component back to the channel space (multidimensional
  ICA), so that the maternal subspace can be removed or kept;
- `easi`: an adaptive (sample-by-sample) independent component analysis;
- `deflation_pica_den_wden`: the deflation of the most periodic (maternal) components by wavelet denoising,
  which leaves the fetal ECG in the channels.

The data are the DaISy recording (fetal_ecg_0001): 8 channels, 10 s at 250 Hz, channels 1-5 abdominal and
6-8 thoracic.

What to look for: the PiCA periodicity close to 1 for the few maternal components; the deflated abdominal
channel, where the maternal beats are mostly gone and the fetal beats remain. EASI starts from a random matrix
drawn with randn, which has no NumPy equivalent: its components agree between MATLAB and Python only
statistically, not sample by sample. Try more deflation iterations, or a larger number of denoised
components per iteration. The amplitude units of the recording are not documented (a.u.).

References: R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition using
periodic component analysis", IEEE Trans. Biomed. Eng. 55(8):1935-1940, 2008,
[doi:10.1109/TBME.2008.919714](https://doi.org/10.1109/TBME.2008.919714) (PiCA); L. Tong, V. C. Soon, Y. F.
Huang and R. Liu, "AMUSE: a new blind identification algorithm", IEEE ISCAS 1990, pp. 1784-1787,
[doi:10.1109/ISCAS.1990.111981](https://doi.org/10.1109/ISCAS.1990.111981), and L. Tong, R.-w. Liu, V. C.
Soon and Y.-F. Huang, "Indeterminacy and identifiability of blind identification", IEEE Trans. Circuits Syst.
38(5):499-509, 1991, [doi:10.1109/31.76486](https://doi.org/10.1109/31.76486) (AMUSE); J.-F. Cardoso and
B. H. Laheld, "Equivariant adaptive source separation", IEEE Trans. Signal Process. 44(12):3017-3030, 1996,
[doi:10.1109/78.553476](https://doi.org/10.1109/78.553476) (EASI).

Python twin of matlab/examples/bss/example_periodic_components.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss.deflation import deflation_pica_den_wden
from oset.bss.ica import easi, mica_projectors
from oset.bss.periodic import (
      amuse,
      calculate_time_lags,
      pica,
      pica_matrices,
      pica_matrices_double_peaks,
)
from oset.ecg import peak_det_likelihood
from oset.ecg.phase import phase_calculator, synchronous_phase_samples
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng

# %% [markdown]
# ## Data and R-peaks
# The baseline wander (zero-phase lowpass, 1 Hz cut-off) is removed. The R-peaks are detected by
# `peak_det_likelihood` (the consensus peaks): the maternal ones on the thoracic channel 8, the fetal ones on
# abdominal channel 1 after the removal of the three most maternal PiCA components. `m_peaks` and `f_peaks`
# are the impulse trains of the R-peaks.
# %%
rec = load_sample("fetal_ecg_0001")
fs = rec["fs"]
x = rec["data"] - lp_filter_zero_phase(rec["data"], 1.0 / fs)
t = np.arange(x.shape[1]) / fs
m_idx = np.asarray(peak_det_likelihood(x[7], fs)[2], dtype=int)  # 0-based maternal R-peaks
m_peaks = np.zeros(x.shape[1])
m_peaks[m_idx] = 1
y_m, W_m, A_m = pica(x, m_peaks)
k_maternal = 3  # maternal components removed before the fetal R-peak detection
x_res = x - A_m[:, :k_maternal] @ y_m[:k_maternal]
f_src = x_res[0]
f_idx = np.asarray(peak_det_likelihood(f_src, fs)[2], dtype=int)  # 0-based fetal R-peaks
f_peaks = np.zeros(x.shape[1])
f_peaks[f_idx] = 1
print(f"maternal beats: {len(m_idx)}, heart rate {60 * fs / np.median(np.diff(m_idx)):.0f} bpm")
print(f"fetal beats: {len(f_idx)}, heart rate {60 * fs / np.median(np.diff(f_idx)):.0f} bpm")

# %% [markdown]
# What to look for: a 3-s window of the thoracic channel 8 with the maternal R-peaks (top) and of abdominal
# channel 1 after the removal of the maternal components with the fetal R-peaks (bottom). Every marker sits on
# the positive peak of its beat.
# %%
w3 = t < 3.0
fig, ax = plt.subplots(2, 1, figsize=(14, 5), sharex=True, layout="constrained")
ax[0].plot(t[w3], x[7, w3], "k", lw=0.8)
ax[0].plot(t[m_idx[t[m_idx] < 3]], x[7, m_idx[t[m_idx] < 3]], "o", color="tab:blue", label="maternal R-peaks")
ax[0].set_ylabel("ch 8 (a.u.)")
ax[1].plot(t[w3], f_src[w3], "k", lw=0.8)
ax[1].plot(t[f_idx[t[f_idx] < 3]], f_src[f_idx[t[f_idx] < 3]], "o", color="tab:red", label="fetal R-peaks")
ax[1].set_ylabel("ch 1, maternal removed (a.u.)")
ax[1].set_xlabel("time (s)")
for a in ax:
    a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    a.grid(True)
fig.suptitle("Maternal and fetal R-peaks (peak_det_likelihood), first 3 s")
plt.show()

# %% [markdown]
# ## PiCA matrices and phase-matched lags
# The generalized eigenvalues of the beat-lagged covariance A and the zero-lag covariance B are the
# periodicity of the PiCA components (sorted, largest first). `calculate_time_lags` pairs each sample with the
# sample of the same maternal phase one beat later (here sample 1001, 1-based). With the fetal R-peaks as a
# second train, `pica_matrices_double_peaks` also gives the fetal beat-lagged covariance AA, whose eigenvalues
# relative to B rate the fetal periodicity. The figure shows the PiCA components computed above with the
# maternal R-peaks (`pica`), most periodic first: components 1 and 2 are clean maternal ECGs, while the least
# periodic one (component 8) has no maternal beat left: it holds noise and fetal activity.
# %%
A, B = pica_matrices(x, m_peaks)
periodicity = np.sort(eigh(A, B, eigvals_only=True))[::-1]
print("PiCA periodicity (maternal):", " ".join(f"{v:.3f}" for v in periodicity))
phase_m = phase_calculator(m_peaks)[0]
T0, T1 = calculate_time_lags(m_peaks, phase_m)
k = 1000  # sample 1001 (1-based)
print(f"calculate_time_lags: sample {int(np.ravel(T0)[k]) + 1} has the maternal phase of sample "
      f"{int(np.ravel(T1)[k]) + 1} of the next beat (1-based)")
A2, AA2, B2 = pica_matrices_double_peaks(x, m_peaks, f_peaks)
fetal = np.sort(eigh(AA2, B2, eigvals_only=True))[::-1]
print("PiCA periodicity (fetal):   ", " ".join(f"{v:.3f}" for v in fetal))
shown = [0, 1, 2, x.shape[0] - 1]  # the three most and the least maternal-periodic components
fig, ax = plt.subplots(len(shown), 1, figsize=(14, 2.2 * len(shown)), sharex=True, layout="constrained")
for a, k in zip(ax, shown):
    a.plot(t, y_m[k], lw=0.7, color="tab:gray" if k == x.shape[0] - 1 else "tab:blue")
    a.set_ylabel(f"comp. {k + 1} (a.u.)")
    a.grid(True)
ax[0].set_title("PiCA components with the maternal R-peaks (unit power): maternal ECG first, none in the last")
ax[-1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# What to look for: the periodicity (generalized eigenvalue) of every component, sorted, for the maternal
# beat-to-beat lag (blue) and the fetal one (red). A few components are close to 1 for the maternal rhythm (the
# maternal subspace); fewer reach a high fetal periodicity, since the fetal ECG is weaker.
# %%
kk = np.arange(1, x.shape[0] + 1)
fig, ax = plt.subplots(figsize=(14, 3.6), layout="constrained")
ax.bar(kk - 0.2, periodicity, width=0.4, color="tab:blue", label="maternal R-peaks")
ax.bar(kk + 0.2, fetal, width=0.4, color="tab:red", label="fetal R-peaks")
ax.set_xticks(kk)
ax.set_xlabel("component (sorted by periodicity)")
ax.set_ylabel("periodicity (eigenvalue)")
ax.set_title("PiCA periodicity of the components at the maternal and at the fetal heart rate")
ax.legend(loc="upper right")
ax.grid(True, axis="y")
plt.show()

# %% [markdown]
# ## AMUSE
# AMUSE decomposes the channels with a fixed lag of 3 samples (12 ms at 250 Hz, shorter than a QRS complex):
# the components are sorted by their normalized autocorrelation at that lag, a smoothness measure.
# %%
lag = 3  # samples
y_am, W_am, A_am, lam_am = amuse(x, lag)
print("AMUSE autocorrelations at lag 3:", " ".join(f"{v:.3f}" for v in np.ravel(lam_am)))

# %% [markdown]
# What to look for: the normalized autocorrelation at the 12-ms lag of each AMUSE component, sorted: highest
# for the smoothest components, low or negative for the noisy ones.
# %%
fig, ax = plt.subplots(figsize=(14, 3.2), layout="constrained")
ax.bar(kk, np.ravel(lam_am), color="tab:purple")
ax.set_xticks(kk)
ax.set_xlabel("AMUSE component")
ax.set_ylabel("autocorrelation at lag 3")
ax.set_title("AMUSE ranks the components by smoothness (normalized autocorrelation at 12 ms)")
ax.grid(True, axis="y")
plt.show()

# %% [markdown]
# ## Projectors of the maternal components
# The projectors of the PiCA components sum to the identity; the first one maps the most maternal component
# back to the 8 channels. Its share of the energy of each channel is printed: the maternal component carries
# most of the energy of every channel, except the abdominal channels 1 (about half) and 4.
# %%
P_tilde, P = mica_projectors(A_m)
x_maternal = P_tilde[0] @ x
share = np.sum(x_maternal ** 2, axis=1) / np.sum(x ** 2, axis=1)
print(f"{len(P_tilde)} projectors, sum = identity: {np.allclose(sum(P_tilde), np.eye(x.shape[0]))}")
print("energy share of the first component:", " ".join(f"{v:.2f}" for v in share))

# %% [markdown]
# What to look for: the share of each channel's energy carried by the most maternal PiCA component. It is high
# for most channels, about half for abdominal channel 1 (where the fetal ECG is strongest) and almost zero for
# abdominal channel 4.
# %%
fig, ax = plt.subplots(figsize=(14, 3.2), layout="constrained")
ax.bar(kk, share, color=["tab:green"] * 5 + ["tab:blue"] * 3)
ax.set_xticks(kk, [f"{c}\n{'abd.' if c <= 5 else 'thor.'}" for c in kk])
ax.set_xlabel("channel")
ax.set_ylabel("energy share")
ax.set_ylim(0, 1)
ax.set_title("Energy share of each channel in the projection of the most maternal component")
ax.grid(True, axis="y")
plt.show()

# %% [markdown]
# ## EASI
# EASI runs on the thoracic channels 6-8, normalized by their standard deviation, with the step 0.005 (fast
# enough to converge in a few thousand samples, small enough to stay stable) and the cubic nonlinearity
# (type 1). The 10-s record is repeated three times, so that the adaptation has converged during the last
# pass; the components of the last pass are then nearly uncorrelated (the largest absolute correlation between
# two of them is printed; it is a statistical, not a sample-by-sample, agreement between the languages).
# %%
rng(0)
step = 0.005   # adaptation step
nlin = 1       # cubic nonlinearity
passes = 3     # passes over the record
thoracic = x[5:8]
z = np.tile(thoracic / np.std(thoracic, ddof=1), (1, passes))
y_easi, B_easi, conv = easi(z, 3, step, nlin)
last = np.asarray(y_easi)[:, -x.shape[1]:]
c = np.corrcoef(last)
print(f"EASI: {last.shape[0]} components; largest |correlation| in the last pass: "
      f"{np.max(np.abs(c[np.triu_indices(3, 1)])):.2f}")

# %% [markdown]
# What to look for: (a) the largest absolute correlation between two EASI components over successive 2.5-s
# windows of the three passes (dotted lines: the starts of passes 2 and 3): it drops within the first window
# from the random start, then fluctuates at a low level, since a constant step keeps the algorithm adapting;
# (b) a 2-s window of the three components in the last pass.
# %%
y_all = np.asarray(y_easi)
w_len = round(2.5 * fs)  # samples per window
starts = np.arange(0, y_all.shape[1] - w_len + 1, w_len)
max_corr = []
for s0 in starts:
    cw = np.corrcoef(y_all[:, s0:s0 + w_len])
    max_corr.append(np.max(np.abs(cw[np.triu_indices(3, 1)])))
fig = plt.figure(figsize=(14, 7.2), layout="constrained")
gs = fig.add_gridspec(4, 1)
a0 = fig.add_subplot(gs[0])
a0.plot((starts + w_len / 2) / fs, max_corr, "o-", color="0.3")
for p_ in range(1, passes):
    a0.axvline(p_ * x.shape[1] / fs, color="k", ls=":")
a0.set_xlabel("time over the three passes (s)")
a0.set_ylabel("largest |correlation|")
a0.set_ylim(0, 1)
a0.set_title("(a) EASI convergence: correlation between the components over 2.5-s windows")
a0.grid(True)
w2 = t < 2.0
for i in range(3):
    a = fig.add_subplot(gs[i + 1])
    a.plot(t[w2], last[i, w2], lw=0.8)
    a.set_ylabel(f"EASI {i + 1} (a.u.)")
    a.grid(True)
    if i == 0:
        a.set_title("(b) The EASI components in the last pass, first 2 s")
a.set_xlabel("time in the record (s)")
plt.show()

# %% [markdown]
# The thoracic channels are dominated by the maternal ECG, whose cardiac dipole spans all three of them: the
# EASI components are three nearly uncorrelated projections of the maternal beats, each with its own QRS
# morphology, rather than separate maternal and fetal sources.

# %% [markdown]
# ## Deflation by wavelet denoising
# Two iterations; at each one the most periodic component (pairs of samples of equal maternal phase from
# `synchronous_phase_samples`) is denoised by wavelets (Stein's unbiased risk threshold 'rigrsure', soft
# thresholding, level-dependent noise rescaling 'mln', 4 levels, Coiflet 5): the denoised version is its
# maternal ECG part, which is subtracted. The figure shows the three steps on abdominal channel 1: the
# recording, the part removed (the maternal ECG) and what remains, with the fetal R-peaks marked: the fetal
# beats are now the main waves, with small residues of the maternal QRS complexes (more iterations reduce
# them).
# %%
T0s, T1s = synchronous_phase_samples(m_peaks)
iterations, denoised = 2, 1
y_wden, crit = deflation_pica_den_wden(x, iterations, denoised, T0s, T1s, "rigrsure", "s", "mln", 4, "coif5")
print("periodicity criterion per iteration:", " ".join(f"{v:.3f}" for v in np.ravel(crit)))
ch = 0  # abdominal channel 1
fig, ax = plt.subplots(3, 2, figsize=(14, 7.2), sharex="col", layout="constrained", width_ratios=[2.5, 1])
z2 = (t >= 4.0) & (t < 6.0)  # a 2-s zoom
f_in = f_idx[(t[f_idx] >= 4.0) & (t[f_idx] < 6.0)]
for c, msk in enumerate((slice(None), z2)):
    ax[0, c].plot(t[msk], x[ch, msk], lw=0.7, color="k")
    ax[1, c].plot(t[msk], x[ch, msk] - y_wden[ch, msk], lw=0.7, color="tab:blue")
    ax[2, c].plot(t[msk], y_wden[ch, msk], lw=0.7, color="tab:green")
    fi = f_idx if c == 0 else f_in
    ax[2, c].plot(t[fi], y_wden[ch, fi], "r.", ms=8)
ax[0, 0].set_title("Abdominal channel 1: maternal and fetal ECG")
ax[1, 0].set_title("Removed by the deflation: the maternal ECG")
ax[2, 0].set_title("After the deflation: the fetal ECG (red dots: fetal R-peaks), with small maternal QRS residues")
ax[0, 1].set_title("2-s zoom (4-6 s)")
for a in ax.flat:
    a.grid(True)
for a in ax[:, 0]:
    a.set_ylabel("ch 1 (a.u.)")
ax[-1, 0].set_xlabel("time (s)")
ax[-1, 1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# The maternal beats are removed except for small residues of their QRS complexes; the fetal beats, marked by
# their R-peaks, are now the main waves of the channel.
