"""Synthetic maternal-fetal ECG mixtures by random projections of maternal and fetal dipoles, with
real ECG noises; ICA (JADE) of the mixtures and the fetal subspace rebuilt from ranked components.

Synthetic maternal-fetal mixtures for the evaluation of fetal ECG extraction (Sameni et al., 2007;
Sameni & Clifford, 2010): maternal and fetal VCGs (`vcg_gen_direct_sum`) are projected on the
channels by random matrices with a prescribed minimum angle between their column spaces
(`random_mat_max_col_space_ang`), and real noise records of the MIT-BIH Noise Stress Test Database
(baseline wander, electrode movement, muscle artifacts; Moody et al., 1984) are added at given
signal-to-interference and signal-to-noise ratios. ICA (JADE; Cardoso & Souloumiac, 1993) is
applied to each mixture; the independent components (ICs) are ranked by their similarity to the
true fetal dipole, and the fetal ECG is rebuilt from the k best-ranked ICs. The normalized MSE of
the rebuilt fetal ECG versus k measures how well ICA isolated the fetal subspace: MSE < 1 means the
estimate is better than no estimate at all (MSE = 1 for a zero estimate).

Units: the dipole parameters of these legacy models have no physical unit, and the mixtures are
scaled to the requested power ratios, so all amplitudes are in arbitrary units (a.u.).

Three scenarios: (1) 8 channels with real noise, fetal ECG 10 dB below the maternal ECG; (2) 8
channels, fetal ECG 30 dB below the maternal ECG, a three-source structured noise and white noise;
(3) 10 channels with the VCG parameter sets of `datasets/ecg-parameters-dataset`, with and without
a highpass filter.

What to look for: the fetal beats (2.4 Hz) among the maternal beats (1 Hz) in the mixtures; in
scenario 1 two or three ICs carry the fetal ECG and the MSE is lowest around k = 3 (the dimension of
the fetal dipole); in scenario 2 ICA fails (the MSE never goes below 1), and a sweep shows that the
white noise is what defeats it; in scenario 3 the outcome depends on the random mixing, and the
highpass filter gives cleaner fetal ICs.

Python and MATLAB draw the same uniform random numbers but different Gaussian ones, so the two
versions of this example give different realizations of the mixing matrices and of the white noise:
the printed numbers and the figures differ in detail, not in their conclusions. The titles of the
figures of the ICs give the number of fetal ICs found in each realization.

References: R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi, "Multichannel ECG and noise
modeling: application to maternal and fetal ECG signals," EURASIP J. Adv. Signal Process.,
2007:043407, doi:10.1155/2007/43407. R. Sameni and G. D. Clifford, "A review of fetal ECG signal
processing issues and promising directions," Open Pacing Electrophysiol. Ther. J., 3:4-20, 2010,
doi:10.2174/1876536X01003010004. J.-F. Cardoso and A. Souloumiac, "Blind beamforming for
non-Gaussian signals," IEE Proc. F, 140(6):362-370, 1993, doi:10.1049/ip-f-2.1993.0054. G. B. Moody,
W. E. Muldrow and R. G. Mark, "A noise stress test for arrhythmia detectors," Computers in
Cardiology, 11:381-384, 1984 (https://physionet.org/content/nstdb/1.0.0/).

Python twin of matlab/examples/modeling/example_fecg_mecg_dipole_mixtures.m (three scenarios).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # _fetal_maternal helper
from _fetal_maternal import F_ALPHA, F_B, F_THETA, M_ALPHA, M_B, M_THETA, ecg_params_vcg, stack

from oset._compat import rand, randn
from oset.bss import jade_r
from oset.ecg import vcg_gen_direct_sum
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.linear_algebra import random_mat_max_col_space_ang
from oset.generic.noise import biosignal_noise_gen
from oset.plot import plot_multichannel_data

# %% [markdown]
# ## Maternal and fetal dipole models
# The maternal heart rate is 1 Hz (60 bpm) and the fetal heart rate 2.4 Hz (144 bpm). The function
# `mixture_and_ica` scales the maternal ECG and the noises to the requested power ratios (dB,
# relative to the power of the fetal ECG over all channels), runs JADE, ranks the ICs by the
# residual e of their least-squares fit by the true fetal dipole (the ICs have unit variance: e
# close to 0 for a fetal IC, about 1 for an IC unrelated to the fetus, above 1 when the IC also has a
# nonzero mean), and rebuilds the fetal ECG of the channels from the k best-ranked ICs,
# k = 1, ..., channels. The ICs with e < `e_fetal` = 0.5 (at least half explained by the fetal
# dipole) are called fetal ICs and drawn in red.
# %%
F_m, teta0_m, F_f, teta0_f = 1.001, np.pi / 3.1, 2.4, -np.pi / 2
e_fetal = 0.5  # fit residual below which an IC is called fetal (drawn in red)
w = [1, 1, 1]  # weights of the baseline wander, electrode movement and muscle artifact noises
# the last argument of the real noise modes of biosignal_noise_gen is the 0-based start sample (MATLAB: 1-based)


def ica_rank(x, xf, ref):
    """JADE of the mixture x; the ICs ranked by the residual e of their least-squares fit by the
    reference dipole ref (most fetal-like first), and the normalized MSE of the fetal part xf of the
    channels rebuilt from the k best-ranked ICs (k = 1, ..., channels)."""
    W = jade_r(x)
    Ainv = np.linalg.pinv(W)
    s0 = W @ x
    wopt = (s0 @ ref.T) @ np.linalg.pinv(ref @ ref.T)
    e = np.mean((s0 - wopt @ ref) ** 2, axis=1)
    I = np.argsort(e, kind="stable")
    MSE = np.array([np.sum((xf - Ainv[:, I[:k]] @ s0[I[:k]]) ** 2) / np.sum(xf ** 2) for k in range(1, len(x) + 1)])
    return s0, I, e, MSE


def mixture_and_ica(A, B, DIP_m, DIP_f, noises, ratios):
    """The mixture at the given SIR and SNRs (dB, relative to the fetal power), its maternal, fetal
    and noise parts, and the outputs of ica_rank."""
    xm, xf, ref = A @ stack(DIP_m), B @ stack(DIP_f), stack(DIP_f)
    xfpower = np.sum(xf ** 2)
    xm = np.sqrt(xfpower / np.sum(xm ** 2) / 10 ** (ratios[0] / 10)) * xm
    xn = np.zeros_like(xf)
    for n, r in zip(noises, ratios[1:]):
        xn = xn + np.sqrt(xfpower / np.sum(n ** 2) / 10 ** (r / 10)) * n
    x = xm + xf + xn
    return (x, xm, xf, xn) + ica_rank(x, xf, ref)


def plot_ranked_ics(s, I, e, e_max, fs, tw, title):
    """The ICs s in the order I (most fetal-like first) over the time window tw (s); the ICs with a
    fit residual e < e_max (the fetal ICs) in red, the others in gray; each panel labelled with its
    rank, IC number and e; the number of fetal ICs is added to the title."""
    t = np.arange(s.shape[1]) / fs
    keep = (t >= tw[0]) & (t <= tw[1])
    fig, ax = plt.subplots(len(I), 1, figsize=(14, 1.3 * len(I) + 1), sharex=True, layout="constrained")
    for r, i in enumerate(I):
        ax[r].plot(t[keep], s[i, keep], "r" if e[i] < e_max else "0.45", lw=1)
        ax[r].set_ylabel(f"rank {r + 1}\nIC {i + 1}", rotation=0, ha="right", va="center", fontsize=9)
        ax[r].text(1.005, 0.5, f"e = {e[i]:.2f}", transform=ax[r].transAxes, va="center", fontsize=9)
        ax[r].grid(True)
    ax[-1].set_xlabel("Time (s)")
    ax[-1].set_xlim(tw)
    fig.suptitle(f"{title}: {np.sum(e < e_max)} fetal IC(s) in red (e < {e_max})", fontsize=13)
    return fig


# %% [markdown]
# ## Scenario 1: real noise
# 8 channels; the fetal ECG is 10 dB below the maternal ECG (SIR -10 dB) and 30 dB above the real
# noise (SNR 30 dB); the minimum angle between the maternal and fetal subspaces is 5 degrees.
# %%
# Scenario 1
fs, N, dim = 500, 10000, 8
noise = np.vstack([np.ravel(biosignal_noise_gen(5, 1, 0, N, fs, w, max((i % 8) * 1000, 1) - 1)) for i in range(1, dim + 1)])
noise = np.diag(rand(dim, 1).ravel()) @ noise
DIP_m = vcg_gen_direct_sum(N, fs, F_m, M_ALPHA, M_B, M_THETA, teta0_m)[0]
DIP_f = vcg_gen_direct_sum(N, fs, F_f, F_ALPHA, F_B, F_THETA, teta0_f)[0]
A, B = random_mat_max_col_space_ang(5, dim, 3, 0)[:2]
x1, xm1, xf1, xn1, s1, I1, e1, MSE1 = mixture_and_ica(A, B, DIP_m, DIP_f, [noise], [-10, 30])
fs1 = fs

# %% [markdown]
# ### The mixtures
# The 8 channels of scenario 1, first 5 s.
#
# What to look for: the maternal beats (one per second, with wide T waves) and the narrow fetal QRS
# complexes (2.4 per second), visible in every channel at this SIR.
# %%
plot_multichannel_data(x1, 8, "b", fs1, "Scenario 1: the 8 mixtures (a.u.) are dominated by the maternal ECG", [0, 5])
plt.show()

# %% [markdown]
# *The maternal ECG is 10 dB stronger than the fetal ECG over all channels, mostly through its wide
# QRS complexes and T waves; the fetal QRS complexes are narrow spikes of comparable height.*
#
# ### What one channel is made of
# The channel with the largest fetal-to-maternal power ratio, over 3 s: the mixture and its three
# parts (maternal ECG, fetal ECG, noise), which are known in a simulation.
#
# What to look for: the fetal beats (red) ride on the maternal ECG (blue); where a fetal and a
# maternal beat coincide the mixture is their sum; the noise (gray) is small
# (30 dB below the fetal ECG).
# %%
ch = int(np.argmax(np.sum(xf1 ** 2, axis=1) / np.sum(xm1 ** 2, axis=1)))
sir_ch = 10 * np.log10(np.sum(xf1[ch] ** 2) / np.sum(xm1[ch] ** 2))
print(f"channel {ch + 1}: fetal-to-maternal power ratio {sir_ch:.1f} dB")
t1 = np.arange(N) / fs1
win = t1 <= 3
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t1[win], x1[ch, win], "k", lw=2.2, label="mixture")
ax.plot(t1[win], xm1[ch, win], "b", lw=1, label="maternal ECG")
ax.plot(t1[win], xf1[ch, win], "r", lw=1, label="fetal ECG")
ax.plot(t1[win], xn1[ch, win], "0.5", lw=1, label="noise")
ax.set_xlim(0, 3)
ax.set_xlabel("Time (s)")
ax.set_ylabel("amplitude (a.u.)")
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1))
ax.set_title(f"Scenario 1, channel {ch + 1}: the mixture is the sum of the maternal ECG, the fetal ECG and the noise")
plt.show()

# %% [markdown]
# *In a simulation the ground truth is known, which is what makes these mixtures useful to benchmark
# fetal ECG extraction: any estimate can be compared with the red trace.*
#
# ### The independent components, ranked by their similarity to the fetal dipole
# The 8 ICs of scenario 1 over 2 s, sorted by the residual e of their fit by the true fetal dipole
# (rank 1: the most fetal-like, e on the right); the fetal ICs (e < 0.5) are in red. The sign and
# scale of an IC are arbitrary.
#
# What to look for: two or three fetal ICs (the fetal dipole has three dimensions, but its weakest
# one may be spread over several ICs) with the fetal beats (2.4 per second) and no maternal beat; the
# gray ICs are maternal (one beat per second) or noise.
# %%
print("scenario 1: e of the ranked ICs:", np.round(e1[I1], 3))
plot_ranked_ics(s1, I1, e1, e_fetal, fs1, [0, 2], "Scenario 1, ranked ICs")
plt.show()

# %% [markdown]
# *ICA has gathered the fetal ECG in a few ICs, without the maternal beats; the remaining ICs are
# maternal or noise.*
#
# ## Scenario 2: structured noise
# 8 channels; the fetal ECG (a modified fetal dipole, with weaker x and z coordinates) is 30 dB below
# the maternal ECG (SIR -30 dB), 20 dB below a structured noise made of three real noise sources
# (baseline wander, electrode movement, muscle artifacts) mixed into the 8 channels (SNR -20 dB), and
# 5 dB above a white noise (SNR 5 dB) independent in each channel.
# %%
# Scenario 2
fs, N = 400, 4000
alphai_f2 = {k: list(v) for k, v in F_ALPHA.items()}
alphai_f2["x"][4] = 0.03
alphai_f2["z"][0] = alphai_f2["z"][4] = -0.01
v = np.vstack([np.ravel(biosignal_noise_gen(5, 1, 0, N, fs, wk, 0)) for wk in ([1, 0, 0], [0, 1, 0], [0, 0, 1])])
noise = randn(dim, 3) @ v
noise2 = randn(dim, N)
DIP_m = vcg_gen_direct_sum(N, fs, F_m, M_ALPHA, M_B, M_THETA, teta0_m)[0]
DIP_f = vcg_gen_direct_sum(N, fs, F_f, alphai_f2, F_B, F_THETA, teta0_f)[0]
A = None
while A is None:
    A, B = random_mat_max_col_space_ang(10, dim, 3, 0)[:2]
x2, xm2, xf2, xn2, s2, I2, e2, MSE2 = mixture_and_ica(A, B, DIP_m, DIP_f, [noise, noise2], [-30, -20, 5])
fs2 = fs

# %% [markdown]
# ### The noise sources and the mixtures
# The three real noise sources (unit power, before mixing) and the 8 mixtures, first 5 s.
#
# What to look for: the slow baseline wander, the electrode movement and the broadband muscle
# artifact; in the mixtures the maternal ECG and the noise, but no visible fetal beat.
# %%
plot_multichannel_data(v, 3, "m", fs2, "Scenario 2: the three real noise sources (a.u.): baseline wander, electrode movement, muscle artifact", [0, 5])
plot_multichannel_data(x2, 8, "b", fs2, "Scenario 2: the 8 mixtures (a.u.): maternal ECG and noise, the fetal ECG is 30 dB below", [0, 5])
plt.show()

# %% [markdown]
# *The fetal ECG cannot be seen in any channel: it is 1000 times weaker than the maternal ECG in
# power.*
#
# ### The independent components
# The 8 ICs of scenario 2 over 2 s, ranked as in scenario 1.
#
# What to look for: no fetal IC (no red trace): e is close to 1 for all ICs; the best-ranked IC at
# most shows faint fetal spikes buried in white noise, the others are maternal or noise.
# %%
print("scenario 2: e of the ranked ICs:", np.round(e2[I2], 3))
plot_ranked_ics(s2, I2, e2, e_fetal, fs2, [0, 2], "Scenario 2, ranked ICs")
plt.show()

# %% [markdown]
# *ICA fails in scenario 2: the fetal ECG is spread over ICs dominated by the white noise.*
#
# ### Why scenario 2 fails: the white noise
# The same scenario 2 (same mixing matrices and noise records), with the white noise at increasing
# SNRs (5 to 40 dB, relative to the fetal ECG) and without it; the smallest MSE over k for each.
#
# What to look for: the smallest MSE goes below 1 once the white noise is 10 to 15 dB or more below
# the fetal ECG, and approaches its value without white noise (about 0.3) at 35-40 dB; without the
# white noise, neither the maternal ECG 30 dB above the fetal ECG nor the structured noise 20 dB above
# it prevents a partial separation.
# %%
snr_white = np.array([5, 10, 15, 20, 25, 30, 35, 40])
min_mse = np.array([mixture_and_ica(A, B, DIP_m, DIP_f, [noise, noise2], [-30, -20, sw])[-1].min() for sw in snr_white])
min_mse_no_white = mixture_and_ica(A, B, DIP_m, DIP_f, [noise], [-30, -20])[-1].min()
print("scenario 2, white-noise SNR (dB):", snr_white, "\n  min MSE over k:", np.round(min_mse, 3),
      f"\n  without the white noise: {min_mse_no_white:.3f}")
fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
ax.semilogy(snr_white, min_mse, "ko-", label="with white noise")
ax.axhline(min_mse_no_white, color="g", ls="--", label="without white noise")
ax.axhline(1, color="r", ls=":", label="MSE = 1 (zero estimate)")
ax.set_xlabel("SNR of the white noise relative to the fetal ECG (dB)")
ax.set_ylabel("smallest normalized MSE over k")
ax.grid(True, which="both")
ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1))
ax.set_title("Scenario 2: the white noise, not the maternal ECG, defeats ICA")
plt.show()

# %% [markdown]
# *ICA (JADE) assumes as many sources as channels and no additive noise; the white noise, independent
# in all 8 channels, breaks this model, and at the level of scenario 2 (5 dB) the weak fetal ECG is
# lost in it. Scenario 2 is kept as a failure case; its fetal ECG is recoverable only with a much
# smaller white noise. Even then the smallest MSE (about 0.3) is far from that of scenario 1.*
#
# ## Scenario 3: the parameter sets of the ECG parameters dataset
# 10 channels; maternal and fetal dipoles from `datasets/ecg-parameters-dataset`; the fetal ECG is
# 10 dB below the maternal ECG and 20 dB below the real noise (SNR -20 dB); minimum angle of 40
# degrees between the maternal and fetal subspaces. ICA is applied to the raw mixtures and to the
# highpass filtered mixtures (a zero-phase lowpass at 0.7 Hz subtracted, which removes the baseline
# wander); the ICs of the highpass mixtures are ranked against the highpass filtered fetal dipole.
# %%
# Scenario 3: the VCG parameter sets of datasets/ecg-parameters-dataset
fs, N, dim = 500, 10000, 10
am, bm, tm = ecg_params_vcg("params_02000")  # maternal VCG (datasets/ecg-parameters-dataset)
af, bf, tf = ecg_params_vcg("params_02001")  # fetal VCG
noise = np.vstack([np.ravel(biosignal_noise_gen(5, 1, 0, N, fs, w, max((i % 8) * 1000, 1) - 1)) for i in range(1, dim + 1)])
noise = np.diag(rand(dim, 1).ravel()) @ noise
DIP_m = vcg_gen_direct_sum(N, fs, F_m, am, bm, tm, np.pi / 3.1)[0]
DIP_f = vcg_gen_direct_sum(N, fs, F_f, af, bf, tf, np.pi / 3.1)[0]
A, B = random_mat_max_col_space_ang(40, dim, 3, 1)[:2]
x3, xm3, xf3, xn3, s3, I3, e3, MSE3 = mixture_and_ica(A, B, DIP_m, DIP_f, [noise], [-10, -20])
fs3 = fs
y3 = x3 - lp_filter_zero_phase(x3, 0.7 / fs3)
ref3 = stack(DIP_f)
s3_highpass, I3h, e3h, MSE3h = ica_rank(y3, xf3 - lp_filter_zero_phase(xf3, 0.7 / fs3),
                                        ref3 - lp_filter_zero_phase(ref3, 0.7 / fs3))

# %% [markdown]
# ### The mixtures and the independent components
# The 10 mixtures (first 5 s), and the ranked ICs of the raw and of the highpass mixtures (2 s).
#
# What to look for: the noise dominates the raw mixtures (fetal and maternal beats are barely
# visible); the best-ranked ICs show the fetal QRS complexes, with a smaller residual e (less noise)
# after the highpass filter; how many of them pass `e_fetal` depends on the realization (see the
# titles).
# %%
plot_multichannel_data(x3, 10, "b", fs3, "Scenario 3: the 10 mixtures (a.u.) are dominated by the noise", [0, 5])
print("scenario 3: e of the ranked ICs, raw:", np.round(e3[I3], 3), "\n  highpass:", np.round(e3h[I3h], 3))
plot_ranked_ics(s3, I3, e3, e_fetal, fs3, [0, 2], "Scenario 3, ranked ICs of the raw mixtures")
plot_ranked_ics(s3_highpass, I3h, e3h, e_fetal, fs3, [0, 2], "Scenario 3, ranked ICs of the highpass mixtures")
plt.show()

# %% [markdown]
# *The noise of scenario 3 is 20 dB above the fetal ECG and different in each of the 10 channels
# (10 noise sources plus 6 cardiac ones in 10 channels: more sources than channels), so whether ICA
# isolates the fetal ECG depends on the random mixing matrices and noise gains. Removing the baseline
# wander before ICA lowers the noise and gives cleaner fetal ICs; the MSE below tells how much of the
# fetal ECG they hold.*
#
# ## Results: the MSE of the rebuilt fetal ECG versus the number of ICs
# The normalized MSE of the fetal ECG rebuilt from the k best-ranked ICs, k = 1, ..., channels, for
# the four separations (log scale); the dotted line marks k = 3 (the dimension of the fetal dipole)
# and the dashed line MSE = 1 (the MSE of a zero estimate).
#
# What to look for: scenario 1 drops to its minimum around k = 3 (possibly a plateau over a few k)
# and then rises: each further IC adds a maternal or noise component to the estimate, and with all
# k = 8 ICs the "estimate" is the whole mixture, whose MSE is the power of the maternal ECG plus the
# noise relative to the fetal ECG (10^(10/10) + 10^(-30/10), about 10). Scenario 2 stays above 1 for every k; scenario 3 depends on
# the realization, and its highpass curve lies below its raw curve.
# %%
for name, m in (("scenario 1", MSE1), ("scenario 2", MSE2), ("scenario 3, raw", MSE3), ("scenario 3, highpass", MSE3h)):
    print(f"{name}: MSE = {np.round(m, 3)}, minimum {m.min():.3f} at k = {np.argmin(m) + 1}")
fig, ax = plt.subplots(figsize=(12, 5), layout="constrained")
for m, style, lbl in ((MSE1, "bo-", "scenario 1 (8 channels, SIR -10 dB)"),
                      (MSE2, "rs-", "scenario 2 (8 channels, SIR -30 dB)"),
                      (MSE3, "g^-", "scenario 3, raw (10 channels)"),
                      (MSE3h, "mv--", "scenario 3, highpass (10 channels)")):
    ax.semilogy(np.arange(1, len(m) + 1), m, style, label=lbl)
ax.axvline(3, color="k", ls=":", lw=1, label="k = 3 (fetal dipole dimension)")
ax.axhline(1, color="k", ls="--", lw=1, label="MSE = 1 (zero estimate)")
ax.set_xlabel("number k of best-ranked ICs used")
ax.set_ylabel("normalized MSE of the rebuilt fetal ECG")
ax.grid(True, which="both")
ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1))
ax.set_title(f"Scenario 1 rebuilds the fetal ECG best (minimum MSE {MSE1.min():.3f} at k = {np.argmin(MSE1) + 1}); "
             "scenario 2 never goes below 1")
plt.show()

# %% [markdown]
# *The MSE curve is a direct measure of how well ICA isolated the fetal subspace: a clear minimum
# below 1 near k = 3 (scenario 1) means a few ICs hold the fetal ECG and little else; a curve at or
# above 1 (scenario 2) means the separation failed, which a fetal ECG extraction method must
# then solve by other means (e.g. maternal ECG cancellation before ICA, or more channels).*
