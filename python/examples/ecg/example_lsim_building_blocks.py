"""The building blocks of LSIM-Deli: latent structure influence models, fuzzy c-means and the long-record delineator.

LSIM-Deli (`ecg_delineate_lsim`, Sajjad Karimi and Reza Sameni; see docs/lsim-deli/README.md) groups the beats
into morphology clusters with fuzzy c-means (`fuzzy_c_means`), computes two features around each wave (a
difference feature and a local standard deviation), and decodes the transition between the isoelectric and the
active part of the wave with a two-channel latent structure influence model (LSIM): a network of coupled hidden
Markov models, one per feature channel, whose states influence each other through coupling coefficients.

This example opens the box on a toy two-channel signal, then runs the pieces on a real ECG:

1. an LSIM with two states per channel is trained by expectation-maximization (`em_lsim`);
2. it is converted into its equivalent hidden Markov model on the joint states (`im_para_eqhmm`, which builds
   the Cartesian product of the channel states with `chmm_cartesian_product`);
3. the most likely joint state sequence is decoded with the Viterbi algorithm (`viterbi_chmm`); the emission
   probabilities are those of Gaussian mixture models, `gmm_pdf_fast` (diagonal covariances) or `gmm_pdf` (full
   covariances);
4. `lsim_fit_detect` runs these steps for every beat, as the delineator does;
5. on sample record ecg_0005 (QT Database, 250 Hz), the beats are clustered with `fuzzy_c_means` and the record is
   delineated with `ecg_delineate_lsim_long`, the variant for long recordings (Holter, exercise and stress tests),
   which adds a prior on the QT/RR relation, and compared with the manual annotations of the record.

What to look for: the log-likelihood that increases over the EM iterations, the decoded states that switch at the
transition of the toy signal (sample 16), the identical emission probabilities of `gmm_pdf_fast` and `gmm_pdf`, the
fiducial points of the long-record delineator against the experts, and the morphology clusters of the beats. What
to try: move the transition of the toy signal, change the number of morphology clusters, or compare
`ecg_delineate_lsim_long` with `ecg_delineate_lsim` beat by beat.

The random draws (the toy signal and the fuzzy c-means initialization) are uniform draws after rng(0), the same in
MATLAB and Python, so both versions print the same numbers.

References: S. Karimi and M. B. Shamsollahi, "Tractable maximum likelihood estimation for latent structure
influence models with applications to EEG & ECoG processing," IEEE Trans. Pattern Anal. Mach. Intell.,
45(8):10466-10477, 2023, doi:10.1109/TPAMI.2023.3244130 (the LSIM); LSIM-Deli by S. Karimi and R. Sameni, 2024
(docs/lsim-deli/README.md). J. C. Bezdek, R. Ehrlich and W. Full, "FCM: the fuzzy c-means clustering algorithm,"
Comput. Geosci., 10(2-3):191-203, 1984, doi:10.1016/0098-3004(84)90020-7. P. Laguna, R. G. Mark, A. Goldberger
and G. B. Moody, "A database for evaluation of algorithms for measurement of QT and other waveform intervals in
the ECG," Computers in Cardiology 1997, pp. 673-676, doi:10.1109/CIC.1997.648140. P. de Chazal, M. O'Dwyer and
R. B. Reilly, "Automatic classification of heartbeats using ECG morphology and heartbeat interval features,"
IEEE Trans. Biomed. Eng., 51(7):1196-1206, 2004, doi:10.1109/TBME.2004.827359.

Python twin of matlab/examples/ecg/example_lsim_building_blocks.m.
"""
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.delineation import ecg_delineate_lsim_long, lsim_fit_detect
from oset.generic.filters import baseline_sliding_window_twice
from oset.generic.machine_learning import (
    chmm_cartesian_product,
    em_lsim,
    fuzzy_c_means,
    gmm_pdf,
    gmm_pdf_fast,
    im_para_eqhmm,
    viterbi_chmm,
)
from oset.generic.random import rng

# The LSIM training (em_lsim) divides by the filtered probabilities of the states, some of which are
# zero on some beats (0/0); numpy's RuntimeWarnings of these divisions are not shown here.
warnings.filterwarnings("ignore", "invalid value encountered in divide", RuntimeWarning,
                        r"oset\.generic\.machine_learning\.em_lsim")

# %% [markdown]
# ## A toy two-channel signal
# Two features (arbitrary units) switch from an isoelectric to an active state after sample 15 (of 40): a
# difference feature d (0 to 0.1, then 1 to 2) and a standard deviation feature s (0 to 0.2, then 2 to 3), drawn
# uniformly after rng(0). The figure shows the two features and the true transition (dashed): the model must find
# this switch without being told where it is.
# %%
rng(0)  # MATLAB's default random state: the same draws in MATLAB and Python
n_iso, n_act = 15, 25  # samples of the isoelectric and active parts
d = np.r_[0.1 * rand(1, n_iso).ravel(), 1 + rand(1, n_act).ravel()]
s = np.r_[0.2 * rand(1, n_iso).ravel(), 2 + rand(1, n_act).ravel()]
n = np.arange(1, len(d) + 1)  # 1-based sample numbers, as in MATLAB
plt.figure(figsize=(14, 3.5))
plt.plot(n, d, ".-", label="d (difference feature)")
plt.plot(n, s, ".-", label="s (standard deviation feature)")
plt.axvline(n_iso + 0.5, color="k", ls="--", label="true transition")
plt.xlabel("sample")
plt.ylabel("feature (arbitrary units)")
plt.legend(loc="upper left")
plt.title("Toy features: isoelectric for 15 samples, then active")
plt.tight_layout()

# %% [markdown]
# ## Training an LSIM by expectation-maximization
# Two states per channel (isoelectric, active), one Gaussian per state, a left-to-right model (a state can only
# move forward: tr is upper triangular) and five EM iterations, enough for this simple signal. The initial model
# gives each state a mean and a variance close to those of the toy features, so that the states keep their
# meaning (state 1 isoelectric, state 2 active).
# %%
tr = np.array([[0.9, 0.1], [0.0, 1.0]])  # initial transitions: stay with probability 0.9, then active
init = {"transition_matrices_IM_cell": [[tr, tr], [tr, tr]],
        "pi_0_lsim": [np.array([1.0, 0.0]), np.array([1.0, 0.0])],  # start in the isoelectric state
        "coupling_tetha_IM": np.full((2, 2), 0.5),  # equal influence of both channels
        "gmm_para_lsim": [[{"P": np.array([1.0]), "sigma": [np.array([v])], "mu": [np.array([m])]}
                           for m, v in ((0.05, 0.01), (1.5, 0.1))],  # d: (mean, variance) per state
                          [{"P": np.array([1.0]), "sigma": [np.array([v])], "mu": [np.array([m])]}
                           for m, v in ((0.1, 0.01), (2.5, 0.1))]]}  # s: (mean, variance) per state
extra = {"sigma_diag": 1, "plot": 0, "check_convergence": 1, "left2right": 1}
max_iterations = 5
pi0, coupling, trans, gmm, AIC, loglik, BIC, _ = em_lsim([[d[None]], [s[None]]], [2, 2], [1, 1], max_iterations,
                                                         extra, init)
print("log-likelihood per EM iteration:", " ".join(f"{v:.2f}" for v in np.ravel(loglik)))
print("coupling coefficients:", " ".join(f"{v:.3f}" for v in np.ravel(coupling, order="F")))

# %% [markdown]
# ## The equivalent HMM and the Viterbi decoding
# The LSIM is equivalent to one HMM whose states are the pairs of channel states (2 x 2 = 4 joint states).
# `im_para_eqhmm` builds it; `chmm_cartesian_product` gives the same transition matrix from the coupled HMM.
# `viterbi_chmm` decodes the joint states: 1 is (isoelectric, isoelectric) and 4 is (active, active). The figure
# shows the decoded state sequence: it jumps from 1 to 4 exactly at the true transition, without passing through
# the mixed states 2 and 3, because both channels switch together.
# %%
pe, ce, te, ge, index_matrix, pi_chmm, trans_chmm, gmm_chmm = im_para_eqhmm(pi0, gmm, coupling, trans)
print("channel states of the joint states 1 to 4:\n", index_matrix)
te_product = chmm_cartesian_product(pi_chmm, trans_chmm, gmm_chmm)[2][0]
print("same transition matrix from chmm_cartesian_product:", np.allclose(te_product, te[0]))
_, X = viterbi_chmm(pe, ce, te, ge, [np.vstack([d, s])])
states = np.ravel(X[0]).astype(int)
print("decoded joint states:", " ".join(str(v) for v in states))
print("first active sample (1-based):", int(np.argmax(states == 4)) + 1)
plt.figure(figsize=(14, 3))
plt.step(n, states, where="mid", color="C2", label="decoded joint state")
plt.axvline(n_iso + 0.5, color="k", ls="--", label="true transition")
plt.yticks([1, 2, 3, 4], ["1 (iso, iso)", "2 (iso, act)", "3 (act, iso)", "4 (act, act)"])
plt.xlabel("sample")
plt.ylabel("joint state")
plt.legend(loc="center right")
plt.title("Viterbi decoding: both channels switch to active at sample 16")
plt.tight_layout()

# %% [markdown]
# ## Emission probabilities: diagonal and full covariances
# The probability of each observation in each joint state, from the Gaussians of the equivalent HMM: with
# diagonal covariances (`gmm_pdf_fast`) and with the same covariances given as full matrices (`gmm_pdf`).
# %%
n_states = 4
P_all = np.ones((1, n_states, 1))  # one Gaussian per state, weight 1
mu = np.stack([np.r_[st["mu"][0]] for st in ge[0]], axis=1)[:, :, None]  # 2 dimensions x 4 states
var = np.stack([np.r_[st["sigma"][0]] for st in ge[0]], axis=1)[:, :, None]
full = np.zeros((2, 2, n_states, 1))
for k in range(n_states):
    full[:, :, k, 0] = np.diag(var[:, k, 0])
obs = np.vstack([d, s])
p_fast = gmm_pdf_fast(P_all, mu, var, obs, [n_states], [0, 2], [1])[0]
p_full = gmm_pdf(P_all, mu, full, obs, [n_states], [0, 2], [1])[0]
print("gmm_pdf_fast == gmm_pdf:", np.allclose(p_fast, p_full))
print("most likely state of samples 1, 15, 16, 40:", " ".join(str(int(np.argmax(p_fast[:, j])) + 1)
                                                             for j in (0, 14, 15, 39)))

# %% [markdown]
# ## lsim_fit_detect: one model for a set of beats
# The delineator trains one LSIM on all the beats of a cluster and decodes every beat. Here two "beats": the toy
# signal and the same signal without its first two samples; the initial states are learned from the first 20
# samples (isoelectric part) and the last 21 samples (active part). The transitions are 1-based sample indexes
# (16, then 14 for the shortened beat).
# %%
beats = [np.vstack([d, s]), np.vstack([d[2:], s[2:]])]
n_init = 20  # samples of each beat used to initialize the isoelectric state, the rest the active state
on = lsim_fit_detect(beats, "qrson", [b[:, :n_init] for b in beats], [b[:, n_init - 1:] for b in beats])
print("lsim_fit_detect, first active sample (1-based):", " ".join(str(int(v)) for v in on[:, 0]))

# %% [markdown]
# ## Long recordings: ecg_delineate_lsim_long on an annotated QT Database stretch
# The delineator expects an ECG without baseline wander. The annotated stretch of sample record ecg_0005 (lead 1,
# 250 Hz, in mV), with 1 s of margin, is therefore first corrected by a two-stage median filter (200 ms, then
# 600 ms: the QRS complexes, then the P and T waves are removed from the baseline estimate; de Chazal et al.,
# 2004), then delineated by the long-record variant (with post-processing). The record comes with the manual
# annotations of 30 beats (Laguna et al., 1997), against which the delineator is compared.
#
# What to look for: the delineator marks (filled markers) next to the expert marks (dashed lines) on three
# beats. The QRS onsets coincide; the T ends are within a few tens of milliseconds, the hardest point to place
# because the T wave returns slowly to the baseline. The expert R marks are about 12 ms after the maximum of lead
# 1: the QT Database experts annotated each beat on both leads together, not on lead 1 alone.
# TODO (LSIM frozen): the T end of LSIM-Deli is on average 10 ms early against these experts; noted, no algorithm change.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]
n0 = int(rec["ann_p_on"].min() - fs)  # 1 s of margin
n1 = int(rec["ann_t_off"].max() + fs)
x_raw = rec["data"][0, n0:n1]
x = x_raw - np.ravel(baseline_sliding_window_twice(x_raw, round(0.2 * fs), round(0.6 * fs), "md")[0])  # mV
rng(0)  # the fuzzy c-means initialization of the delineator draws from the random stream
pos, exitflag = ecg_delineate_lsim_long(x, fs, None, 1)
qt = 1000 * (pos["Toff"] - pos["QRSon"]) / fs
print(f"{exitflag['status']}: {len(pos['R'])} beats, median QT {np.nanmedian(qt):.1f} ms")

# the expert annotations (1-based indexes of the record) as 0-based indexes of the stretch x
fiducials = (("Pon", "ann_p_on", "P onset"), ("QRSon", "ann_qrs_on", "QRS onset"), ("R", "ann_r", "R peak"),
             ("QRSoff", "ann_qrs_off", "QRS end"), ("T", "ann_t", "T peak"), ("Toff", "ann_t_off", "T end"))
ann = {key: np.ravel(rec[field]).astype(int) - 1 - n0 for key, field, _ in fiducials}
# each annotated beat is matched to the delineated beat with the nearest R peak
match = np.array([int(np.argmin(np.abs(pos["R"] - r))) for r in ann["R"]])
err = {key: 1000 * (pos[key][match] - ann[key]) / fs for key, _, _ in fiducials}  # ms, delineator - expert
for key, _, lab in fiducials:
    e = err[key]
    print(f"{lab:10s} delineator - expert: mean {np.nanmean(e):6.1f} ms, SD {np.nanstd(e):5.1f} ms, "
          f"mean absolute {np.nanmean(np.abs(e)):5.1f} ms ({np.sum(np.isfinite(e))} beats)")

t = np.arange(len(x)) / fs  # s
show_s = (1.0, 3.3)  # s: three beats
colors = {"QRSon": "C0", "R": "C3", "Toff": "C2"}
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t, x, "k", lw=0.9, label="ECG, lead 1 (baseline removed)")
for key, mark in (("QRSon", ">"), ("R", "^"), ("Toff", "<")):
    lab = {k: lb for k, _, lb in fiducials}[key]
    v = pos[key][np.isfinite(pos[key])].astype(int)
    ax.plot(t[v], x[v], mark, color=colors[key], ms=9, label=f"{lab}, ecg_delineate_lsim_long")
    for i, a in enumerate(ann[key]):
        ax.axvline(t[a], color=colors[key], ls="--", lw=1, label=f"{lab}, expert" if i == 0 else None)
ax.set_xlim(show_s)
ax.set_xlabel("time (s)")
ax.set_ylabel("ECG (mV)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=9)
ax.set_title("ecg_delineate_lsim_long (markers) against the QT Database experts (dashed): QRS onsets coincide, "
             "T ends differ by tens of ms")
fig.tight_layout()

# %% [markdown]
# The errors of all 30 annotated beats, one box per fiducial point (delineator minus expert; positive: the
# delineator is late). What to look for: the QRS onset and the T peak are the most precise points (a few ms); the
# T end and the P onset spread the most, as for the human annotators (the point where a slow wave meets the
# baseline is ill-defined); the R peak is shifted by the choice of lead, not by an error of the delineator.
# %%
fig, ax = plt.subplots(figsize=(10, 4.5))
ax.boxplot([err[key][np.isfinite(err[key])] for key, _, _ in fiducials], showmeans=True)
ax.set_xticks(range(1, len(fiducials) + 1), [lab for _, _, lab in fiducials])
ax.axhline(0, color="k", lw=0.8)
ax.set_ylabel("delineator - expert (ms)")
ax.set_title("30 annotated beats: QRS onset and T peak within a few ms; T end and P onset spread most")
ax.grid(True, axis="y", alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## The morphology clusters: fuzzy c-means on the beats
# The beats of the baseline-corrected stretch, from 240 ms before to 440 ms after each R-peak, are clustered into
# two morphologies by fuzzy c-means (Bezdek et al., 1984; fuzziness exponent 1.3, as in the delineator; at most
# 100 iterations). Without the baseline correction the two clusters would differ mainly by their baseline level;
# after it they group the beats by the amplitude of their waves. What to look for: (left) the beats of both
# clusters with their centers: cluster 1 has the taller R waves and the deeper T waves; (right) the objective
# function, which decreases and levels off as the clustering converges.
# %%
pre, post = round(0.24 * fs), round(0.44 * fs)  # samples before and after the R-peak
r = pos["R"][1:-1].astype(int)  # first and last beats left out: their windows may leave the record
beats_ecg = np.vstack([x[k - pre:k + post] for k in r])
rng(0)
centers, U, obj = fuzzy_c_means(beats_ecg, 2, 1.3, 100)
label = np.argmax(U, axis=0)
print("beats per cluster:", np.bincount(label, minlength=2), f"| final objective {obj[-1]:.4f}")
tb = (np.arange(-pre, post)) / fs * 1000
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={"width_ratios": [3, 2]})
for c in range(2):
    ax[0].plot(tb, beats_ecg[label == c].T, color=f"C{c}", lw=0.3)
    ax[0].plot(tb, centers[c], color=f"C{c}", lw=3, label=f"cluster {c + 1} center ({np.sum(label == c)} beats)")
ax[0].set_xlabel("time from the R-peak (ms)")
ax[0].set_ylabel("ECG (mV)")
ax[0].legend(loc="upper right")
ax[0].set_title("Baseline-corrected beats (thin) and fuzzy c-means centers (thick)")
ax[1].plot(np.arange(1, len(obj) + 1), obj, ".-")
ax[1].set_xlabel("iteration")
ax[1].set_ylabel("objective (weighted squared distances, mV$^2$)")
ax[1].set_title("The objective decreases, then levels off")
fig.tight_layout()
plt.show()
