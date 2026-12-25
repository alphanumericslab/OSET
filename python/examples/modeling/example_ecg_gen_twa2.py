"""Multichannel T-wave alternans from a two-state dipole model, and the effect of an alternans phase reversal.

`vcg_gen_abnormal` generates a vectorcardiogram (VCG) whose beats switch between beat types, each
with its own Gaussian dipole model, according to a Markov chain with state transition matrix `STM`
(S_ij: probability of going from state i to state j at the next beat), as in the artificial vector
model of Clifford, Nemati and Sameni (2010). Here state 0 (MATLAB 1) is the normal beat A and
state 1 (MATLAB 2) a beat B with smaller T-wave kernels on the x, y and z axes, and the VCG is
projected on the 12 standard leads with the Dower matrix.

How this example differs from `example_ecg_gen_twa1`: there, `ecg_gen_twa` scales the T-wave segment
of a single-channel ECG; here every beat type is a complete dipole model, so the alternans appears
in all leads at once with a lead-dependent amplitude, and a Markov chain with non-zero diagonal
probabilities produces phase reversals of the alternans (ABAB becoming ABBA...), as after an
ectopic beat.

The phase reversals are the point of the example. An even/odd average of the T-wave amplitudes (the
idea behind time-domain TWA estimates such as `t_wave_alternans_index`) assumes the same phase over
the whole record: across a reversal the even and odd beats swap their roles and the estimate
shrinks. The up/down state transition matrix (STM) of the beat-to-beat T-wave changes
(`amp_seq_to_stm`), the detector of Koscova et al. (2026), only counts local changes, so a few
reversals barely move it. The STM corner cases (alternation, slow sinusoid, Brownian motion, white
noise) are shown in `example_ecg_gen_twa1`.

What to look for: the beat-type sequence under the ECG with the phase reversals marked; the T-wave
amplitude per beat changes its ABAB phase at each reversal; with reversals the even/odd amplitude
drops well below the true alternans amplitude, while the STM stays close to the corner of perfect
alternation.

References: Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model for
generating abnormal electrocardiographic rhythms. Physiological Measurement, 31(5), 595-609,
doi:10.1088/0967-3334/31/5/001. Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., &
Sameni, R. (2026). A noise-robust model-based approach to T-wave amplitude measurement and
alternans detection. IEEE Transactions on Biomedical Engineering, 73(5), 1828-1838,
doi:10.1109/TBME.2025.3616055. Dower, G. E., Machado, H. B., & Osborne, J. A. (1980). On deriving
the electrocardiogram from vectorcardiographic leads. Clinical Cardiology, 3, 87-95,
doi:10.1002/clc.1980.3.2.87.

Python counterpart of matlab/examples/modeling/example_ecg_gen_twa2.m.
Reza Sameni (Python version 2026)
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _dipole import ALPHA, DOWER, LEADS, THETA, B

from oset.ecg.features import t_wave_alternans_index
from oset.ecg.modeling import vcg_gen_abnormal
from oset.generic.machine_learning import amp_seq_to_stm, markov_model_next_state_gen
from oset.generic.random import rng

# %% [markdown]
# ## Parameters
# 60 s at 500 Hz, a constant heart rate of 0.9 Hz (54 bpm) and an initial phase of -π/3 rad.
# %%
N, fs = 30000, 500
F = 0.9                  # heart rate (Hz)
teta0 = -np.pi / 3       # initial phase (rad)

# %% [markdown]
# ## The two beat models
# Both beat types use the VCG kernels shared by the modeling examples (`_dipole`; amplitudes in mV,
# widths and centres in rad). In state 1 (B) the largest T-wave kernel of each axis is reduced:
# x from 0.39 to 0.29 mV, y from 0.08 to 0.01 mV and z from -0.35 to -0.25 mV.
# %%
alpha2 = {k: list(v) for k, v in ALPHA.items()}
alpha2["x"][9], alpha2["y"][7], alpha2["z"][8] = 0.29, 0.01, -0.25
alphai, bi, tetai = [ALPHA, alpha2], [B, B], [THETA, THETA]

# %% [markdown]
# ## State transitions
# Two chains starting with an A beat (state 0; MATLAB 1): exact alternation, and an alternation
# with a probability of 0.05 per beat of repeating the same beat type (a phase reversal of the
# alternans). The Markov draws are uniform numbers after `rng(3)`, identical in MATLAB and Python;
# since `vcg_gen_abnormal` does not return its states, the state sequence is replayed from the same
# seed at the phase wraps (beat starts).
# %%
cases = {"exact alternation": np.array([[0, 1], [1, 0]]),
         "alternation with phase reversals": np.array([[0.05, 0.95], [0.95, 0.05]])}
S0, seed = 0, 3


def beat_states(phi, STM):
    """Replay of the beat types drawn by vcg_gen_abnormal (one draw at every phase wrap)."""
    rng(seed)
    states = [S0]
    for _ in range(int(np.sum(np.diff(phi) < 0))):
        states.append(markov_model_next_state_gen(STM, states[-1]))
    return np.array(states)


ecg, states, r_peaks = {}, {}, {}
for name, STM in cases.items():
    rng(seed)
    dipole, phi = vcg_gen_abnormal(N, fs, F, alphai, bi, tetai, teta0, STM, S0)
    ecg[name] = DOWER @ np.vstack([dipole["x"], dipole["y"], dipole["z"]])  # 12 leads (mV)
    states[name] = beat_states(phi, STM)
    r_peaks[name] = np.flatnonzero((phi[1:] >= 0) & (phi[:-1] < 0)) + 1  # R-peaks: the phase crosses 0
t = np.arange(N) / fs
name_rev = "alternation with phase reversals"
st_rev = states[name_rev]
reversals = np.flatnonzero(st_rev[1:] == st_rev[:-1]) + 1  # beats repeating the previous type
print(f"{len(st_rev)} beats; phase reversals at beats {(reversals + 1).tolist()} (1-based)")

# %% [markdown]
# ## T-wave amplitude per beat
# The lead with the largest A - B difference of the T-wave is analysed. The T-wave amplitude of a
# beat is the mean over 80 ms around the T-wave peak delay of the mean A beat, minus the mean over
# the 20 ms before the QRS onset (taken 60 ms before the R-peak), in µV: the definition of
# `t_wave_alternans_index`. Beats that are incomplete at the ends of the record are left out.
# %%
pre, post = round(0.1 * fs), round(0.6 * fs)
seg_t = np.arange(-pre, post) / fs
t_mask = seg_t >= 0.15
hw, q_off, ref_len = round(0.04 * fs), round(0.06 * fs), round(0.02 * fs)
x_ex, r_ex, st_ex = ecg["exact alternation"], r_peaks["exact alternation"], states["exact alternation"]
# R-peak k lies in beat k (the record starts at -π/3, before the first R-peak)
full = np.flatnonzero((r_ex - pre >= 0) & (r_ex + post <= N))
mean_a = np.mean([x_ex[:, r - pre:r + post] for r in r_ex[full][st_ex[full] == 0]], axis=0)
mean_b = np.mean([x_ex[:, r - pre:r + post] for r in r_ex[full][st_ex[full] == 1]], axis=0)
lead = int(np.argmax(np.max(np.abs(mean_a - mean_b)[:, t_mask], axis=1)))
kt = np.flatnonzero(t_mask)[np.argmax(np.abs(mean_a[lead, t_mask]))]
d_t = kt - pre  # T-wave peak delay (samples)
print(f"analysed lead {LEADS[lead]}: T-wave peak {1000 * d_t / fs:.0f} ms after the R-peak")


def t_amplitudes(x, peaks):
    """T-wave amplitude (µV) of x (mV) at the R-peaks (samples)."""
    return np.array([1000 * (np.mean(x[r + d_t - hw:r + d_t + hw + 1]) - np.mean(x[r - q_off - ref_len:r - q_off]))
                     for r in peaks])


ta, sts, rr = {}, {}, {}
for name in cases:
    r = r_peaks[name]
    keep = (r - q_off - ref_len >= 0) & (r + post <= N)
    rr[name], sts[name] = r[keep], states[name][:len(r)][keep]
    ta[name] = t_amplitudes(ecg[name][lead], rr[name])

# %% [markdown]
# **Figure 1.** Five seconds of six leads (mV, each on its own scale) with the beat type above every
# beat, for the exact alternation: the T-wave alternates in all leads, with a lead-dependent amplitude.
# %%
show = [1, 6, 7, 8, 9, 11]  # II, V1, V2, V3, V4, V6
win = (t >= 5) & (t < 10)
fig, axs = plt.subplots(len(show), 1, sharex=True, figsize=(14, 14))
for ax, m in zip(axs, show):
    x = x_ex[m, win]
    span = np.ptp(x)
    ax.plot(t[win], x, linewidth=1)
    for k in np.flatnonzero(win[r_ex]):
        ax.text(t[r_ex[k]], x.max() + 0.15 * span, "AB"[st_ex[k]], ha="center", fontweight="bold",
                color="C3" if st_ex[k] == 0 else "C0")
    ax.set_ylim(x.min() - 0.1 * span, x.max() + 0.4 * span)
    ax.set_ylabel(f"{LEADS[m]} (mV)")
    ax.grid(True)
axs[0].set_title("12-lead TWA of the two-state dipole model (six leads shown; A: normal beat, B: smaller T-wave)")
axs[-1].set_xlabel("Time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 2.** The phase reversals: the analysed lead with the beat types above the beats (top),
# the beat-type sequence (middle) and the T-wave amplitude per beat (bottom, µV), for the chain with
# reversals; the dashed lines mark the beats that repeat the previous type.
# %%
r_rev = rr[name_rev]
fig, axs = plt.subplots(3, 1, figsize=(14, 14), gridspec_kw={"height_ratios": [3, 1, 2]})
k_mid = reversals[0] if len(reversals) else len(r_rev) // 2
zoom = (t >= t[r_peaks[name_rev][k_mid]] - 3) & (t < t[r_peaks[name_rev][k_mid]] + 3)
x = ecg[name_rev][lead, zoom]
span = np.ptp(x)
axs[0].plot(t[zoom], x, linewidth=1)
for k in np.flatnonzero(zoom[r_peaks[name_rev]]):
    axs[0].text(t[r_peaks[name_rev][k]], x.max() + 0.15 * span, "AB"[st_rev[k]], ha="center", fontweight="bold",
                color="C3" if st_rev[k] == 0 else "C0")
    if k in reversals:
        axs[0].axvline(t[r_peaks[name_rev][k]], color="k", linestyle="--")
axs[0].set_ylim(x.min() - 0.1 * span, x.max() + 0.4 * span)
axs[0].set_xlabel("Time (s)")
axs[0].set_ylabel(f"{LEADS[lead]} (mV)")
axs[0].set_title(f"Lead {LEADS[lead]} around the first phase reversal")
axs[0].grid(True)
bn = np.arange(1, len(st_rev) + 1)
axs[1].step(bn, st_rev, where="mid", color="k")
axs[1].set_yticks([0, 1], ["A", "B"])
axs[1].set_ylim(1.3, -0.3)
axs[1].set_title("Beat-type sequence")
bt = np.arange(1, len(r_rev) + 1)
k_of = np.searchsorted(r_peaks[name_rev], r_rev)  # beat index of every analysed R-peak
axs[2].plot(bt, ta[name_rev], "-", color="0.7")
for c, col in ((0, "C3"), (1, "C0")):
    sel = sts[name_rev] == c
    axs[2].plot(bt[sel], ta[name_rev][sel], "o", color=col, label=f"{'AB'[c]} beats")
axs[2].set_ylabel("T-wave amplitude (µV)")
axs[2].set_title(f"T-wave amplitude per beat, lead {LEADS[lead]}")
axs[2].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for ax in axs[1:]:
    for k in reversals:
        ax.axvline(k + 1, color="k", linestyle="--", linewidth=0.8)
    ax.grid(True)
    ax.set_xlabel("Beat number")
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 3.** Zoom on the three beats around the first reversal with their T-wave amplitudes (µV):
# two consecutive beats of the same type.
# %%
k1 = max(int(np.argmax(k_of == k_mid)) - 1, 0)  # analysed beat before the reversal
zs = np.arange(r_rev[k1] - pre, r_rev[k1 + 2] + post)
xs = 1000 * ecg[name_rev][lead, zs]
fig, ax = plt.subplots(figsize=(14, 5))
ax.plot(t[zs], xs, "k", linewidth=1)
for k in range(k1, k1 + 3):
    tk = r_rev[k] + d_t
    col = "C3" if sts[name_rev][k] == 0 else "C0"
    ax.plot(t[tk], 1000 * ecg[name_rev][lead, tk], "o", color=col)
    ax.annotate(f"{'AB'[sts[name_rev][k]]}: {ta[name_rev][k]:.0f} µV", (t[tk], 1000 * ecg[name_rev][lead, tk]),
                textcoords="offset points", xytext=(6, 8), color=col)
lim = 1.6 * np.max(np.abs(1000 * ecg[name_rev][lead, r_rev[k1:k1 + 3] + d_t]))
ax.set_ylim(-0.5 * lim, lim)
ax.set_xlabel("Time (s)")
ax.set_ylabel(f"{LEADS[lead]} (µV)")
ax.set_title("Three beats around the first phase reversal (QRS clipped)")
ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Even/odd amplitude and up/down STM
# The true alternans amplitude is half the difference between the mean T-wave amplitudes of the A
# and the B beats. `t_wave_alternans_index` averages the even and the odd beats instead, which is
# the same only without reversals; `amp_seq_to_stm` gives the up/down transition probabilities.
# %%
summary = {}
for name in cases:
    true_twa = 0.5 * abs(ta[name][sts[name] == 0].mean() - ta[name][sts[name] == 1].mean())
    r = rr[name]
    amp, share, _ = t_wave_alternans_index(ecg[name][lead], fs, r - q_off, r + d_t - hw, r + d_t + hw)
    stm = amp_seq_to_stm(ta[name])
    summary[name] = (true_twa, 1000 * amp[0], stm[0, 1] / stm[0].sum(), stm[1, 0] / stm[1].sum())
    print(f"{name}: true TWA {true_twa:.1f} uV, even/odd TWA {1000 * amp[0]:.1f} uV (share {share[0]:.2f}); "
          f"STM p_LH = {summary[name][2]:.2f}, p_HL = {summary[name][3]:.2f}")

# %% [markdown]
# **Figure 4.** True and even/odd alternans amplitudes (left, µV) and the up/down STM probabilities
# (right) of the two chains: the reversals break the even/odd estimate but barely move the STM.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 5))
xpos = np.arange(2)
for j, (name, v) in enumerate(summary.items()):
    axs[0].bar(xpos + 0.4 * j - 0.2, v[:2], width=0.4, label=name)
    axs[1].bar(xpos + 0.4 * j - 0.2, v[2:], width=0.4, label=name)
axs[0].set_xticks(xpos, ["True TWA", "Even/odd TWA"])
axs[0].set_ylabel("Alternans amplitude (µV)")
axs[0].set_title("Alternans amplitude")
axs[1].set_xticks(xpos, ["p_LH", "p_HL"])
axs[1].set_ylim(0, 1.05)
axs[1].set_ylabel("Probability")
axs[1].set_title("Up/down STM (1 for perfect alternation)")
for ax in axs:
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.grid(True, axis="y")
fig.tight_layout()
plt.show()
