"""Synthetic ECG with T-wave alternans (TWA): generation, measurement and the up/down STM detector.

T-wave alternans (TWA) is a beat-to-beat (ABAB) alternation of the T-wave amplitude, a marker of
the risk of ventricular arrhythmias. `ecg_gen_twa` generates a single-channel ECG with TWA: the
beats are produced by the beat-wise warping generator (see `example_ecg_gen_warping`), and the T-wave
segment of each beat is scaled by 1 + TWA_fluct_factor (state A) or 1 - TWA_fluct_factor (state B),
the state of each beat being drawn by a two-state Markov chain with state transition matrix `STM`
(Clifford, Nemati and Sameni, 2010). With `STM = [[0, 1], [1, 0]]` the states alternate exactly.

The tutorial relates the generator to the model-based TWA study of Koscova et al. (2026), which
uses synthetic dipole-model ECGs with TWA, respiration and real noise to test T-wave amplitude
measurement and alternans detection:

1. a single-channel ECG of a parameter set of `datasets/ecg-parameters-dataset`, with the per-beat
   T-wave amplitude of states A and B;
2. an ECG lead in mV (lead II of a VCG model), with and without TWA (`twa_off`, same beats);
3. a multiplicative respiratory modulation r(t) = 1 + a sin(2 pi f_r t), which also changes the
   T-wave amplitude from beat to beat and biases naive beat-to-beat TWA estimates;
4. real noise of the MIT-BIH Noise Stress Test Database (NSTDB excerpts shipped with OSET) at three
   signal-to-noise ratios, and the T-wave amplitudes measured after R-peak detection with
   `peak_det_likelihood`, compared with the ground truth;
5. the up/down state transition matrix (STM) of the measured T-wave amplitudes (`amp_seq_to_stm`):
   binarize the beat-to-beat change (up or down) and count the transitions; its off-diagonal
   probabilities p_LH and p_HL are near 1 for TWA, and are compared with four reference sequences
   (perfect alternation, slow sinusoid, Brownian motion and white noise);
6. the even/odd TWA amplitude of `t_wave_alternans_index` against the true value.

What OSET implements and what the example only illustrates: OSET provides the generator
(`ecg_gen_twa`), the noise (`biosignal_noise_gen`), the R-peak detector (`peak_det_likelihood`), the
up/down STM (`amp_seq_to_stm`) and an even/odd alternans amplitude (`t_wave_alternans_index`). The
respiratory modulation, the T-wave amplitude measurement (mean over a window around the T-wave peak
minus a pre-QRS reference) and the STM scatter are written in the example. The modified moving
average (MMA), the surrogate data analysis and the wavedet T-wave delineation of Koscova et al.
(2026) are not used here. Note also that OSET's TWA is a multiplicative scaling of the whole T-wave
segment, whereas Koscova et al. (2026) add an offset to the T-wave kernels.

What to look for: the T-wave amplitudes of the A and B beats differ by twice the fluctuation
factor (+/- 10% of the T-wave); respiration adds a slow beat-to-beat modulation of the same order;
with TWA the STM sits at the corner of perfect alternation (p_LH, p_HL = 1) at 20 dB and moves
toward the center as the SNR decreases, while without TWA it stays near the Brownian and
white-noise points; at 5 dB, with fewer than 50 beats, the two cases are no longer well separated
(Koscova et al., 2026, recommend at least 30 beats and show that detection improves with more).

References: Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model for
generating abnormal electrocardiographic rhythms. Physiological Measurement, 31(5), 595-609,
doi:10.1088/0967-3334/31/5/001. Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., &
Sameni, R. (2026). A noise-robust model-based approach to T-wave amplitude measurement and
alternans detection. IEEE Transactions on Biomedical Engineering, 73(5), 1828-1838,
doi:10.1109/TBME.2025.3616055.

Python counterpart of matlab/examples/modeling/example_ecg_gen_twa1.m.
Reza Sameni, 2023 (Python version 2026)
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _dipole import ALPHA, DOWER, THETA, B
from oset_examples import load_ecg_params

from oset._compat import rand
from oset.ecg.features import t_wave_alternans_index
from oset.ecg.modeling import ecg_gen_twa
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.machine_learning import amp_seq_to_stm
from oset.generic.noise import biosignal_noise_gen
from oset.generic.random import rng

# %% [markdown]
# ## Part 1: TWA on a parameter set of the ECG parameter dataset
# ### Model parameters
# 70 bpm with 10% of beat-wise heart rate variations, 5% of amplitude, width and center
# variations, and an exact alternation of the T-waves; the T-wave segment starts 20 ms after the
# R-peak and is scaled by 1 +/- 0.1.
# The kernel amplitudes of `datasets/ecg-parameters-dataset` have no documented unit, so
# the ECG is plotted in the units of the parameter set.
# %%
params = load_ecg_params("params_01000", 3)  # pre-defined ECG model parameters
p = {"alpha": params["a"], "b": params["b"], "theta": params["theta"], "theta0": 0,
     "f": 70 / 60,               # average heart rate (Hz)
     "f_deviations": 0.1,        # beat-wise heart rate deviations
     "delta_alpha": 0.05, "delta_theta": 0.05, "delta_b": 0.05,
     "TWA_shape_factor": 0.1,    # tanh slope of the T-wave segment window
     "T_onset": 0.02, "T_offset": np.inf,
     "TWA_fluct_factor": 0.1,    # T-wave fluctuation factor
     "STM": [[0, 1], [1, 0]],    # exact alternation in every beat
     "state0": 0}                # first T-wave type (0 or 1; MATLAB: 1 or 2)
warping_order, seed = 2, 0

# %% [markdown]
# ### Simulation
# 15 s at 1 kHz. The first beat follows `state0`, so it is in state B (scaled down) and the next
# beat in state A.
# %%
T, fs, phase_bins = 15.0, 1000, 300
N = round(T * fs)

ecg, phi = ecg_gen_twa(N, fs, p, phase_bins, warping_order, seed)

# %% [markdown]
# ### Results
# The R-peaks are where the phase crosses 0 (the output starts at a random sample, so the first
# R-peak in the record may belong to either state); the T-wave peak of every beat is the largest
# absolute value between 150 ms after the R-peak and the end of the beat. The beats with a T-wave
# peak larger than the median (in absolute value) are labeled A, the others B.
# %%
time = np.arange(N) / fs
r1 = np.flatnonzero((phi[1:] >= 0) & (phi[:-1] < 0)) + 1  # R-peaks: the phase crosses 0
ends1 = np.r_[np.flatnonzero(np.diff(phi) < -np.pi) + 1, N]  # beat ends: the phase wraps
r1 = r1[r1 + round(0.15 * fs) < ends1[-1] - 1]
t_peak1 = np.zeros(len(r1), dtype=int)
for k, r in enumerate(r1):
    seg = np.arange(r + round(0.15 * fs), ends1[np.argmax(ends1 > r)])
    t_peak1[k] = seg[np.argmax(np.abs(ecg[seg]))]
t1 = ecg[t_peak1]
is_a1 = np.abs(t1) > np.median(np.abs(t1))  # state A: the larger T-waves
print(f"part 1: {len(r1)} beats; median T-wave peak (parameter-set units): A {np.median(t1[is_a1]):.0f}, "
      f"B {np.median(t1[~is_a1]):.0f}")

# %% [markdown]
# **Figure 1.** Four seconds of the ECG with TWA (top, A and B above the beats) and the cardiac
# phase (bottom); dashed lines: the R-peaks.
# %%
win = (time >= 2) & (time < 6)
fig, axs = plt.subplots(2, 1, sharex=True, figsize=(14, 9), gridspec_kw={"height_ratios": [3, 1]})
axs[0].plot(time[win], ecg[win])
top = ecg[win].max()
for k in np.flatnonzero(win[r1]):
    axs[0].text(time[r1[k]], 1.1 * top, "A" if is_a1[k] else "B", ha="center", fontweight="bold",
                color="C3" if is_a1[k] else "C0")
axs[0].set_ylim(top=1.3 * top)
axs[0].set_ylabel("Amplitude\n(parameter-set units)")
axs[0].set_title("Synthetic ECG with T-wave alternans")
axs[1].plot(time[win], phi[win], "k")
axs[1].set_yticks([-np.pi, 0, np.pi], ["-π", "0", "π"])
axs[1].set_ylabel("Phase (rad)")
axs[1].set_xlabel("Time (s)")
for ax in axs:
    for r in r1[win[r1]]:
        ax.axvline(time[r], color="gray", linestyle="--", linewidth=0.8)
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure 2.** The T-wave peak of every beat, colored by state (top), and three consecutive T-waves
# with their peak values (bottom; the y-axis is set to the T-wave range, so the QRS complexes are
# clipped).
# %%
fig, axs = plt.subplots(2, 1, figsize=(14, 8))
for sel, col, name in ((is_a1, "C3", "A (scaled up)"), (~is_a1, "C0", "B (scaled down)")):
    axs[0].stem(np.flatnonzero(sel) + 1, t1[sel], linefmt=f"{col}-", markerfmt=f"{col}o", basefmt="k-", label=name)
axs[0].set_xlabel("Beat number")
axs[0].set_ylabel("T-wave peak\n(parameter-set units)")
axs[0].set_title("T-wave peak per beat")
axs[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
axs[0].grid(True)
k0 = 3  # first beat of the zoom (0-based; MATLAB 4)
seg = np.arange(r1[k0] - round(0.1 * fs), r1[k0 + 3] - round(0.1 * fs))
axs[1].plot(time[seg], ecg[seg], "k", linewidth=1)
for k in range(k0, k0 + 3):
    col = "C3" if is_a1[k] else "C0"
    axs[1].plot(time[t_peak1[k]], t1[k], "o", color=col)
    axs[1].annotate(f"{t1[k]:.0f}", (time[t_peak1[k]], t1[k]), textcoords="offset points",
                    xytext=(6, 6 if t1[k] > 0 else -14), color=col)
lim1 = 1.6 * np.max(np.abs(t1))
axs[1].set_ylim(-lim1, lim1)
axs[1].set_xlabel("Time (s)")
axs[1].set_ylabel("Amplitude\n(parameter-set units)")
axs[1].set_title("Three consecutive T-waves (QRS clipped)")
axs[1].grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Part 2: TWA on an ECG lead in mV
# ### The lead model
# Lead II of the Dower transform of the VCG kernels shared by the modeling examples (`_dipole`;
# amplitudes in mV, widths and centers in rad): a lead of the dipole model is a sum of the kernels of
# the three axes weighted by the lead vector, so its Gaussian parameters are those of the three axes
# put together. 40 s at 500 Hz, 70 bpm, 10% heart rate and 5% kernel variations (beat-to-beat T-wave
# fluctuations that are not alternans). The T-wave segment starts 60 ms after the R-peak (after the
# QRS kernels) and is scaled by 1 +/- 0.1 with exact alternation.
# %%
lead_vec = DOWER[1]  # lead II
pl = {"alpha": np.concatenate([lead_vec[k] * np.array(ALPHA[c]) for k, c in enumerate("xyz")]),
      "b": np.concatenate([B[c] for c in "xyz"]), "theta": np.concatenate([THETA[c] for c in "xyz"]),
      "theta0": 0, "f": 70 / 60, "f_deviations": 0.1, "delta_alpha": 0.05, "delta_theta": 0.05,
      "delta_b": 0.05, "TWA_shape_factor": 0.2, "T_onset": 0.06, "T_offset": np.inf,
      "TWA_fluct_factor": 0.1, "STM": [[0, 1], [1, 0]], "state0": 0, "randomize_start": False}
fs2, T2, seed2 = 500, 40.0, 1
N2 = round(T2 * fs2)
x_twa, phi2 = ecg_gen_twa(N2, fs2, pl, phase_bins, warping_order, seed2)        # with TWA (mV)
x_off, _ = ecg_gen_twa(N2, fs2, pl, phase_bins, warping_order, seed2, True)     # same beats, no TWA (mV)
time2 = np.arange(N2) / fs2
starts = np.r_[0, np.flatnonzero(np.diff(phi2) < -np.pi) + 1]  # first sample of every beat
ends = np.r_[starts[1:], N2]
r2 = np.array([s + np.argmax(phi2[s:e] >= 0) for s, e in zip(starts, ends)])  # true R-peaks: phase 0
state = np.arange(len(r2)) % 2  # 0: B, 1: A (the first beat is B, the state after state0 = A)
is_a = state == 1

# %% [markdown]
# ### T-wave amplitude measurement
# The T-wave amplitude of a beat is the mean of the ECG over 80 ms around the T-wave peak delay of
# the mean beat, minus the mean over the 20 ms before the QRS onset (taken 60 ms before the R-peak),
# in µV: the definition of `t_wave_alternans_index`. The last beat, cut by the end of the record, is
# left out.
# %%
pre, post = round(0.1 * fs2), round(0.6 * fs2)
full = np.flatnonzero((r2 - pre >= 0) & (r2 + post <= N2))
seg_t = np.arange(-pre, post) / fs2
mean_beat = np.mean([x_off[r - pre:r + post] for r in r2[full]], axis=0)
t_mask = seg_t >= 0.15
d_t = round(seg_t[np.flatnonzero(t_mask)[np.argmax(np.abs(mean_beat[t_mask]))]] * fs2)  # T-peak delay (samples)
hw, q_off, ref_len = round(0.04 * fs2), round(0.06 * fs2), round(0.02 * fs2)


def t_amplitudes(x, peaks):
    """T-wave amplitude (µV) of the beats of x (mV) with R-peaks peaks (samples)."""
    return np.array([1000 * (np.mean(x[r + d_t - hw:r + d_t + hw + 1]) - np.mean(x[r - q_off - ref_len:r - q_off]))
                     for r in peaks])


usable = (r2 - q_off - ref_len >= 0) & (ends < N2)  # complete beats (the last beat is cut by the record end)
ok2, st = r2[usable], state[usable]
ta_true = t_amplitudes(x_twa, ok2)
ta_off = t_amplitudes(x_off, ok2)
print(f"part 2: {len(ok2)} beats, T-wave peak {1000 * d_t / fs2:.0f} ms after the R-peak; mean T-wave amplitude "
      f"A {ta_true[st == 1].mean():.0f} uV, B {ta_true[st == 0].mean():.0f} uV, without TWA {ta_off.mean():.0f} uV")

# %% [markdown]
# **Figure 3.** The mean A and B beats, from the P to the T wave (top, µV; shaded: the amplitude range
# of the middle panel); all the A and B beats aligned at the R-peak (middle; the y-axis is set to the
# T-wave range, so the QRS complexes are clipped); and the difference of the two means (bottom): the
# TWA waveform, on the T wave (the small deflection at the QRS complex comes from the beat-to-beat
# variations of the kernels, not from the TWA).
# %%
pre3 = round(0.3 * fs2)  # samples: the figure starts before the P wave
full3 = np.flatnonzero((r2 - pre3 >= 0) & (r2 + post <= N2))
seg_t3 = np.arange(-pre3, post) / fs2
segs = np.array([1000 * x_twa[r - pre3:r + post] for r in r2[full3]])
lab = is_a[full3]
mean_a, mean_b = segs[lab].mean(axis=0), segs[~lab].mean(axis=0)
lim2 = 1.5 * np.max(np.abs(mean_a[seg_t3 >= 0.15]))
fig, axs = plt.subplots(3, 1, sharex=True, figsize=(14, 11))
for s, c in zip(segs, lab):
    axs[1].plot(seg_t3, s, color="C3" if c else "C0", linewidth=0.5, alpha=0.4)
for ax in axs[:2]:
    ax.plot(seg_t3, mean_a, "C3", linewidth=2.5, label=f"A beats (mean of {np.sum(lab)})")
    ax.plot(seg_t3, mean_b, "C0", linewidth=2.5, label=f"B beats (mean of {np.sum(~lab)})")
    ax.set_ylabel("Lead II (µV)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
axs[0].axhspan(-0.3 * lim2, lim2, color="tab:blue", alpha=0.1, linewidth=0)
axs[0].set_title("Mean A and B beats (shaded: the amplitude range of the next panel)")
axs[1].set_ylim(-0.3 * lim2, lim2)
axs[1].set_title("A and B beats aligned at the R-peak, T-wave range (QRS clipped)")
axs[2].plot(seg_t3, mean_a - mean_b, "k")
axs[2].set_ylabel("A - B (µV)")
axs[2].set_xlabel("Time from the R-peak (s)")
axs[2].set_title("TWA waveform: difference of the A and B means")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Respiration
# A multiplicative respiratory modulation r(t) = 1 + a sin(2 pi f_r t), with a = 0.1 (the value of
# Koscova et al., 2026) and f_r = 0.25 Hz (15 breaths per minute), scales the whole ECG.
# %%
a_resp, f_resp = 0.1, 0.25
resp = 1 + a_resp * np.sin(2 * np.pi * f_resp * time2)
x_twa_r, x_off_r = resp * x_twa, resp * x_off
ta_true_r = t_amplitudes(x_twa_r, ok2)
ta_off_r = t_amplitudes(x_off_r, ok2)

# %% [markdown]
# **Figure 4.** The T-wave amplitude per beat (µV) without TWA and with TWA, without (top) and with
# respiration (bottom), colored by state. With respiration the T-wave amplitude also follows r(t),
# with a beat-to-beat change of the same order as the alternans, so the difference of consecutive
# beats is no longer a measure of TWA.
# %%
bn = np.arange(1, len(ok2) + 1)
fig, axs = plt.subplots(2, 1, sharex=True, sharey=True, figsize=(14, 8))
for ax, ta, toff, name in ((axs[0], ta_true, ta_off, "without respiration"),
                           (axs[1], ta_true_r, ta_off_r, "with respiration r(t) = 1 + 0.1 sin(2π 0.25 t)")):
    ax.plot(bn, toff, "k.-", linewidth=0.8, label="No TWA")
    ax.plot(bn, ta, "-", color="0.7", linewidth=0.8)
    ax.plot(bn[st == 1], ta[st == 1], "o", color="C3", label="TWA, A beats")
    ax.plot(bn[st == 0], ta[st == 0], "o", color="C0", label="TWA, B beats")
    ax.set_ylabel("T-wave amplitude (µV)")
    ax.set_title(f"T-wave amplitude per beat, {name}")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.grid(True)
axs[1].set_xlabel("Beat number")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Noise
# The NSTDB mixture of baseline wander, electrode motion and muscle artifact (`biosignal_noise_gen`
# mode 5, weights 1, 1, 1), scaled to the power of the clean ECG at 20, 10 and 5 dB SNR, is added to
# the ECG with TWA and respiration and to the ECG without TWA (same noise). The 30-s NSTDB excerpts
# are extended by reflection to the 40 s of the record.
# %%
snrs = [20, 10, 5]
noise = np.ravel(biosignal_noise_gen(5, 1.0, 0, N2, fs2, [1, 1, 1], 0))  # unit power noise
power = np.mean(x_twa_r ** 2)
noisy = {s: x_twa_r + np.sqrt(power / 10 ** (s / 10)) * noise for s in snrs}
noisy_off = {s: x_off_r + np.sqrt(power / 10 ** (s / 10)) * noise for s in snrs}

# %% [markdown]
# **Figure 5.** Four seconds of the ECG with TWA and respiration, clean and at the three SNRs (same
# y-scale, mV).
# %%
win2 = (time2 >= 10) & (time2 < 14)
fig, axs = plt.subplots(4, 1, sharex=True, sharey=True, figsize=(14, 10))
axs[0].plot(time2[win2], x_twa_r[win2])
axs[0].set_title("Clean")
for ax, s in zip(axs[1:], snrs):
    ax.plot(time2[win2], noisy[s][win2])
    ax.set_title(f"SNR = {s} dB (NSTDB noise mixture)")
for ax in axs:
    ax.set_ylabel("Lead II (mV)")
    ax.grid(True)
axs[-1].set_xlabel("Time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Measured T-wave amplitudes
# The R-peaks of every noisy ECG are detected with `peak_det_likelihood`, and the T-wave amplitudes
# are measured at the detected R-peaks with the same definition as the ground truth.
# %%
meas, meas_off = {}, {}
for s in snrs:
    det = np.flatnonzero(np.ravel(peak_det_likelihood(noisy[s], fs2)[0]))
    det = det[(det - q_off - ref_len >= 0) & (det + d_t + hw < N2)]
    meas[s] = (det, t_amplitudes(noisy[s], det))
    det_off = np.flatnonzero(np.ravel(peak_det_likelihood(noisy_off[s], fs2)[0]))
    det_off = det_off[(det_off - q_off - ref_len >= 0) & (det_off + d_t + hw < N2)]
    meas_off[s] = t_amplitudes(noisy_off[s], det_off)
    print(f"SNR {s} dB: {len(det)} R-peaks detected for {len(ok2)} beats")

# %% [markdown]
# **Figure 6.** The measured T-wave amplitudes (dots, colored by the state of the nearest true
# beat) and the ground truth (line), at the three SNRs.
# %%
fig, axs = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(14, 10))
for ax, s in zip(axs, snrs):
    det, ta = meas[s]
    near = np.argmin(np.abs(ok2[None, :] - det[:, None]), axis=1)
    ax.plot(bn, ta_true_r, "k-", linewidth=1, label="Ground truth")
    ax.plot(near[st[near] == 1] + 1, ta[st[near] == 1], "o", color="C3", label="Measured, A beats")
    ax.plot(near[st[near] == 0] + 1, ta[st[near] == 0], "o", color="C0", label="Measured, B beats")
    ax.set_ylabel("T-wave amplitude (µV)")
    ax.set_title(f"SNR = {s} dB")
    ax.grid(True)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
axs[-1].set_xlabel("Beat number")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The up/down state transition matrix
# `amp_seq_to_stm` counts the transitions between the up (H) and down (L) changes of consecutive
# T-wave amplitudes; the rows of the counts are normalized to the probabilities p_LL, p_LH, p_HL and
# p_HH. Four reference sequences of 200 values show the corners of the (p_LH, p_HL) plane: a perfect
# alternation (1, 1), a slow sinusoid of 20 beats per period (0, 0, up to the 2 turns per period),
# a Brownian motion (0.5, 0.5) and white noise (2/3, 2/3); the random ones use uniform draws after
# `rng(2)`, identical in MATLAB and Python.
# %%


def plh_phl(seq):
    """(p_LH, p_HL) of the up/down STM of an amplitude sequence."""
    stm = amp_seq_to_stm(seq)
    return stm[0, 1] / stm[0].sum(), stm[1, 0] / stm[1].sum()


rng(2)
n_ref = 200
refs = {"Perfect alternation": np.arange(1, n_ref + 1) % 2,
        "Slow sinusoid": np.sin(2 * np.pi * np.arange(n_ref) / 20),
        "Brownian motion": np.cumsum(np.ravel(rand(1, n_ref)) - 0.5),
        "White noise": np.ravel(rand(1, n_ref))}
theory = {"Perfect alternation": (1, 1), "Slow sinusoid": (0, 0), "Brownian motion": (0.5, 0.5),
          "White noise": (2 / 3, 2 / 3)}
points = {"truth, TWA": plh_phl(ta_true_r), "truth, no TWA": plh_phl(ta_off_r)}
for s in snrs:
    points[f"{s} dB, TWA"] = plh_phl(meas[s][1])
    points[f"{s} dB, no TWA"] = plh_phl(meas_off[s])
for name, v in {**{k: plh_phl(v) for k, v in refs.items()}, **points}.items():
    print(f"{name}: p_LH = {v[0]:.2f}, p_HL = {v[1]:.2f}")

# %% [markdown]
# **Figure 7.** The (p_LH, p_HL) plane: the theoretical points of the reference sequences (crosses)
# and their values on 200 samples (open circles), and the measured T-wave sequences with TWA (red)
# and without TWA (blue); darker markers for higher SNRs.
# %%
fig, ax = plt.subplots(figsize=(14, 7))
for k, (name, v) in enumerate(refs.items()):
    ax.plot(*theory[name], "x", color=f"C{k + 4}", markersize=12, markeredgewidth=2)
    ax.plot(*plh_phl(v), "o", mfc="none", color=f"C{k + 4}", markersize=10, label=f"{name} (x: theory)")
shade = {"truth": 1.0, 20: 0.85, 10: 0.6, 5: 0.35}
for key, v in points.items():
    level = key.split(",")[0]
    level = "truth" if level == "truth" else int(level.split()[0])
    col = np.array([0.84, 0.15, 0.16]) if "no TWA" not in key else np.array([0.12, 0.47, 0.71])
    ax.plot(*v, "s" if level == "truth" else "o", color=1 - shade[level] * (1 - col), markersize=9, label=key)
ax.set_xlim(-0.05, 1.05)
ax.set_ylim(-0.05, 1.05)
ax.set_aspect("equal")
ax.set_xlabel("p_LH (probability of an up change after a down change)")
ax.set_ylabel("p_HL (probability of a down\nchange after an up change)")
ax.set_title("Up/down STM of T-wave amplitude sequences")
ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Even/odd alternans amplitude
# `t_wave_alternans_index` returns half the difference between the mean T-wave amplitudes of the
# even and the odd beats (the same T window and reference as above). The true value is half the
# mean A - B difference of the clean ECG with respiration.
# %%
true_twa = 0.5 * abs(ta_true_r[st == 1].mean() - ta_true_r[st == 0].mean())
print(f"true TWA amplitude: {true_twa:.1f} uV")
for s in snrs:
    det = meas[s][0]
    amp, share, nb = t_wave_alternans_index(noisy[s], fs2, det - q_off, det + d_t - hw, det + d_t + hw)
    print(f"SNR {s} dB: even/odd TWA amplitude {1000 * amp[0]:.1f} uV, alternation share {share[0]:.2f} "
          f"({nb} beats)")
