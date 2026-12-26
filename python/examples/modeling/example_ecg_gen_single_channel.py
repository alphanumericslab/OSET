r"""Single-channel synthetic ECG from a Gaussian mixture model over a shifted ECG phase.

The simplest synthetic ECG: a sum of Gaussian kernels in the cardiac phase domain,
$s(\theta) = \sum_i \alpha_i \exp(-(\theta - \theta_i)^2 / 2b_i^2)$, evaluated along a phase signal
(`ecg_gen_gmm`); this is the morphology part of the dynamical ECG model of McSharry et al. (2003).
The phase is built from an impulse train at 1 Hz (`phase_calculator`) and shifted by $\pi$
(`phase_shifter`), and five kernels model the P, Q, R, S and T waves (amplitudes $\alpha_i$ in mV,
widths $b_i$ and centers $\theta_i$ in radians).

What to look for: each kernel produces one wave of the ECG; a kernel that overlaps a larger one
(here Q under R) only reshapes it; the phase shift moves the beats in time; changing one amplitude
changes one wave only.

Reference: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
generating synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
doi:10.1109/TBME.2003.808805.

Python counterpart of matlab/examples/modeling/example_ecg_gen_single_channel.m.
Reza Sameni (Python version 2026)
"""
import matplotlib.pyplot as plt
import numpy as np

from oset.ecg.modeling import ecg_gen_gmm
from oset.ecg.phase import phase_calculator, phase_shifter

# %% [markdown]
# ## Phase
# A 3-s phase signal at 1000 Hz: an impulse train at 1 Hz, starting at the 10th sample, gives a
# phase that is 0 at each impulse (`phase_calculator`). `phase_shifter` adds $\pi$ and wraps the
# result to $[-\pi, \pi)$, so the shifted phase is 0 half a cycle after each impulse: the R wave,
# whose kernel is centered at $\theta = 0$, falls at about 0.5, 1.5 and 2.5 s instead of on the
# impulses. A shift of $\pi$ places whole beats in the middle of the window, with the phase wrap
# (the cut between two beats) in the diastole.
# %%
N, fs = 3000, 1000
t = np.arange(N) / fs
f = 1  # impulse-train frequency (Hz)

peaks = np.zeros(N)
peaks[np.arange(9, N, round(fs / f))] = 1  # MATLAB 10:round(fs/f):N
phase, _ = phase_calculator(peaks)
teta = np.pi  # phase shift (rad)
pphase = phase_shifter(phase, teta)
r_samples = np.flatnonzero((pphase[:-1] < 0) & (pphase[1:] >= 0)) + 1  # upward zero crossings of pphase
print("impulses at", t[peaks == 1], "s; shifted phase 0 at", np.round(t[r_samples], 3), "s")

# %% [markdown]
# What to look for: the original phase (blue) is 0 at the impulses (black dotted lines); the shifted
# phase (red) is 0 half a cycle later (red dots), where the R waves will be.
# %%
fig, ax = plt.subplots(figsize=(14, 3.5), layout="constrained")
ax.vlines(t[peaks == 1], -np.pi, np.pi, colors="k", linestyles=":", linewidth=2, label="impulses (phase 0)")
ax.plot(t, phase, "b", linewidth=1, label="phase")
ax.plot(t, pphase, "r", linewidth=1.5, label="phase shifted by pi")
ax.plot(t[r_samples], pphase[r_samples], "ro", label="shifted phase = 0 (R waves)")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Phase (rad)")
ax.set_yticks([-np.pi, 0, np.pi], ["-pi", "0", "pi"])
ax.set_title("A shift of pi moves the phase origin, and so the R waves, half a cycle later")
ax.set_xlim(0, t[-1])
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.show()

# %% [markdown]
# ## Gaussian kernels
# Five kernels, example inputs: P at -90 degrees, Q at -10, R at 0, S at 15 and T at 100 (one beat
# is 360 degrees, so at 1 Hz one degree is 2.8 ms).
# %%
names = ["P", "Q", "R", "S", "T"]
alphai = np.array([0.1, -0.2, 1, -0.3, 0.05])  # mV
bi = np.array([0.3, 0.2, 0.2, 0.2, 0.5])  # rad
tetai = np.pi * np.array([-90, -10, 0, 15, 100]) / 180  # rad
theta_grid = np.linspace(-np.pi, np.pi, 1001)
print(f"{'wave':5s} {'alpha (mV)':>10s} {'b (rad)':>8s} {'theta (rad)':>11s}")
for k in range(5):
    print(f"{names[k]:5s} {alphai[k]:10.2f} {bi[k]:8.2f} {tetai[k]:11.3f}")

# %% [markdown]
# What to look for: each kernel (dashed) is one wave; their sum (thick gray) is the beat. The Q kernel
# is as wide as the R kernel and centered only 0.17 rad before it, so the Q wave does not show as a
# separate dip: it only lowers the left flank of the R wave. The S kernel, deeper and further from
# R, does show. Narrower Q and R kernels (smaller $b$) would separate them.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(theta_grid, np.ravel(ecg_gen_gmm(theta_grid, 0, alphai, bi, tetai)[0]), color="0.6", linewidth=4,
        label="sum: one beat")
for k in range(5):
    kern = np.ravel(ecg_gen_gmm(theta_grid, 0, alphai[k:k + 1], bi[k:k + 1], tetai[k:k + 1])[0])
    ax.plot(theta_grid, kern, "--", linewidth=1.5, label=f"kernel {names[k]}")
    ax.annotate(names[k], (tetai[k], alphai[k]), textcoords="offset points",
                xytext=(0, 6 if alphai[k] > 0 else -14), ha="center")
ax.set_xlabel("Cardiac phase (rad)")
ax.set_ylabel("Amplitude (mV)")
ax.set_title("Each Gaussian kernel shapes one wave; the Q kernel is hidden under the R kernel")
ax.set_xlim(-np.pi, np.pi)
ax.set_ylim(-0.4, 1.15)
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.show()

# %% [markdown]
# ## The synthetic ECG
# The sum of the kernels evaluated along the shifted phase.
# %%
ecg, _ = ecg_gen_gmm(pphase, 0, alphai, bi, tetai)
ecg = np.ravel(ecg)
print(f"R-wave peak {ecg[r_samples].max():.2f} mV (R kernel amplitude {alphai[2]:.2f} mV)")

# %% [markdown]
# What to look for: three identical beats, with the R waves at the zeros of the shifted phase
# (red dots) and the beat boundaries (the phase wrap) on the impulses. The R waves peak at about
# 0.74 mV, not at the 1 mV of the R kernel: the overlapping negative Q and S kernels subtract from it.
# %%
fig, ax = plt.subplots(figsize=(14, 3.5), layout="constrained")
ax.plot(t, ecg, "k", linewidth=1.5, label="synthetic ECG")
ax.plot(t[r_samples], ecg[r_samples], "ro", label="R waves (shifted phase = 0)")
ax.vlines(t[peaks == 1], -0.4, 1.1, colors="0.5", linestyles=":", label="impulses (phase wrap)")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Amplitude (mV)")
ax.set_title("Synthetic ECG: one beat per cycle, R waves half a cycle after the impulses")
ax.set_xlim(0, t[-1])
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.show()

# %% [markdown]
# ## Changing one kernel
# The T-wave amplitude (the last kernel) is raised from 0.05 to 0.3 mV; the other parameters are
# unchanged.
# %%
alphai_t = alphai.copy()
alphai_t[4] = 0.3  # mV
ecg_t = np.ravel(ecg_gen_gmm(pphase, 0, alphai_t, bi, tetai)[0])

# %% [markdown]
# What to look for: on one beat, the T wave grows; the P wave and the QRS complex are the same in
# both traces (the wide T kernel also lifts the end of the S wave a little).
# %%
fig, ax = plt.subplots(figsize=(14, 4), layout="constrained")
ax.plot(t, ecg, "k", linewidth=1.5, label="T amplitude 0.05 mV")
ax.plot(t, ecg_t, "r--", linewidth=1.5, label="T amplitude 0.3 mV")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Amplitude (mV)")
ax.set_title("Changing one kernel amplitude changes one wave: the T wave")
ax.set_xlim(t[r_samples[0]] - 0.45, t[r_samples[0]] + 0.5)
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.show()

# %% [markdown]
# Try changing a center $\theta_i$ (it moves a wave in time) or a width $b_i$ (it widens or narrows
# a wave), or a phase shift other than pi.
