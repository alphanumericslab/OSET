"""Multichannel synthetic ECG from a stochastic dipole (VCG) model on body surface electrodes.

Multichannel synthetic ECG with beat-to-beat variations: `vcg_gen_stochastic` generates a VCG
(the cardiac dipole) whose Gaussian kernel parameters (amplitudes, widths and centers) are drawn
again at every beat, each multiplied by a random factor uniform in 1 +/- 5% (a deviation of 10%),
and whose heart rate is drawn likewise with a deviation of 50% (a factor uniform in 1 +/- 25%).
The VCG is projected on eight body surface leads by the lead field of a dipole in an infinite
homogeneous medium, and random-walk (Brownian, 1/f^2) noise is added at an SNR of 20 dB. The model
is the three-dimensional extension (Sameni et al. 2007, https://doi.org/10.1155/2007/43407) of the
dynamical ECG model of McSharry et al. (2003, https://doi.org/10.1109/TBME.2003.808805), with the
beat-wise random parameters of Clifford, Nemati and Sameni (2010,
https://doi.org/10.1088/0967-3334/31/5/001).

The dipole amplitudes (the kernel amplitudes alpha) are in arbitrary units, so the leads are in
arbitrary units too (scaled by 1000 in the figures).

What to look for: the leads see the same dipole from different directions (different amplitudes
and polarities); the RR intervals spread between the bounds set by the heart rate deviation; and,
beat by beat, the waves of one lead change in amplitude, width and position, while the
deterministic generator `vcg_gen_direct_sum` repeats the same beat. Try smaller heart rate
deviations.

Python twin of matlab/examples/modeling/example_vcg_gen_stochastic.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # _dipole helper
from _dipole import ALPHA, THETA, B, add_noise, lead_field

from oset._compat import randn
from oset.ecg import peak_det_likelihood, vcg_gen_direct_sum, vcg_gen_stochastic
from oset.generic.linear_algebra import rotation_matrix_3d
from oset.plot import plot_multichannel_data

# %% [markdown]
# ## Parameters
# 20 s at 500 Hz, a mean heart rate of 45 bpm (0.75 Hz) and random-walk noise at an SNR of 20 dB.
# The beat-wise deviations are fractions: a deviation d draws a factor uniform in 1 +/- d/2.
# %%
N, fs, snr = 10000, 500, 20  # samples, sampling frequency (Hz), signal-to-noise ratio (dB)
F = 45 / 60            # mean heart rate (Hz)
teta0 = -np.pi / 3     # initial phase (rad)
F_deviations = 0.5     # beat-wise heart rate deviation (fraction)
amp_deviations = 0.1   # beat-wise kernel amplitude deviation (fraction)
width_deviations = 0.1   # beat-wise kernel width deviation (fraction)
center_deviations = 0.1  # beat-wise kernel center deviation (fraction)
H = lead_field(1.0)    # lead field of the eight electrode pairs (channels x 3)
NumCh = H.shape[0]

# %% [markdown]
# ## Leads, dipole and synthesis
# The noise-free leads are s0 = H VCG; the noisy leads s add the random-walk noise. For comparison,
# `vcg_gen_direct_sum` generates the deterministic dipole of the same kernels at the constant mean
# heart rate.
# %%
noise = np.cumsum(randn(NumCh, N), axis=1)  # random walk (1/f^2 noise)
DIP, phi = vcg_gen_stochastic(N, fs, F, F_deviations, ALPHA, amp_deviations, B, width_deviations, THETA,
                              center_deviations, teta0)
VCG = rotation_matrix_3d(0, 0, 0) @ np.vstack([DIP["x"], DIP["y"], DIP["z"]])
s0 = H @ VCG
s = add_noise(s0, noise, snr)
DIP_det, phi_det = vcg_gen_direct_sum(N, fs, F, ALPHA, B, THETA, teta0)
s0_det = H @ np.vstack([DIP_det["x"], DIP_det["y"], DIP_det["z"]])
t = np.arange(N) / fs

# %% [markdown]
# ## The eight leads
# What to look for: one dipole, eight views. Leads 2 and 6 are large with a positive R wave, leads
# 3 and 7 have a negative QRS and T wave, and leads 4 and 5 are about seventy times smaller than lead
# 6 (their electrodes are far from the heart). The noise is scaled to 20 dB below
# the power of each lead: a slow wander hardly visible at this scale (see the zoom below).
# %%
plot_multichannel_data(1000 * s, NumCh, "k", fs, "Eight leads of one stochastic dipole, random-walk noise at "
                       "20 dB SNR (a.u. x 1000)")
plt.show()

# %% [markdown]
# Each panel is one lead (arbitrary units x 1000; the panel number is the lead). The beats are
# irregularly spaced: the heart rate changes at every beat.
#
# ## R peaks of lead 2
# The R peaks of the noisy lead 2 are detected with `peak_det_likelihood`; the true R times are
# known from the generator, where the phase crosses 0 (the R kernels are centered at phase 0).
# What to look for: the detected peaks (circles) on the true R times (crosses), and the noise as a
# slow offset between the noisy and the noise-free lead.
# %%
ref_ch = 1  # lead 2 (MATLAB channel 2)
_, _, r_det, _ = peak_det_likelihood(s[ref_ch], fs)
r_det = np.asarray(r_det, dtype=int)
r_true = np.where((phi[:-1] < 0) & (phi[1:] >= 0))[0] + 1  # upward zero crossings of the phase
zoom = (t >= 4) & (t < 8)
plt.figure(figsize=(14, 3.5))
plt.plot(t[zoom], 1000 * s0[ref_ch, zoom], color="0.6", lw=3, label="noise-free lead 2")
plt.plot(t[zoom], 1000 * s[ref_ch, zoom], "k", lw=1, label="noisy lead 2 (SNR 20 dB)")
k = r_det[zoom[r_det]]
plt.plot(t[k], 1000 * s[ref_ch, k], "o", color="C3", ms=10, fillstyle="none", mew=2,
         label="R peaks (peak_det_likelihood)")
k = r_true[zoom[r_true]]
plt.plot(t[k], 1000 * s0[ref_ch, k], "x", color="C0", ms=10, mew=2, label="true R (phase = 0)")
plt.grid(True)
plt.xlabel("Time (s)")
plt.ylabel("Lead 2 (a.u. x 1000)")
plt.title("A 4-s zoom of lead 2: the detected R peaks fall on the true R times")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.tight_layout()
plt.show()
print(f"{len(r_det)} R peaks detected, {len(r_true)} true R peaks")
if len(r_det) == len(r_true):
    print(f"largest R timing error: {1000 * np.max(np.abs(r_det - r_true)) / fs:.0f} ms")

# %% [markdown]
# The detector finds every beat, within 2 ms of the true R times: the maximum of the lead moves a
# little with the noise and with the random widths of the kernels around phase 0. The random walk
# shows as a slowly changing offset between the noisy and the noise-free lead.
#
# ## RR intervals
# The heart rate of each beat is F times a factor uniform in [0.75, 1.25], so each beat lasts between
# 1/(1.25 F) = 1.07 s and 1/(0.75 F) = 1.78 s. An RR interval spans the second half of one beat and
# the first half of the next (R is at the middle of the beat, phase 0), so it stays within the same
# bounds. What to look for: the RR intervals jump from beat to beat within the bounds (dashed). Their
# expected value is ln(1.25/0.75)/(0.5 F) = 1.36 s, a little above 1/F = 1.33 s (dotted), since the
# mean of 1/factor is larger than 1; with about 15 beats the sample mean can fall on either side.
# %%
rr_det = np.diff(r_det) / fs
rr_true = np.diff(r_true) / fs
plt.figure(figsize=(14, 3.5))
plt.plot(np.arange(1, len(rr_true) + 1), rr_true, "s-", color="0.6", ms=9, lw=3, label="true (generator phase)")
plt.plot(np.arange(1, len(rr_det) + 1), rr_det, "o-", color="C3", label="detected (peak_det_likelihood)")
for v in (1 / (1.25 * F), 1 / (0.75 * F)):
    plt.axhline(v, color="k", ls="--", lw=1)
plt.axhline(1 / F, color="k", ls=":", lw=1, label="1/F (mean heart rate)")
plt.grid(True)
plt.xlabel("Beat number")
plt.ylabel("RR interval (s)")
plt.title("RR tachogram: a heart rate deviation of 50% spreads the RR intervals between 1.07 and 1.78 s")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.tight_layout()
plt.show()
print(f"RR intervals = {rr_det.mean():.3f} +- {rr_det.std(ddof=1):.3f} s (detected), "
      f"{rr_true.mean():.3f} +- {rr_true.std(ddof=1):.3f} s (true)")

# %% [markdown]
# The detected and true RR intervals agree to a few milliseconds.
#
# ## Beat-to-beat morphology
# Ten beats of the noise-free lead 2 are overlaid against the cardiac phase returned by the
# generators (one beat spans -pi to pi), so the different beat durations do not matter. What to look
# for: the stochastic beats (thin lines) differ in the height, width and position of their waves,
# around the single repeated beat of `vcg_gen_direct_sum` (thick line).
# %%
starts = np.where(np.diff(phi) < 0)[0] + 1  # the phase wraps from pi to -pi: a new beat
plt.figure(figsize=(14, 4.5))
for j in range(min(10, len(starts) - 1)):
    b = np.arange(starts[j], starts[j + 1])
    plt.plot(phi[b], 1000 * s0[ref_ch, b], lw=1, label="stochastic beats" if j == 0 else None)
starts_det = np.where(np.diff(phi_det) < 0)[0] + 1
b = np.arange(starts_det[0], starts_det[1])
plt.plot(phi_det[b], 1000 * s0_det[ref_ch, b], "k", lw=3, label="vcg_gen_direct_sum")
plt.grid(True)
plt.xlim(-np.pi, np.pi)
plt.xlabel("Cardiac phase (rad)")
plt.ylabel("Lead 2 (a.u. x 1000)")
plt.title("Ten beats of lead 2: the waves vary from beat to beat around the deterministic beat")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.tight_layout()
plt.show()

# %% [markdown]
# The T wave (phase about 1.2 to 2 rad) changes the most: in height and in position, since the
# center deviations are relative to the kernel centers and the T kernels sit far from phase 0. The R
# peak changes mostly in height (by a few percent): its main kernels are centered at or near phase
# 0, which a relative deviation barely moves. The P wave (phase about -0.9 rad) shifts slightly. The beats
# also overlap at the start and end of the beat (phase -pi and pi) only approximately:
# `vcg_gen_stochastic` integrates the derivative of the Gaussian sum, so a change of the kernels at
# the start of a beat can leave a small offset (see the notes of its help).
