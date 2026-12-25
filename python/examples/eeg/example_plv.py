r"""Pairwise phase locking values (PLV) of three EEG segments, from precomputed phases and raw signals.

The phase locking value (PLV) between two signals measures the consistency of their phase
difference: $\mathrm{PLV} = |\frac{1}{N}\sum_n e^{j(\phi_1(n) - \phi_2(n))}|$, between 0 (no
locking) and 1 (constant phase difference). It is a common measure of functional connectivity in
EEG, and a feature of the brain-computer interface applications of Seraj and Sameni ("Robust
electroencephalogram phase estimation with applications in brain-computer interface systems,"
Physiol. Meas. 38(3):501-523, 2017, [doi:10.1088/1361-6579/aa5bba](https://doi.org/10.1088/1361-6579/aa5bba)); its reliability depends on that of the instantaneous
phases, which the robust estimators of that paper and of Sameni and Seraj ("A robust statistical
framework for instantaneous electroencephalogram phase and frequency estimation and analysis,"
Physiol. Meas. 38(12):2141-2163, 2017, [doi:10.1088/1361-6579/aa93a1](https://doi.org/10.1088/1361-6579/aa93a1)) address.

This example computes the pairwise PLVs of three EEG segments, from phases computed in advance
(`plv_phase_seq`) and directly from the raw signals with the ZPPP phase estimator at 8 Hz
(`plv_raw_sig`).

The three segments of the sample record (Bonn EEG database, set Z: surface EEG of healthy
volunteers with eyes open; Andrzejak et al., "Indications of nonlinear deterministic and
finite-dimensional structures in time series of brain electrical activity", Phys. Rev. E
64:061907, 2001, [doi:10.1103/PhysRevE.64.061907](https://doi.org/10.1103/PhysRevE.64.061907))
are three separate recordings, not simultaneous channels: their phases cannot be locked, so any
PLV between them is the chance level of a finite record, by construction. That level is not zero:
with about $K = B T$ independent phase samples in a band of width $B$ (Hz) over $T$ (s), the PLV of
independent phases is about $0.89/\sqrt{K}$ (the mean modulus of an average of $K$ random unit
phasors), higher for narrower bands and shorter records. A synthetic control
(two noisy sinusoids locked at 8 Hz and an independent noise) shows what locked and unlocked
pairs look like. The PLV was introduced by Lachaux et al., "Measuring phase synchrony in brain
signals", Hum. Brain Mapp. 8(4):194-208, 1999,
[DOI](https://doi.org/10.1002/%28SICI%291097-0193%281999%298%3A4%3C194%3A%3AAID-HBM4%3E3.0.CO%3B2-C).

What to look for: the PLV matrices are symmetric with a unit diagonal. Between the Bonn segments
the PLVs are small (chance level), whereas the locked synthetic pair has a PLV close to 1 and its
phase differences gather around the imposed lag. The PLVs from the precomputed phases and from
the raw signals differ because the phases are estimated with different filters. Try another
frequency of interest.

Python twin of matlab/examples/eeg/example_plv.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import randn
from oset.eeg import phase_est_trad, plv_phase_seq, plv_raw_sig

# %% [markdown]
# ## PLV matrices of the Bonn segments
# Three segments of the Bonn database (set Z, 173.61 Hz, in microvolts) and their precomputed
# phases. `PLV_raw` uses the ZPPP phase estimator at 8 Hz (band 8 +/- 2 Hz, 20 perturbed filters).
# %%
rec = load_sample("eeg_0002")
fs = rec["fs"]
PLV_phase = plv_phase_seq(rec["phase_legacy"])                     # from the precomputed phases
PLV_raw = plv_raw_sig("ZPPP", rec["data"], fs, 8, 4, None, 20)    # 8 Hz, from the raw signals
T = rec["data"].shape[1] / fs  # s: duration of the segments
K = 4 * T  # independent phase samples in the 4 Hz passband
print(f"chance level of the PLV of independent phases: about 0.89/sqrt({K:.0f}) = {0.89 / np.sqrt(K):.2f}")

# %% [markdown]
# ## A synthetic control
# Three signals of the same length and sampling frequency: $s_1$ an 8 Hz sinusoid (unit amplitude)
# plus white Gaussian noise of standard deviation `noise_sd`, $s_2$ the same sinusoid delayed by
# `lag` = $\pi/3$ rad plus independent noise (locked to $s_1$), and $s_3$ white Gaussian noise only
# (not locked to either). Their PLV matrix uses the conventional phase estimator ('Trad') in the
# same band.
# %%
f0 = 8.0            # Hz
noise_sd = 1.0      # noise standard deviation (the sinusoids have unit amplitude)
lag = np.pi / 3     # imposed phase lag (rad)
n = rec["data"].shape[1]
tt = np.arange(n) / fs
synth = np.vstack([np.sin(2 * np.pi * f0 * tt) + noise_sd * randn(1, n).ravel(),
                   np.sin(2 * np.pi * f0 * tt - lag) + noise_sd * randn(1, n).ravel(),
                   noise_sd * randn(1, n).ravel()])
PLV_synth = plv_raw_sig("Trad", synth, fs, 8, 4, None, None)
print("PLV, Bonn segments (raw, ZPPP):\n", np.round(PLV_raw, 3))
print("PLV, synthetic control (Trad):\n", np.round(PLV_synth, 3))

# %% [markdown]
# ## The three PLV matrices
# What to look for: on the same 0-1 colour scale, the off-diagonal PLVs of the Bonn segments
# (left, middle) are small, like the unlocked pairs of the synthetic control (right, pairs with
# $s_3$); only the locked synthetic pair $s_1$-$s_2$ is close to 1.
# %%
fig, axs = plt.subplots(1, 3, figsize=(14, 4.8), layout="constrained")
mats = ((PLV_phase, "Bonn, precomputed phases", "segment"), (PLV_raw, "Bonn, raw signals (ZPPP, 8 Hz)", "segment"),
        (PLV_synth, "Synthetic control (Trad, 8 Hz)", "signal"))
for ax, (P, ttl, lab) in zip(axs, mats):
    im = ax.imshow(P, vmin=0, vmax=1, cmap="viridis")
    for i in range(3):
        for j in range(3):
            ax.text(j, i, f"{P[i, j]:.2f}", ha="center", va="center", color="k" if P[i, j] > 0.5 else "w")
    ax.set_xticks(range(3), [str(k + 1) for k in range(3)])
    ax.set_yticks(range(3), [str(k + 1) for k in range(3)])
    ax.set_xlabel(lab)
    ax.set_ylabel(lab)
    ax.set_title(ttl)
fig.colorbar(im, ax=axs, label="PLV (dimensionless)", shrink=0.8)
fig.suptitle("Pairwise PLVs: chance level between separate recordings, close to 1 for a locked pair")
plt.show()

# %% [markdown]
# The Bonn PLVs from the precomputed phases (about 0.2) are higher than those from the raw signals:
# the legacy phases were computed with another filter, of unknown band. Both stay far below the
# locked synthetic pair; neither reflects a true coupling, since the segments were not recorded
# together.

# %% [markdown]
# ## The distribution of the phase differences
# The 8 Hz phases are estimated by `phase_est_trad` (band 8 +/- 2 Hz) and the phase differences
# are wrapped to $(-\pi, \pi]$; 2 s at each end are dropped (filter transients). The PLV is the
# length of the mean phasor of these differences.
#
# What to look for: for the locked synthetic pair (left) the differences gather around the imposed
# lag, $\phi_1 - \phi_2 = \pi/3$ (60 degrees); for two Bonn segments (right) they are spread around
# the whole circle.
# %%
def phase_8hz(v):
    """Instantaneous phase (rad) of v at 8 Hz, band 8 +/- 2 Hz."""
    return phase_est_trad(v, fs, 4, 8, None)[0][7]


keep = slice(round(2 * fs), n - round(2 * fs))
pairs = ((synth[0], synth[1], "Synthetic locked pair $s_1$, $s_2$", PLV_synth[0, 1]),
         (rec["data"][0], rec["data"][1], "Bonn segments 1 and 2", PLV_raw[0, 1]))
fig = plt.figure(figsize=(12, 5.6), layout="constrained")
for k, (a, b, ttl, plv) in enumerate(pairs):
    dphi = np.angle(np.exp(1j * (phase_8hz(a) - phase_8hz(b))))[keep]
    ax = fig.add_subplot(1, 2, k + 1, projection="polar")
    ax.hist(dphi, bins=36, color="C0" if k == 0 else "C1", alpha=0.8)
    mvec = np.mean(np.exp(1j * dphi))
    ax.annotate("", xy=(np.angle(mvec), np.abs(mvec) * ax.get_ylim()[1]), xytext=(0, 0),
                arrowprops={"arrowstyle": "->", "color": "k", "lw": 2})
    ax.set_title(f"{ttl}\nPLV (whole record) {plv:.2f}; mean phasor length {np.abs(mvec):.2f}")
fig.suptitle("Histograms of the 8 Hz phase difference $\\phi_1 - \\phi_2$ (black arrow: the mean phasor, scaled)")
plt.show()

# %% [markdown]
# A locked pair concentrates its phase differences around one angle, and the mean phasor is long;
# two separate recordings spread them around the circle, and the mean phasor is short. Its residual
# length is the chance level of a finite record: it shrinks as the record gets longer.
