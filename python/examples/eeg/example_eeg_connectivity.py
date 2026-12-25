r"""EEG functional connectivity around an event: pairwise coherence, PLV, the PLV time course and its
chance level.

Functional connectivity measures how strongly the activities of two brain regions are coupled.
Two classical measures, computed between pairs of EEG channels in a frequency band, are:

* the magnitude-squared coherence (MSC), a frequency-domain correlation that depends on both the
  amplitudes and the phases of the two signals (`pw_coherence`);
* the phase locking value (PLV), $\mathrm{PLV} = |\frac{1}{N}\sum_n e^{j(\phi_1(n) - \phi_2(n))}|$,
  which only depends on the consistency of the phase difference (1: constant phase difference,
  0: random phase differences) (`pw_plv` for all the pairs, `tc_plv` for the time course of one
  pair or of one channel against all the others).

Both are dimensionless, between 0 and 1. The functions work on trials aligned on an event (a
movement onset in the original motor study) and return the measures in consecutive 1-s windows
around it, so that the connectivity before and after the event can be compared. The PLV phases are
estimated by the perturbed band-pass filters of `phase_est` (Seraj and Sameni, 2017), robust to the
phase jumps of the low-amplitude segments.

The original data (BioSemi BDF recordings of a motor task) are not public; this example cuts eight
4-s trials from a 31-channel EEG (eeg_0003, six channels used, upsampled to 2048 Hz, the rate of the
original recordings) with a pseudo event at 2 s, so the values illustrate the functions rather than
a physiological effect of the event.

What to look for: the coherence and PLV matrices are symmetric with ones on the diagonal; the two
measures are related but not equivalent (the coherence also depends on the amplitudes); and the PLV
of unrelated signals (channels taken from different trials) is far from 0 in 1-s windows of a
narrowband signal (about 0.55 to 0.67 here). This chance level is the reference against which a PLV
must be judged: before the event, the PLV of channels 1 and 2 (0.70) is within the chance range;
after it, the PLV (0.87) exceeds the surrogates, but the artefact of trial 1 right after the event,
common to all the channels, raises their phase locking, so this is no evidence of a neural coupling.
Try another band (e.g. [13, 30] Hz, beta), longer windows, or more
perturbations (`pertnum`).

References: J.-P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela, "Measuring phase synchrony
in brain signals," Human Brain Mapping, vol. 8, no. 4, pp. 194-208, 1999,
doi:10.1002/(sici)1097-0193(1999)8:4<194::aid-hbm4>3.0.co;2-c. E. Seraj and R. Sameni, "Robust
electroencephalogram phase estimation with applications in brain-computer interface systems,"
Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017, doi:10.1088/1361-6579/aa5bba. E. Seraj
and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional connectivity
MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

Python twin of matlab/examples/eeg/example_eeg_connectivity.m (sample record eeg_0003).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import resample
from oset.eeg.connectivity import pw_coherence, pw_plv, tc_plv

# %% [markdown]
# ## Trials
# Six EEG channels are upsampled from 250 Hz to 2048 Hz (the sampling rate for which the default
# windows of the functions were tuned) and eight 4-s trials are cut, with the pseudo event at 2 s.
# The functions filter the raw trials in the band themselves. Trial 1 has a large deflection (an eye
# blink or a movement artefact) just after its pseudo event.
# %%
eeg = load_sample("eeg_0003")
fs = 2048
up = resample(eeg["data"][:6], 1024, 125)  # 250 Hz -> 2048 Hz (MATLAB resample)
n_trials, L = 8, 4 * fs                    # eight trials of 4 s (8192 samples)
trials = [up[:, k * L:(k + 1) * L] for k in range(1, n_trials + 1)]
band = [8, 13]       # alpha band (Hz)
event = 2            # pseudo event time in each trial (s)
duration = [-1, 1]   # two 1-s windows: before and after the event
pertnum = 5          # perturbed filters of phase_est (more: smoother phases, longer run)

t = np.arange(L) / fs - event
fig, ax = plt.subplots(1, 1, figsize=(14, 5.5), layout="constrained")
for c in range(6):
    ax.plot(t, trials[0][c] / np.std(trials[0][c], ddof=1) - 4 * c, "k", linewidth=0.6)
ax.axvline(0, color="r", linestyle=":")
ax.set_yticks(-4 * np.arange(6))
ax.set_yticklabels([f"ch {c + 1}" for c in range(6)])
ax.set_xlabel("Time re event (s)")
ax.set_title("Trial 1: six EEG channels (each scaled to unit SD); the functions compare such pairs")
ax.grid(True)

# %% [markdown]
# ## Coherence and PLV matrices
# `pw_coherence` and `pw_plv` return one channel x channel matrix per 1-s window of [-1, 1] s around
# the event, averaged over the trials. The matrices of the window before the event are shown.
# %%
coh = pw_coherence(trials, fs, event, band, duration, "noplot")
plv = pw_plv(trials, fs, event, band, duration, pertnum, "noplot")
coh1, plv1 = coh[0], plv[0]
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5), layout="constrained")
for a, M, name in ((ax[0], coh1, "Magnitude-squared coherence"), (ax[1], plv1, "Phase locking value")):
    im = a.imshow(M, vmin=0, vmax=1, cmap="viridis")
    a.set_xticks(range(6))
    a.set_xticklabels([str(c + 1) for c in range(6)])
    a.set_yticks(range(6))
    a.set_yticklabels([str(c + 1) for c in range(6)])
    a.set_xlabel("Channel")
    a.set_ylabel("Channel")
    a.set_title(f"{name}, 8-13 Hz, -1 to 0 s")
    fig.colorbar(im, ax=a, label="dimensionless (0 to 1)")
fig.suptitle("Both matrices are symmetric with a unit diagonal")

# %% [markdown]
# ## Coherence vs PLV
# The 15 channel pairs in both windows: the PLV, which ignores the amplitudes, and the coherence,
# which weights the phase relation by them, are related but not equivalent (their correlation over
# the pairs is printed).
# %%
iu = np.triu_indices(6, 1)
coh_pairs = np.concatenate([C[iu] for C in coh])
plv_pairs = np.concatenate([P[iu] for P in plv])
fig, ax = plt.subplots(1, 1, figsize=(8, 5.5), layout="constrained")
ax.plot(coh_pairs[:15], plv_pairs[:15], "o", label="-1 to 0 s")
ax.plot(coh_pairs[15:], plv_pairs[15:], "s", label="0 to 1 s")
ax.plot([0, 1], [0, 1], "k:", linewidth=0.8)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_xlabel("Magnitude-squared coherence")
ax.set_ylabel("Phase locking value")
ax.set_title("15 channel pairs, 8-13 Hz")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
print("correlation of coherence and PLV over the pairs:", round(float(np.corrcoef(coh_pairs, plv_pairs)[0, 1]), 2))

# %% [markdown]
# ## PLV time course and its chance level
# `tc_plv` gives the PLV of channels 1 and 2 in each window, and of channel 6 against all the
# channels ('all'). The chance level is the PLV of unrelated signals with the same spectra: channel 1
# of each trial paired with channel 2 of the trial `shift` = 1, 2 or 3 trials later (trial-shuffling
# surrogates; their mean and maximum are shown). In a 1-s window an 8-13 Hz signal has only about
# ten cycles and its phase difference with another narrowband signal drifts slowly, so even
# unrelated channels have a PLV far above 0; averaging the PLVs of several trials does not remove
# this bias, as each trial's PLV is biased upwards. A PLV is meaningful only above this level (the
# numbers differ slightly between MATLAB and Python, whose perturbed filters use different random
# draws).
# %%
pair = tc_plv(trials, fs, event, band, duration, [0, 1], pertnum)
to_c6 = tc_plv(trials, fs, event, band, duration, "all", pertnum)
chance = np.zeros((3, 2))
for shift in range(1, 4):
    shuffled = [np.vstack([trials[k][0], trials[(k + shift) % n_trials][1]]) for k in range(n_trials)]
    chance[shift - 1] = np.ravel(tc_plv(shuffled, fs, event, band, duration, [0, 1], pertnum))
pair_chance = chance.mean(axis=0)
print("PLV of channels 1 and 2 per window:     ", np.round(pair, 3))
print("chance level (3 shuffles), mean and max:", np.round(pair_chance, 3), np.round(chance.max(axis=0), 3))

steps = ["-1 to 0 s", "0 to 1 s"]
fig, ax = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
w = 0.35
ax[0].bar(np.arange(2) - w / 2, np.ravel(pair), w, label="channels 1 and 2")
ax[0].bar(np.arange(2) + w / 2, pair_chance, w, yerr=[pair_chance - chance.min(axis=0), chance.max(axis=0) - pair_chance],
          capsize=4, label="chance: shuffled trials (mean, min-max)")
ax[0].set_xticks(range(2))
ax[0].set_xticklabels(steps)
ax[0].set_ylim(0, 1)
ax[0].set_ylabel("PLV (0 to 1)")
ax[0].set_title("tc_plv of one pair vs its chance level")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[0].grid(True, axis="y")
im = ax[1].imshow(to_c6, vmin=0, vmax=1, aspect="auto", cmap="viridis")
ax[1].set_xticks(range(2))
ax[1].set_xticklabels(steps)
ax[1].set_yticks(range(6))
ax[1].set_yticklabels([str(c + 1) for c in range(6)])
ax[1].set_ylabel("Channel")
ax[1].set_title("tc_plv 'all': channel 6 vs every channel")
fig.colorbar(im, ax=ax[1], label="PLV (0 to 1)")
plt.show()
