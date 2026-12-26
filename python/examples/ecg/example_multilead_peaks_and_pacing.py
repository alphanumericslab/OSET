"""Multilead R-peak refinement and correction, and pacemaker spikes, on a 12-lead ECG.

The R-peaks of a 12-lead ECG are found on all the leads together, then corrected:

* `ecg_prefilter_diagnostic`: the diagnostic pre-filter of a 12-lead ECG (high-pass for the baseline
  wander, notch at the mains frequency when its line is found);
* `peak_det_refine_multilead`: moves each candidate R-peak to the maximum of the multilead energy (the
  sum over the leads of the squared ECG) and merges candidates closer than a refractory period;
* `peak_det_reject_low_energy`: removes the candidates whose QRS-band energy is much lower than that
  of the other beats (false detections);
* `peak_det_gap_search`: searches the gaps longer than the usual RR interval for missed beats.

Pacemaker spikes are then added to the record (narrow pulses 40 ms before each R-peak, as a ventricular
pacemaker would give) and processed by:

* `pace_spike_detect`: finds the spikes (fast, large, narrow deflections on several leads);
* `pace_spike_remove`: replaces the samples of each spike by an interpolation;
* `pace_spike_classify`: assigns each spike to a beat and a chamber (atrial or ventricular) from its
  distance to the R-peak.

What to look for: the false peaks added between the beats are removed, the deleted beats are found
again (within a few ms), and the spikes are found at the samples where they were added; the removal
leaves a residual of about 0.1 mV at the spikes. Try other positions of the
spikes, e.g. 160 ms before the R-peaks (atrial pacing).

Python twin of matlab/examples/ecg/example_multilead_peaks_and_pacing.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.denoising import ecg_prefilter_diagnostic
from oset.ecg.pacing import pace_spike_classify, pace_spike_detect, pace_spike_remove
from oset.ecg.peak_detection import (
    peak_det_gap_search,
    peak_det_likelihood,
    peak_det_refine_multilead,
    peak_det_reject_low_energy,
)


def one_based(idx):
    """Sample indexes printed 1-based, as in MATLAB."""
    return " ".join(str(int(v) + 1) for v in idx)


# %% [markdown]
# ## Data and pre-filter
# ecg_0006 is a PTB-XL record: 12 leads x 10 s at 500 Hz, stored as integers at 1000 per mV, i.e. in uV.
# The sample indexes are printed 1-based in both languages.
# %%
rec = load_sample("ecg_0006")
raw = rec["data"]  # uV
fs = rec["fs"]
t = np.arange(raw.shape[1]) / fs
x, info = ecg_prefilter_diagnostic(raw, fs)
print(info["text"])

# %% [markdown]
# ## Multilead refinement of the R-peaks
# The candidates are the consensus R-peaks of `peak_det_likelihood`; `peak_det_refine_multilead`
# searches the energy maximum within +/-100 ms of each candidate (about half a QRS complex either side)
# and merges peaks closer than 200 ms (a heart rate above 300 bpm is not physiological).
# %%
cand = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)
search_ms, refractory_ms = 100.0, 200.0  # ms
r, energy = peak_det_refine_multilead(x, fs, cand, search_ms, refractory_ms)
print("R-peaks:", one_based(r))

# %% [markdown]
# ## False and missed beats
# A false peak is added halfway between each pair of beats; `peak_det_reject_low_energy` removes the
# candidates with less than 2 % of the reference QRS-band energy (its default, an amplitude ratio of
# about 0.14). Then beats 3 and 6 are deleted; `peak_det_gap_search` searches the gaps longer than 1.6
# times the median RR interval (its default: a missed beat doubles an interval).
#
# The figure shows the multilead energy (the sum over the leads of the squared ECG, normalized to its
# maximum), on which these functions work: the false peaks (gray crosses) fall where the energy is low
# and are all rejected, the kept peaks sit on the energy maxima of the beats, and the two deleted beats
# (red stars) are found again on their maxima.
# %%
false_peaks = r[:-1] + np.diff(r) // 2
kept, removed = peak_det_reject_low_energy(x, fs, np.sort(np.r_[r, false_peaks]), energy_frac=0.02)
print(f"{len(false_peaks)} false peaks added, {len(removed)} removed; all the beats kept: {str(np.array_equal(kept, r)).lower()}")
deleted = [2, 5]  # beats 3 and 6 (0-based)
found, added = peak_det_gap_search(x, fs, np.delete(r, deleted), gap_factor=1.6)
print("deleted:", one_based(r[deleted]), " found again:", one_based(added))
e = energy / energy.max()  # normalized multilead energy
plt.figure(figsize=(12, 4.5))
plt.plot(t, e, "b", lw=0.8, label="multilead energy (normalized)")
plt.plot(t[false_peaks], e[false_peaks], "x", color="0.4", ms=10, mew=1.5, label="false peaks (rejected)")
plt.plot(t[kept], e[kept], "go", mfc="none", ms=10, label="kept by peak_det_reject_low_energy")
plt.plot(t[added], e[added], "r*", ms=14, label="deleted beats found by peak_det_gap_search")
plt.ylim(-0.05, 1.4)
plt.xlabel("time (s)")
plt.ylabel("energy (normalized)")
plt.title("Correction of the R-peaks: false peaks rejected, missed beats found (ecg_0006)")
plt.legend(loc="upper center", ncol=2, fontsize=9)
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Pacemaker spikes
# A spike of 3000 uV (3 mV, a typical unipolar pacing artifact on the surface ECG), one sample wide and
# of alternating polarity over the leads, is added 40 ms before each R-peak. `pace_spike_detect` finds
# them with its default thresholds; on the original record it finds none.
# %%
spikes_true = r - round(0.04 * fs)  # samples: 40 ms before each R-peak
sign = np.where(np.arange(12) % 2 == 0, 1.0, -1.0)[:, None]  # polarity alternating over the leads
spike_amp = 3000.0  # uV
paced = raw.copy()
paced[:, spikes_true] += spike_amp * sign
spikes, amp, extent, _ = pace_spike_detect(paced, fs)
print("added   :", one_based(spikes_true))
print("detected:", one_based(spikes))
print("spikes found in the original record:", pace_spike_detect(raw, fs)[0].size)

# %% [markdown]
# ## Spike removal and classification
# `pace_spike_remove` interpolates over the extent of each spike given by the detector.
# `pace_spike_classify` calls a spike ventricular when it precedes an R-peak by at most 120 ms (no QRS
# onsets are given here): every beat is ventricularly paced.
#
# The figure shows, above, three beats of lead II with the spikes and the detected spike positions, at the
# scale of the ECG (the 3 mV spikes run off it; the zoom is shaded); below, the zoom of 160 ms around the
# second spike: after the removal the trace follows the original ECG again, except for
# a small residual over the few samples of the spike.
# %%
clean = pace_spike_remove(paced, spikes, fs, extent=extent)
print(f"largest difference to the original record: {np.abs(clean - raw).max():.1f} uV")
chamber, beat_of_spike, beat_paced = pace_spike_classify(spikes, r, fs)[:3]
print("chambers   :", ", ".join(sorted(set(chamber))))
print("paced beats:", sum(b == "ventricular" for b in beat_paced), "of", len(r), "ventricular")
zoom = 0.08  # s: half-width of the zoom around the second spike
fig, ax = plt.subplots(2, 1, figsize=(12, 7))
ax[0].plot(t, paced[1] / 1000, lw=0.8, label="lead II with spikes")
ax[0].plot(t[spikes], np.full(len(spikes), -0.42), "r^", ms=8, label="detected spikes (pace_spike_detect)")
ax[0].axvspan(t[spikes[1]] - zoom, t[spikes[1]] + zoom, color="tab:blue", alpha=0.15, lw=0, label="the zoom")
ax[0].set_xlim(0, 3)
ax[0].set_ylim(-0.5, 1.0)  # mV: the ECG scale (the spikes go off it), with room for the legend
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("Pacemaker spikes added 40 ms before each R-peak (3 mV, off the scale), and their detection")
ax[0].legend(loc="upper center", ncol=3, fontsize=9)
ax[0].grid(True)
ax[1].plot(t, paced[1] / 1000, lw=1, label="with spike")
ax[1].plot(t, clean[1] / 1000, lw=2, label="spike removed (pace_spike_remove)")
ax[1].plot(t, raw[1] / 1000, "k:", lw=1.5, label="original")
ax[1].set_xlim(t[spikes[1]] - zoom, t[spikes[1]] + zoom)
ax[1].set_ylim(-0.4, 0.5)  # mV: the ECG scale (the spike goes off the scale)
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("amplitude (mV)")
ax[1].set_title("Zoom on the second spike: the removal restores the ECG")
ax[1].legend(loc="lower right", fontsize=9)
ax[1].grid(True)
plt.tight_layout()
plt.show()
