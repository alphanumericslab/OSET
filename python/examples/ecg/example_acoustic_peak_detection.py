"""Heart beat detection in a seismocardiogram (SCG).

A seismocardiogram records the chest vibrations of the heart beats with an accelerometer; each beat is a
burst of low-frequency vibrations rather than a sharp wave, so the R-peak detectors of the ECG do not
apply. `peak_det_acoustic` (also used for phonocardiograms and 1-D Doppler signals) detects the beats in
five stages: a soft tanh saturation of the artefacts, a band-pass filter (here the wavelet filter, about
2 to 8 Hz at this sampling rate, the band of the SCG beat bursts), a power envelope (the geometric mean of
three moving RMS envelopes), the peaks of the envelope, and the beat-to-beat heart rate, smoothed by a
conditional median filter.

What to look for: the envelope has two humps per beat (two vibration bursts), and the detector keeps one
per beat; when it moves from one hump to the other, one beat-to-beat interval is lengthened and the
next shortened, and with the minimum distance used here a beat can be lost; the smoothed heart rate
replaces the largest of these jumps only. Try a smaller minimum
distance between peaks (peaks_min_dist) for faster heart rates.

Reference: O. T. Inan et al., "Ballistocardiography and seismocardiography: a review of recent advances,"
IEEE J. Biomed. Health Inform., 19(4):1414-1427, 2015, doi:10.1109/JBHI.2014.2361732 (the SCG waveform and
its systolic and diastolic complexes).

Python twin of matlab/examples/ecg/example_acoustic_peak_detection.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.acoustic import peak_det_acoustic

# %% [markdown]
# ## Data
# scg_0001: a seismocardiogram, 100 s at 100 Hz (source and amplitude unit not documented: amplitudes
# are in arbitrary units, a.u.). The record has no simultaneous ECG, so the detected beats cannot be
# checked against R-peaks; the figures below rely on the regularity of the beats instead.
# %%
rec = load_sample("scg_0001")
fs = rec["fs"]  # Hz
x = rec["data"][0]  # a.u.
t = np.arange(len(x)) / fs  # s

# %% [markdown]
# ## Beat detection
# The parameters are those recommended for SCG signals (the function's defaults, set here explicitly):
# the wavelet band-pass filter, a minimum of 0.6 s between beats (at most 100 bpm, a subject at rest),
# and a smoothed heart rate in which beats deviating by 20 bpm or more from the median of the +/-25
# neighbouring beats are replaced by that median. The function's own messages and figures are switched
# off. All the local maxima of the envelope (the humps) are also listed, to compare with the beats kept.
# %%
params = {"verbose": False, "plot_results": False, "plot_inst_freq": False,
          "filter_type": "WAVELET",  # SCG/Doppler band, about 2 to 8 Hz
          "peaks_min_dist": 0.6,  # s: at most 100 bpm
          "hr_max_jumps": 20.0,  # bpm: outlier deviation of the smoothed heart rate
          "hr_smoothing_window": 25}  # beats: half-width of the median window
out = peak_det_acoustic(x, fs, params)
peak_indexes, hr, hr_smoothed, sat, sat_bp, env = out[:6]
peak_indexes = np.asarray(peak_indexes, dtype=int)
humps = np.flatnonzero((env[1:-1] > env[:-2]) & (env[1:-1] >= env[2:])) + 1  # envelope local maxima (0-based)
replaced = np.flatnonzero(hr_smoothed != hr)  # beats whose heart rate was replaced
print(f"{len(peak_indexes)} beats, median heart rate {np.median(hr):.1f} bpm "
      f"(range of the smoothed rate {np.min(hr_smoothed):.1f} to {np.max(hr_smoothed):.1f} bpm)")
print(f"{len(humps)} envelope humps ({len(humps) / len(peak_indexes):.1f} per beat), median spacing "
      f"{np.median(np.diff(humps)) / fs:.2f} s")
print(f"{len(replaced)} beat-to-beat values replaced by the smoothed rate")
print("first beats at (s):", " ".join(f"{v:.2f}" for v in t[peak_indexes[:5]]))

# %% [markdown]
# ## From the raw SCG to one envelope peak per beat
# The figure shows 10 s: (top) the raw SCG, in which the beats are hard to tell apart; (bottom) the
# band-passed signal and its power envelope, with the detected beats on envelope maxima. What to look
# for: the band-pass filter turns the vibrations into regular bursts, about one second apart.
# %%
t_show = 10.0  # s: span shown
shown = t <= t_show
fig, ax = plt.subplots(2, 1, figsize=(14, 5.5), sharex=True)
ax[0].plot(t, x, lw=0.6, label="raw SCG")
ax[0].set_ylabel("SCG (a.u.)")
ax[0].set_title("The raw seismocardiogram (scg_0001, 100 Hz): the beats are hard to tell apart")
ax[0].set_ylim(np.array([-1, 1]) * 1.1 * np.max(np.abs(x[shown])))
ax[1].plot(t, sat_bp, lw=0.6, label="band-passed SCG")
ax[1].plot(t, env, "k", lw=1.5, label="power envelope")
ax[1].plot(t[peak_indexes], env[peak_indexes], "ro", label="detected beats")
ax[1].set_ylabel("band-passed SCG (a.u.)")
ax[1].set_title("After the band-pass filter: bursts about one second apart, the detected beats on envelope maxima")
ax[1].set_xlabel("time (s)")
ax[1].set_xlim(0, t_show)
ax[1].set_ylim(np.array([-1, 1]) * 1.1 * np.max(np.abs(sat_bp[shown])))
for a in ax:
    a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
    a.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Two humps per beat
# A closer look at three regular beats (4.4 to 7.3 s). An SCG beat holds two groups of vibrations: a
# systolic complex, around the opening of the aortic valve, and a diastolic complex, around its closure,
# a few hundred ms later (Inan et al., 2015). What to look for: the envelope has two humps per beat
# (open circles), 0.2 to 0.3 s apart, and the detector keeps one of them (filled), the larger one within
# the 0.6 s minimum distance. Without a reference ECG one cannot tell here which hump is the systolic
# complex.
# %%
z1 = (4.4, 7.3)  # s: three beats
in_z = (t >= z1[0]) & (t <= z1[1])
hz = humps[(t[humps] >= z1[0]) & (t[humps] <= z1[1])]
pz = peak_indexes[(t[peak_indexes] >= z1[0]) & (t[peak_indexes] <= z1[1])]
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t, sat_bp, lw=0.8, label="band-passed SCG")
ax.plot(t, env, "k", lw=1.5, label="power envelope")
ax.plot(t[hz], env[hz], "o", color="tab:green", mfc="none", ms=11, mew=1.5, label="envelope humps")
ax.plot(t[pz], env[pz], "ro", ms=7, label="detected beats")
for k in range(len(hz) - 1):
    if hz[k + 1] - hz[k] < 0.5 * fs:  # the two humps of one beat
        y = 1.15 * max(env[hz[k]], env[hz[k + 1]])
        ax.plot(t[hz[k:k + 2]], [y, y], "k|-", lw=1, ms=10)
        ax.text((t[hz[k]] + t[hz[k + 1]]) / 2, 1.05 * y, f"{(hz[k + 1] - hz[k]) / fs:.2f} s", ha="center",
                fontsize=9)
ax.set_xlim(*z1)
ax.set_ylim(np.array([-1, 1.3]) * 1.1 * np.max(np.abs(sat_bp[in_z])))
ax.set_xlabel("time (s)")
ax.set_ylabel("band-passed SCG (a.u.)")
ax.set_title("Each beat has two vibration bursts, so the envelope has two humps; one is kept per beat")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# The bars above the humps give the spacing of the two humps of each beat.
#
# ## The dip near 3 s: a beat lost between two detections
# Near 3 s the beat-to-beat heart rate drops to 48 bpm (intervals of 1.24 s and 1.17 s). What to look
# for: the envelope keeps its pairs of humps every 0.85 to 0.9 s, but the pair near 2.1 to 2.4 s gets no
# detection. The detections on either side sit on the facing humps of their beats (the second hump of
# the beat before, the first hump of the beat after), so the two humps of the beat between them are each
# within 0.6 s of a detection (peaks_min_dist) and both are rejected. With humps 0.2 to 0.3 s apart and
# beats about 0.85 s apart, the humps of one beat can all fall within 0.6 s of the detections of its
# neighbours, so this setting can lose a beat; a smaller minimum distance risks two detections per beat
# instead. A missed beat does not double one
# interval here because the detections also move between the two humps of their beats. Without a
# reference ECG this reading cannot be proven, but it is the one most consistent with the envelope. The
# labels are the intervals between detections.
# %%
z2 = (0.4, 6.0)  # s
in_z = (t >= z2[0]) & (t <= z2[1])
hz = humps[(t[humps] >= z2[0]) & (t[humps] <= z2[1])]
fig, ax = plt.subplots(figsize=(14, 4))
ax.plot(t, sat_bp, lw=0.8, label="band-passed SCG")
ax.plot(t, env, "k", lw=1.5, label="power envelope")
ax.plot(t[hz], env[hz], "o", color="tab:green", mfc="none", ms=11, mew=1.5, label="envelope humps")
ax.plot(t[peak_indexes], env[peak_indexes], "ro", ms=7, label="detected beats")
y_lab = 1.25 * np.max(env[in_z])
for k in np.flatnonzero((t[peak_indexes[:-1]] >= z2[0]) & (t[peak_indexes[1:]] <= z2[1])):
    ax.text((t[peak_indexes[k]] + t[peak_indexes[k + 1]]) / 2, y_lab,
            f"{(peak_indexes[k + 1] - peak_indexes[k]) / fs:.2f} s", ha="center", fontsize=9)
ax.set_xlim(*z2)
ax.set_ylim(np.array([-1, 1.4]) * 1.1 * np.max(np.abs(sat_bp[in_z])))
ax.set_xlabel("time (s)")
ax.set_ylabel("band-passed SCG (a.u.)")
ax.set_title("The 48 bpm dip near 3 s: the beat near 2.1 to 2.4 s is lost between two detections")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Heart rate over the whole record
# The beat-to-beat heart rate (60 / interval between detections) and the smoothed rate over the 100 s.
# What to look for: the values replaced by the smoothed rate (red crosses, joined to their replacement)
# are the jumps of 20 bpm or more from the local median; they come with an opposite jump of the next
# beat (a short interval and a long one, as the detections move between the two humps of the beats).
# %%
fig, ax = plt.subplots(figsize=(14, 4.5))
tp = t[peak_indexes]
ax.plot(tp, hr, "o", color="0.6", ms=4, label="beat-to-beat")
ax.plot(tp, hr_smoothed, lw=1.8, label="smoothed")
ax.plot(tp[replaced], hr[replaced], "rx", ms=9, mew=2, label=f"replaced ({len(replaced)} beats)")
ax.vlines(tp[replaced], hr[replaced], hr_smoothed[replaced], color="r", lw=0.8)
ax.set_xlim(0, t[-1])
ax.set_xlabel("time (s)")
ax.set_ylabel("heart rate (bpm)")
ax.set_title("The smoothed heart rate replaces the jumps of 20 bpm or more from the local median")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=9)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# In the second half of the record the beat-to-beat rate alternates between about 45 and 80 bpm: these
# jumps stay below 20 bpm from the local median and are kept, so the smoothed rate is not smooth there.
# They are a property of the detections (which hump of each beat is kept), not of the heart; a heart rate
# from this SCG is better read as an average over several beats, such as the median heart rate of the
# record (62.5 bpm).
