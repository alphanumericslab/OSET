"""BioSemi BDF trial files: reading them, extracting the EEG and EMG trials, their EMG trend, and splitting a session.

The EMG/ERP toolbox of OSET works on BioSemi BDF recordings, one file per trial, with the EEG electrodes
followed by the EMG channels:

- `eeg_read_bdf` reads one BDF file: the samples (the raw 24-bit integers, ADC units), the number of channels,
  their labels, the sampling frequency, the gain (physical units per ADC unit) and the physical unit;
- `emg_trials_from_bdf` reads all the trial files of a subject and returns the EEG channels and the EMG
  channel of interest of every trial, with their drift removed (and, optionally, the movement onsets);
- `sig_trend` follows the trend of a signal through its successive local maxima and minima: on the rectified
  EMG it shows the rise of the muscle activity at the contraction;
- `task_separator` splits a MAT-file that holds the recordings of several tasks of one session into one
  MAT-file per task.

The original recordings of the toolbox are not public. Three trial files are written here, in a temporary
folder, from sample records: 10 s at 360 Hz, with four EEG channels (channels 1-4 of eeg_0003, 250 Hz,
interpolated linearly to 360 Hz) and one EMG channel (10-s excerpts of the muscle noise record noise_0003 of
the MIT-BIH Noise Stress Test Database, in ADC units, attenuated to 5 % before a contraction at 4.0, 4.5 and
3.6 s, as in `example_emg_quantification`). The samples are stored as 24-bit integers: EEG times 100 and EMG
times 1000, rounded. The header written here declares the physical unit uV, with a gain of 0.03125 uV per ADC
unit (the physical range over the digital range): the uV values shown are those that the file declares, an
illustration only, since the source records are in undocumented units (EEG) or ADC units (EMG).

What to look for: the header read back from the file; the EMG of each trial, much stronger after its
contraction; the trend of the rectified EMG, which jumps at the contraction. Try `emg_trials_from_bdf` with
'nodrift' (the drift is then removed from the EMG only).

Python twin of matlab/examples/emg/example_bdf_trials.m.
"""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.emg import emg_trials_from_bdf
from oset.generic.filters import sig_trend
from oset.io import eeg_read_bdf, task_separator

# %% [markdown]
# ## Trial files
# `write_bdf` writes a minimal BDF file (a 256-byte header, 256 bytes per channel, then 1-s data records of
# little-endian 24-bit integers); its physical range is +/-262144 uV for the digital range +/-8388608.
# %%


def write_bdf(path, signals, fs, labels):
    """Minimal BioSemi BDF writer: integer samples (channels x samples), 1-s records, fs samples per record."""
    def f(v, w):
        return str(v).encode("ascii").ljust(w, b" ")
    ns, n = signals.shape
    fs = int(fs)
    head = b"\xffBIOSEMI" + f("OSET example", 80) + f("OSET example", 80) + f("01.01.26", 8) + f("00.00.00", 8)
    head += f(256 * (ns + 1), 8) + f("24BIT", 44) + f(n // fs, 8) + f(1, 8) + f(ns, 4)
    for w, vals in ((16, labels), (80, ["electrode"] * ns), (8, ["uV"] * ns), (8, [-262144] * ns),
                    (8, [262143] * ns), (8, [-8388608] * ns), (8, [8388607] * ns), (80, ["HP:DC"] * ns),
                    (8, [fs] * ns), (32, [""] * ns)):
        head += b"".join(f(v, w) for v in vals)
    body = b"".join(signals[c, r * fs:(r + 1) * fs].astype("<i4").view(np.uint8).reshape(-1, 4)[:, :3].tobytes()
                    for r in range(n // fs) for c in range(ns))
    Path(path).write_bytes(head + body)


eeg = load_sample("eeg_0003")
emg = load_sample("noise_0003")
fs = emg["fs"]                       # 360 Hz: the rate of the files
trial_s = 10.0                       # trial length (s)
n = round(trial_s * fs)
onsets_true = [4.0, 4.5, 3.6]        # contraction onsets (s)
rest_gain = 0.05                     # EMG attenuation before the contraction
eeg_scale, emg_scale = 100.0, 1000.0  # scaling to the 24-bit integers of the file
labels = ["Fp1", "Fp2", "F3", "F4", "EXG1"]
t = np.arange(n) / fs
folder = tempfile.mkdtemp()
for k, t0 in enumerate(onsets_true):
    seg = emg["data"][0, k * n:(k + 1) * n]
    x_emg = np.where(t < t0, rest_gain, 1.0) * seg
    start = round(k * trial_s * eeg["fs"])
    te = np.arange(round(trial_s * eeg["fs"]) + 1) / eeg["fs"]  # one more sample, to cover the last time of t
    x_eeg = np.vstack([np.interp(t, te, eeg["data"][c, start:start + te.size]) for c in range(4)])
    sig = np.floor(np.vstack([eeg_scale * x_eeg, emg_scale * x_emg]) + 0.5)  # rounded, halves up
    write_bdf(Path(folder) / f"trial_{k + 1}.bdf", sig, fs, labels)
print("trial files:", " ".join(sorted(p.name for p in Path(folder).glob("*.bdf"))))

# %% [markdown]
# ## Reading one file
# All the records ('all') of trial 1, in the order of the file ('n': no reordering into the 10-20 system).
# %%
data, nchan, lab, txt, fs_bdf, gain, prefilt, dim = eeg_read_bdf(str(Path(folder) / "trial_1.bdf"), "all", "n")
data = np.asarray(data)
print(f"eeg_read_bdf: {int(nchan)} channels ({' '.join(str(s).strip() for s in lab)}), {data.shape[1]} samples, "
      f"fs = {float(fs_bdf):g} Hz, gain {float(gain):g} {np.ravel(dim)[0]} per ADC unit")
print(f"EMG samples 1-3 (ADC units): {' '.join(str(int(v)) for v in data[4, :3])}")
gain_uv = float(gain)  # uV per ADC unit, from the header

# %% [markdown]
# What to look for: the four EEG channels read back from trial 1, converted to uV (ADC units times the gain of
# the header), over the first 2 s: ordinary EEG traces, so the 24-bit samples were written and read back
# consistently (the large slow deflection at the very start is in the source record).
# %%
w2 = t < 2.0
fig, ax = plt.subplots(4, 1, figsize=(14, 8.8), sharex=True, layout="constrained")
for c in range(4):
    ax[c].plot(t[w2], gain_uv * data[c, w2], lw=0.8, color="k")
    ax[c].set_ylabel(f"{str(lab[c]).strip()} (uV)")
    ax[c].grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle("The EEG channels of trial 1 read back from the BDF file (first 2 s)")
plt.show()

# %% [markdown]
# ## EEG and EMG trials
# Three trials, four EEG electrodes, the EMG on channel 5 (index 4 in Python) and the EEG channels 1 and 2
# (indexes 0 and 1); 'drift' removes the drift of both. The onset detection of `emg_trials_from_bdf` is tuned
# for 2048 Hz recordings, so it is turned off (0) for these 360 Hz files. The figure shows the EMG of trial 1
# as stored in the file and after the drift removal of `emg_trials_from_bdf`, with the contraction onset: the
# slow drift is removed, and the muscle activity starts at the onset. The drift estimate also follows the
# sudden jump of the signal at the onset, which leaves a dip in the last 0.3 s before it: a known side effect
# of drift removal at abrupt changes.
# %%
eeg_data, emg_data, fs_trials = emg_trials_from_bdf(3, 4, 4, [0, 1], str(Path(folder) / "trial_%d.bdf"),
                                                    "drift", 0)
print(f"emg_trials_from_bdf: {len(eeg_data)} trials, EEG {np.shape(eeg_data[0])}, EMG {np.shape(emg_data[0])}, "
      f"fs = {float(fs_trials):g} Hz")
for k, t0 in enumerate(onsets_true):
    e = np.ravel(emg_data[k])
    ratio = np.std(e[t >= t0 + 0.5], ddof=1) / np.std(e[t < t0 - 0.5], ddof=1)
    print(f"trial {k + 1}: EMG standard deviation after / before the contraction: {ratio:.1f}")
fig, ax = plt.subplots(2, 1, figsize=(14, 5.6), sharex=True, layout="constrained")
ax[0].plot(t, gain_uv * data[4], lw=0.5, color="0.4")
ax[0].set_title("Trial 1, EMG channel EXG1 as read from the file (eeg_read_bdf)")
ax[1].plot(t, gain_uv * np.ravel(emg_data[0]), lw=0.5, color="tab:blue")
ax[1].set_title("After the drift removal of emg_trials_from_bdf")
for a in ax:
    a.axvline(onsets_true[0], color="r", ls="--", label="contraction onset")
    a.set_ylabel("EMG (uV)")
    a.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    a.grid(True)
ax[-1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# What to look for: the EMG of the three trials after the drift removal, each with its own contraction onset
# (4.0, 4.5 and 3.6 s, dashed): the muscle activity starts at a different time in each trial, which is what
# the movement-onset detection of `emg_trials_from_bdf` must find before the trials can be averaged.
# %%
fig, ax = plt.subplots(3, 1, figsize=(14, 6.6), sharex=True, sharey=True, layout="constrained")
for k, t0 in enumerate(onsets_true):
    ax[k].plot(t, gain_uv * np.ravel(emg_data[k]), lw=0.5, color="tab:blue")
    ax[k].axvline(t0, color="r", ls="--", label=f"onset {t0:.1f} s")
    ax[k].set_ylabel(f"trial {k + 1} (uV)")
    ax[k].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax[k].grid(True)
ax[-1].set_xlabel("time (s)")
fig.suptitle("The EMG of the three trials: the contraction starts at a different time in each")
plt.show()

# %% [markdown]
# ## Trend of the rectified EMG
# `sig_trend` places one trend value at the minimum of every (maximum, minimum) pair of |EMG| of trial 1. The
# figure shows the rectified EMG and its trend: the trend is low and flat at rest and jumps at the
# contraction onset.
# %%
e1 = np.abs(np.ravel(emg_data[0]))
trend, loc = sig_trend(e1)
trend, loc = np.ravel(trend), np.ravel(loc)
rise = np.mean(trend[t[loc] >= onsets_true[0]]) / np.mean(trend[t[loc] < onsets_true[0]])
print(f"sig_trend: {trend.size} trend values, first at sample {int(loc[0]) + 1} (1-based); "
      f"mean after / before the contraction: {rise:.1f}")
plt.figure(figsize=(14, 4))
plt.plot(t, gain_uv * e1, lw=0.4, color="0.6", label="|EMG|")
plt.plot(t[loc], gain_uv * trend, ".-", ms=3, lw=0.8, color="tab:orange", label="sig_trend")
plt.axvline(onsets_true[0], color="r", ls="--", label="contraction onset")
plt.title(f"Trend of the rectified EMG of trial 1: {rise:.1f} times higher after the contraction onset")
plt.xlabel("time (s)")
plt.ylabel("|EMG| (uV)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Splitting a session file into tasks
# A session file holds two tasks, 'rest' and 'grip', each with its data name and EEG (here 1 s of trial 1).
# `task_separator` writes one file per task, data_rest.mat and data_grip.mat, in the current folder (here the
# temporary folder).
# %%
session = np.empty((1, 2), dtype=object)
session[0, 0] = {"dataname": "rest.bdf", "eeg": data[:4, :round(fs)]}
session[0, 1] = {"dataname": "grip.bdf", "eeg": data[:4, round(fs):2 * round(fs)]}
cwd = os.getcwd()
os.chdir(folder)
try:
    sio.savemat("session.mat", {"data": session})
    names = task_separator("session")
    print("task files:", " ".join(str(s) for s in np.ravel(names)))
finally:
    os.chdir(cwd)
shutil.rmtree(folder)  # the temporary files

