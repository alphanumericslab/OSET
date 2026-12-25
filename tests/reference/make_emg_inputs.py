"""Write the test inputs of the EMG/ERP/connectivity functions (oset.emg) to inputs/.

Run once; the files are committed:
  emg_trial_1.bdf, emg_trial_2.bdf  BioSemi BDF trials (2048 Hz, 6 s, 1-s records; channels
                                    Fp1, C3, Cz, C4 (EEG), EXG1 (EMG burst) and Status)
  emg_trial_256hz_1.bdf, _2.bdf     the same kind of trials at 256 Hz (sampling-rate scaling)
  emg_trials_ma.mat                 3 EMG trials (cell): 10-s excerpts of the NSTDB 'ma' record
  erp_trials_p300.mat               4 EEG trials (cell): 6-s excerpts of channel 8 of the P300
                                    recording eeg_0004 (512 Hz)
  erp_curve.mat                     synthetic ERP curve (512 Hz, 5 s) with an ERD and an ERS
  emg_burst_2048hz.mat              EMG channel (EXG1) of emg_trial_1.bdf (digital values)
  eeg_trials_2048hz.mat             2 EEG trials (cell) of 6 channels x 4 s: eeg_0003 resampled
                                    from 250 Hz to 2048 Hz
  eeg_trials_2048hz_3ch.mat         the same trials, first 3 channels

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import scipy.io as sio
from scipy.signal import resample_poly

HERE = Path(__file__).resolve().parent  # tests/reference
OUT = HERE / "inputs"
SAMPLES = HERE.parents[1] / "datasets" / "sample-data"


def sample(name):
    return sio.loadmat(SAMPLES / f"{name}.mat")["data"].astype(float)


def cell(arrays):
    c = np.empty((1, len(arrays)), dtype=object)
    for i, a in enumerate(arrays):
        c[0, i] = np.atleast_2d(a)
    return c


def field(value, width):
    s = str(value).encode("ascii")
    assert len(s) <= width, (value, width)
    return s.ljust(width, b" ")


def write_bdf(path, signals, fs, labels, text):
    """BioSemi BDF (24-bit) with 1-s records; signals: channels x samples (digital values)."""
    ns, n = signals.shape
    nrec = n // fs
    head = b"\xffBIOSEMI" + field("X X X X", 80) + field(text, 80) + field("01.01.18", 8)
    head += field("10.00.00", 8) + field(256 * (ns + 1), 8) + field("24BIT", 44)
    head += field(nrec, 8) + field(1, 8) + field(ns, 4)
    per = [(16, labels), (80, ["Active electrode"] * ns), (8, ["uV"] * ns),
           (8, ["-262144"] * ns), (8, ["262143"] * ns), (8, ["-8388608"] * ns),
           (8, ["8388607"] * ns), (80, ["HP:DC; LP:417 Hz"] * ns), (8, [fs] * ns), (32, [""] * ns)]
    for width, values in per:
        head += b"".join(field(v, width) for v in values)
    assert len(head) == 256 * (ns + 1)
    body = bytearray()
    for r in range(nrec):
        for ch in range(ns):
            v = signals[ch, r * fs:(r + 1) * fs].astype("<i4")
            b = v.view(np.uint8).reshape(-1, 4)[:, :3]
            body += b.tobytes()
    path.write_bytes(head + bytes(body))


rng = np.random.default_rng(2018)
fs = 2048
t = np.arange(6 * fs) / fs
for trial, onset in ((1, 3.5), (2, 4.0)):
    eeg = np.vstack([200 * np.sin(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi))
                     + 50 * rng.standard_normal(t.size) + 300 * t for f in (10, 20, 11, 22)])
    burst = (t >= onset) * (1 - np.exp(-(t - onset).clip(0) / 0.2))
    emg = (100 + 2000 * burst) * rng.standard_normal(t.size) + 500 * np.sin(2 * np.pi * 0.3 * t)
    status = np.zeros(t.size)
    status[int(onset * fs):] = 1
    sig = np.rint(np.vstack([eeg, emg, status])).astype(int)
    write_bdf(OUT / f"emg_trial_{trial}.bdf", sig, fs, ["Fp1", "C3", "Cz", "C4", "EXG1", "Status"],
              f"Startdatum: trial {trial} of the OSET EMG test session")
    if trial == 1:
        sio.savemat(OUT / "emg_burst_2048hz.mat", {"data": sig[4:5].astype(float)})

ma = sample("noise_0003")[0]  # 360 Hz, 30 s
sio.savemat(OUT / "emg_trials_ma.mat", {"data": cell([ma[k * 3600:(k + 1) * 3600] for k in range(3)])})

p300 = sample("eeg_0004")[7]  # 512 Hz
starts = (10_000, 30_000, 50_000, 70_000)
sio.savemat(OUT / "erp_trials_p300.mat", {"data": cell([p300[s:s + 6 * 512] for s in starts])})

te = np.arange(5 * 512) / 512
erp = (10 + 0.2 * np.sin(2 * np.pi * 3 * te) - 4 * np.exp(-((te - 2.4) / 0.15) ** 2)
       + 5 * np.exp(-((te - 3.4) / 0.2) ** 2) + 3 * np.exp(-((te - 4.2) / 0.1) ** 2))
sio.savemat(OUT / "erp_curve.mat", {"data": erp[None, :]})

eeg31 = sample("eeg_0003")[:6]  # 250 Hz
up = resample_poly(eeg31, 1024, 125, axis=1)  # 2048 Hz
trials = [up[:, k * 8192:(k + 1) * 8192] for k in (1, 3)]
sio.savemat(OUT / "eeg_trials_2048hz.mat", {"data": cell(trials)})
sio.savemat(OUT / "eeg_trials_2048hz_3ch.mat", {"data": cell([x[:3] for x in trials])})

# The same kind of session at 256 Hz (sampling-rate scaling of emg_trials_from_bdf)
rng256 = np.random.default_rng(256)
t256 = np.arange(6 * 256) / 256
for trial, onset in ((1, 3.5), (2, 4.0)):
    eeg = np.vstack([200 * np.sin(2 * np.pi * f * t256 + rng256.uniform(0, 2 * np.pi))
                     + 50 * rng256.standard_normal(t256.size) + 300 * t256 for f in (10, 20, 11, 22)])
    burst = (t256 >= onset) * (1 - np.exp(-(t256 - onset).clip(0) / 0.2))
    emg = (100 + 2000 * burst) * rng256.standard_normal(t256.size) + 500 * np.sin(2 * np.pi * 0.3 * t256)
    status = np.zeros(t256.size)
    status[int(onset * 256):] = 1
    sig = np.rint(np.vstack([eeg, emg, status])).astype(int)
    write_bdf(OUT / f"emg_trial_256hz_{trial}.bdf", sig, 256, ["Fp1", "C3", "Cz", "C4", "EXG1", "Status"],
              f"Startdatum: trial {trial} of the OSET EMG test session at 256 Hz")
print("written")
