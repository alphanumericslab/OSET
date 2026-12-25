"""Write the test inputs of the LSIM ECG delineation chain to inputs/.

Run once; the files are committed:
  ecg_0005_60s.mat      first 60 s of lead 1 of QT database record ecg_0005 (250 Hz, mV)
  ecg_0007_lead2_20s.mat first 20 s of lead 2 of PTB record ecg_0007 (1 kHz, mV)
  ecg_0006_uv.mat              PTB-XL record ecg_0006 (12 leads I ... V6, 500 Hz) in microvolts
  lsim_beats.mat              6 synthetic two-feature beat segments with an on/off transition
                              (obs: 2 x 6 cell; init_1, init_2: 1 x 6 cells of 2 x m samples)

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import scipy.io as sio

HERE = Path(__file__).resolve().parent  # tests/reference
OUT = HERE / "inputs"
SAMPLES = HERE.parents[1] / "datasets" / "sample-data"

q = sio.loadmat(SAMPLES / "ecg_0005.mat")["data"]
sio.savemat(OUT / "ecg_0005_60s.mat", {"data": q[0:1, :250 * 60].astype(float)})
p = sio.loadmat(SAMPLES / "ecg_0007.mat")["data"]
sio.savemat(OUT / "ecg_0007_lead2_20s.mat", {"data": p[1:2, :20000].astype(float)})
val = sio.loadmat(SAMPLES / "ecg_0006.mat")["data"].astype(float)
sio.savemat(OUT / "ecg_0006_uv.mat", {"data": val})  # gain 1000/mV: digital values are microvolts

rng = np.random.default_rng(0)
B = 6
obs = np.empty((2, B), dtype=object)
i1 = np.empty((1, B), dtype=object)
i2 = np.empty((1, B), dtype=object)
for b in range(B):
    n, k = 30 + b, 12 + b
    d = np.r_[0.1 * rng.random(k), 1 + rng.random(n - k)]
    s = np.r_[0.2 * rng.random(k), 2 + rng.random(n - k)]
    obs[0, b], obs[1, b] = d[None], s[None]
    h = n // 2
    i1[0, b] = np.vstack([d[:h], s[:h]])
    i2[0, b] = np.vstack([d[h - 1:], s[h - 1:]])
sio.savemat(OUT / "lsim_beats.mat", {"data": obs, "init_1": i1, "init_2": i2})
sio.savemat(OUT / "lsim_beats_init_1.mat", {"data": i1})
sio.savemat(OUT / "lsim_beats_init_2.mat", {"data": i2})
print("written")
