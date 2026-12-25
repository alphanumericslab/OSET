"""Write small WFDB test records (formats 8, 16, 24, 32, 80 and 212) to inputs/wfdb/.

Run once; the records are committed. Each record has 2 channels x 60 samples with
known digital values, including the 'invalid sample' codes. They were the parity inputs of OSET's
archived WFDB reader read_samp; inputs/wfdb/read_samp_outputs/ holds its MATLAB outputs, which
WFDB-x (the reader OSET uses since 2026-12-21) must reproduce (test_io, both languages).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "inputs" / "wfdb"
rng = np.random.default_rng(15)
d = rng.integers(-900, 900, size=(2, 60))  # digital samples (channels x samples)


def header(name, fmt, gains, extra=""):
    lines = [f"{name} 2 250 60{extra}"]
    for ch, g in enumerate(gains):
        lines.append(f"{name}.dat {fmt} {g} 12 0 {int(d[ch, 0])} 0 0 ch{ch + 1}")
    (OUT / f"{name}.hea").write_text("\n".join(lines) + "\n# test record\n")


def interleave(a):
    return a.T.ravel()  # sample-major interleaving: s0c0, s0c1, s1c0, ...


OUT.mkdir(parents=True, exist_ok=True)
v = d.copy()
v[0, 5] = -2**15
(interleave(v).astype("<i2")).tofile(OUT / "rec16.dat")
header("rec16", 16, ["200(10)/mV", "100.5(-3)/uV"], " 10:20:30 01/02/2003")

(interleave(d).astype("<i2")).tofile(OUT / "rec16_nobaseline.dat")
header("rec16_nobaseline", 16, ["200", "100/mV"])

v = d.copy()
v[1, 7] = -2**31
(interleave(v).astype("<i4")).tofile(OUT / "rec32.dat")
header("rec32", 32, ["50(0)/mV", "25(5)/mV"])

(interleave(d // 8 + 128).astype("u1")).tofile(OUT / "rec80.dat")
header("rec80", 80, ["10(0)/mV", "10(2)/mV"])

s = interleave(d).astype(np.int64)
s12 = s & 0xFFF
b0 = s12[0::2] & 0xFF
b1 = ((s12[0::2] >> 8) & 0x0F) | ((s12[1::2] >> 4) & 0xF0)
b2 = s12[1::2] & 0xFF
np.stack([b0, b1, b2], axis=1).astype("u1").tofile(OUT / "rec212.dat")
header("rec212", 212, ["200(0)/mV", "200(0)/mV"])

v = interleave(d * 1000).astype(np.int64)
v[3] = -2**23  # WFDB invalid sample
v[5] = -2**22  # a valid value
u = v & 0xFFFFFF
np.stack([u & 0xFF, (u >> 8) & 0xFF, (u >> 16) & 0xFF], axis=1).astype("u1").tofile(
    OUT / "rec24.dat")
header("rec24", 24, ["2000(0)/mV", "1000(0)/mV"])

diffs = np.clip(np.diff(np.c_[np.zeros((2, 1), int), d // 20], axis=1), -127, 127)
(interleave(diffs).astype("i1")).tofile(OUT / "rec8.dat")
header("rec8", 8, ["5(0)/mV", "5(0)/mV"])
print(sorted(p.name for p in OUT.iterdir()))
