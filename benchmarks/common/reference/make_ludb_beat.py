"""Extract one LUDB beat and the human QRS annotations of every lead, for the conventions figure of the fiducial-point page
(benchmarks.common.figures_fiducial.fig_conventions).

The LUDB records stay outside the repository: set LUDB to the folder that holds RECORDS and data/ (LUDB 1.0.1 from
PhysioNet; its terms of use are on its PhysioNet page). Only one beat of four leads (scaled per lead, no amplitude kept) and the
per-lead QRS onset and end of that beat are written, to ludb_beat.csv and ludb_beat_marks.csv beside this script;
no patient detail is read or written.

    LUDB=/path/to/ludb/1.0.1 python benchmarks/common/reference/make_ludb_beat.py

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""
import csv
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LEADS = ["i", "ii", "iii", "avr", "avl", "avf", "v1", "v2", "v3", "v4", "v5", "v6"]
SHOWN = ["ii", "v1", "v3", "v5"]
RECORD = "1"          # the record and the beat (0-based among the annotated QRS of lead II)
BEAT = 2
WINDOW_MS = (-360, 640)
WFON, WFOFF, NORMAL = 39, 40, 1


def read_annotations(path):
    """[(sample, code)] of a WFDB (MIT format) annotation file."""
    w = np.fromfile(path, dtype="<u2")
    t, i, out = 0, 0, []
    while i < len(w):
        a, d = int(w[i]) >> 10, int(w[i]) & 0x3FF
        if a == 0 and d == 0:
            break
        if a == 59:  # SKIP: a 32-bit interval follows, high word first
            t += np.int32((int(w[i + 1]) << 16) | int(w[i + 2]))
            i += 3
            continue
        if a in (60, 61, 62):  # NUM, SUB, CHN
            i += 1
            continue
        if a == 63:  # AUX: d bytes follow
            i += 1 + (d + 1) // 2
            continue
        t += d
        out.append((t, a))
        i += 1
    return out


def qrs_marks(ann):
    """[(onset, peak, end)] of the QRS complexes: the '(' before and the ')' after each 'N'."""
    out = []
    for j, (t, a) in enumerate(ann):
        if a == NORMAL and 0 < j < len(ann) - 1 and ann[j - 1][1] == WFON and ann[j + 1][1] == WFOFF:
            out.append((ann[j - 1][0], t, ann[j + 1][0]))
    return out


def main():
    root = Path(os.environ["LUDB"]) / "data"
    head = (root / f"{RECORD}.hea").read_text().splitlines()
    nsig, fs = int(head[0].split()[1]), float(head[0].split()[2])
    sig = np.fromfile(root / f"{RECORD}.dat", dtype="<i2").reshape(-1, nsig).astype(float)
    peak = qrs_marks(read_annotations(root / f"{RECORD}.ii"))[BEAT][1]
    a, b = (int(peak + fs * w / 1000) for w in WINDOW_MS)
    t_ms = (np.arange(a, b) - peak) * 1000 / fs
    with open(HERE / "ludb_beat.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["t_ms"] + [f"lead_{x}" for x in SHOWN])
        cols = []
        for x in SHOWN:
            v = sig[a:b, LEADS.index(x)]
            v = v - np.median(v)
            cols.append(v / np.max(np.abs(v)))  # scaled per lead: the shape only
        for k in range(len(t_ms)):
            wr.writerow([f"{t_ms[k]:.0f}"] + [f"{c[k]:.4f}" for c in cols])
    with open(HERE / "ludb_beat_marks.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["lead", "qrs_onset_ms", "qrs_end_ms"])
        for x in LEADS:
            m = [q for q in qrs_marks(read_annotations(root / f"{RECORD}.{x}")) if abs(q[1] - peak) < fs * 0.1]
            if m:
                wr.writerow([x, f"{(m[0][0] - peak) * 1000 / fs:.0f}", f"{(m[0][2] - peak) * 1000 / fs:.0f}"])
    print("wrote reference/ludb_beat.csv and reference/ludb_beat_marks.csv")


if __name__ == "__main__":
    main()
