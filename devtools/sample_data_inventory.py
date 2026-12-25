"""Write datasets/sample-data/README.md, the inventory of the sample records.

The inventory is generated from the records themselves (their data, fs and description
variables), so it stays in sync when records are added: put the new MAT-file in
datasets/sample-data (see the format in the README) and rerun this script. With --check, the
script only reports whether README.md is up to date (used by the unit tests).

Usage (from the repository root):
    python devtools/sample_data_inventory.py [--check]

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import scipy.io as sio

NEW = Path(__file__).resolve().parents[1]
DIR = NEW / "datasets" / "sample-data"
README = DIR / "README.md"

HEADER = """\
# Sample records

Real recordings used by the MATLAB and Python examples, notebooks and tests of OSET. The same
files are used, in the same way, by both languages. Synthetic signals are not stored here.

## Format

Every record is a MATLAB v4 MAT-file, readable by MATLAB, Octave, SciPy (`scipy.io.loadmat`) and
most other tools. It holds at least these variables:

| Variable | Content |
| --- | --- |
| `data` | samples, channels x samples (one row per channel) |
| `fs` | sampling frequency in Hz |
| `description` | what the record is: source database, content, channels, units |

Some records have more variables, listed in the table below:

- `channel_names`: comma-separated channel names, in the row order of `data`.
- `units`: comma-separated physical unit of each channel (e.g. `mV`), in the row order of `data`,
  when the source states it.
- `adc_gain`, `adc_zero`: for records kept as integer ADC samples (`int16`, or `int32` when the
  legacy values need more than 16 bits): physical value = (data - adc_zero) ./ adc_gain, per
  channel. MATLAB `load` returns double; SciPy returns the integer type (cast with
  `.astype(float)`). A few records keep float32 samples when that is lossless for the legacy data.
- `ann_*`: annotations, as 1-based sample indices (MATLAB convention; subtract 1 in Python).
- other record-specific signals, explained in the description.

`fs` is NaN when the sampling rate is not documented; the description then says so.

## Names

A record is named `<modality>_<NNNN>.mat`. Names are unique across the repository; the leading digit
of the four is the collection:

| Leading digit | Collection | Names |
| --- | --- | --- |
| 0 | this folder (`datasets/sample-data`) | `ecg_0001`, `fetal_ecg_0001`, ... numbered 0001, 0002, ... within each modality |
| 1 | the Tokarev noninvasive fetal ECG dataset ([`../tokarev-fetal-ecg-dataset/`](../tokarev-fetal-ecg-dataset/), same record format, its own README) | `fetal_ecg_1001` to `fetal_ecg_1026`, and `fetal_ecg_10KK_processed` |

The modalities and the order of the numbers in this folder:

| Prefix | Modality | Order of the numbers |
| --- | --- | --- |
| `ecg_` | adult ECG (single and multichannel, PTB, QTDB, PTB-XL, maternal reference ECG, filtered ECG) | single-lead records, then 2-lead, 12-lead, 15-lead (PTB), body-surface, maternal ECG |
| `fetal_ecg_` | fetal ECG: abdominal maternal/fetal mixtures and extracted fetal ECGs | multichannel mixtures, single-channel mixtures, recording A (abdominal channel, extracted fetal ECGs, five short segments), recording B (five short segments), other extracted fetal ECGs, NIFECGDB extraction, denoised fetal ECG |
| `eeg_` | EEG (with an EOG reference channel at most), ERP | single channel, Bonn, 31-channel, ERP and its templates |
| `eeg_ecg_` | multimodal EEG/EOG with ECG | EEG + ECG, EEG + EOG + ECG, I-CARE EEG + ECG (10000 samples) |
| `ehg_` | electrohysterogram | TPEHGT records, then Icelandic EHG records |
| `scg_` | seismocardiogram | |
| `speech_` | speech | |
| `noise_` | noise recordings | NSTDB baseline wander, electrode motion and muscle artifact, two 60 Hz dominated recordings |

Related records (the same recording or subject) are numbered next to each other and their
descriptions name each other. Names carry no subject initials, dates or database record
numbers. The records of OSET v4 and earlier were renamed in v5.0.0 (the v4 files are kept on the
branch `v4-archived` of the repository).

The noise records `noise_0001` to `noise_0003` are also shipped inside the toolboxes
(`python/src/oset/data`, `matlab/tools/generic/noise/data`, under their earlier names
`nstdb_*.mat`), because the functions that use them must work from an installed package; those copies are byte-identical to the records here.
Filter coefficients are in
[`../predesigned/`](../predesigned/).

## Loading

MATLAB (after `setup_oset`, which puts this folder on the path):

```matlab
rec = load('fetal_ecg_0001.mat');   % rec.data (8 x 2500), rec.fs (250), rec.description
```

Python (`python/examples/oset_examples.py`):

```python
from oset_examples import load_sample
rec = load_sample("fetal_ecg_0001")  # rec["data"] (8 x 2500, float), rec["fs"], rec["description"]
```

or, with SciPy only: `scipy.io.loadmat("fetal_ecg_0001.mat")`.

Records in other formats are converted to this one. WFDB records of PhysioNet, for example, are
read with [WFDB-x](https://wfdb-x.org) (see `matlab/examples/io/example_read_wfdb_record.m` and its Python twin) and saved
with their integer samples, `adc_gain`, `adc_zero`, `units` and `channel_names`.

## Adding a record

1. Save the record in this folder under the next free number of its modality, in MATLAB v4
   format, with the variables above (variable names of at most 19 characters, the v4 limit):
   `save('ecg_0014.mat', 'data', 'fs', 'description', '-v4')` in MATLAB, or
   `scipy.io.savemat("ecg_0014.mat", {...}, format="4")` in Python. The description states the
   source, the content, the channels and the units, without subject identifiers or dates.
2. Run `python devtools/sample_data_inventory.py` (from the repository root) to update this list.

Recordings recovered from the authors' machines for some research scripts of `under-development/`,
in their original format, are kept outside the public folder until they are verified and converted
to the format above. They are not part of this release.

The records converted from the legacy OSET sample files keep the data of OSET v4 (branch
`v4-archived`).

## Records

"""

MODALITIES = [("fetal_ecg_", "fetal ECG"), ("eeg_ecg_", "EEG + ECG"), ("ecg_", "ECG"), ("eeg_", "EEG"),
              ("ehg_", "EHG"), ("scg_", "SCG"), ("speech_", "speech"), ("noise_", "noise")]
# source database named in the description -> short name for the table
SOURCES = [("PTB-XL", "PTB-XL (PhysioNet/CinC Challenge 2021)"), ("PTB Diagnostic", "PTB (PhysioNet)"),
           ("QT Database", "QTDB (PhysioNet)"), ("Noise Stress Test", "NSTDB (PhysioNet)"),
           ("DaISy", "DaISy"), ("I-CARE", "I-CARE (PhysioNet/CinC Challenge 2023)"),
           ("Term-Preterm EHG", "TPEHGT (PhysioNet)"), ("Icelandic", "Icelandic EHG (PhysioNet ehgdb)"),
           ("Bonn University", "Bonn EEG"), ("Non-Invasive Fetal ECG", "NIFECGDB (PhysioNet)"),
           ("Congedo", "sample ERP data of M. Congedo")]


def describe(path: Path) -> dict:
    d = {k: v for k, v in sio.loadmat(path).items() if not k.startswith("__")}
    missing = {"data", "fs", "description"} - set(d)
    if missing:
        raise ValueError(f"{path.name}: missing {sorted(missing)}")
    ch, n = d["data"].shape
    fs = float(d["fs"].ravel()[0])
    return {"name": path.stem, "channels": ch, "samples": n, "fs": fs, "seconds": n / fs,
            "dtype": d["data"].dtype.name if d["data"].dtype.name in ("int16", "int32", "float32") else "double",
            "extra": [k for k in d if k not in ("data", "fs", "description")],
            "units": str(d["units"].ravel()[0]) if "units" in d else "",
            "description": str(d["description"].ravel()[0]).strip()}


def modality(name: str) -> str:
    return next(m for p, m in MODALITIES if name.startswith(p))


def source(desc: str) -> str:
    return next((s for key, s in SOURCES if key in desc), "not documented")


def units(r: dict) -> str:
    """The physical units of a record: its units variable, else as stated by its description."""
    d = r["description"]
    if r["units"]:
        return ", ".join(sorted(set(r["units"].split(","))))
    if "integer ADC units" in d:
        return "ADC units"
    if "physical units are not given" in d:
        return "ADC (gain given, unit not documented)"
    if "in mV" in d:
        return "mV"
    if "in microvolts" in d:
        return "uV"
    if "in physical units" in d:
        return "physical (unit not documented)"
    return "not documented"


def duration(s: float) -> str:
    if math.isnan(s):  # fs is NaN: no time axis
        return "-"
    return f"{s:.1f} s" if s < 120 else f"{s / 60:.1f} min"


def fmt_fs(fs: float) -> str:
    return "-" if math.isnan(fs) else f"{fs:g}"


def render() -> str:
    recs = [describe(p) for p in sorted(DIR.glob("*.mat"))]
    lines = [HEADER, "| Record | Modality | Channels x samples | fs (Hz) | Duration | Units | Source | Extra variables |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for r in recs:
        extra = ", ".join(f"`{e}`" for e in r["extra"]) + (f" ({r['dtype']} data)" if r["dtype"] != "double" else "")
        lines.append(f"| [`{r['name']}`](#{r['name']}) | {modality(r['name'])} | {r['channels']} x {r['samples']} | "
                     f"{fmt_fs(r['fs'])} | {duration(r['seconds'])} | {units(r)} | {source(r['description'])} | "
                     f"{extra} |")
    lines.append("")
    for r in recs:
        lines += [f"### {r['name']}", "", r["description"], ""]
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="only check that README.md is up to date")
    args = ap.parse_args()
    text = render()
    if args.check:
        ok = README.exists() and README.read_text() == text
        print("README.md is up to date" if ok else "README.md is out of date")
        sys.exit(0 if ok else 1)
    README.write_text(text)
    print(f"wrote {README.relative_to(NEW)}")


if __name__ == "__main__":
    main()
