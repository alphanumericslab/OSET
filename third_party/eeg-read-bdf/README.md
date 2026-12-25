# eeg_read_bdf: the BioSemi BDF reader of Gleb Tcheslavski

`eeg_read_bdf` reads the header and the data records of a BioSemi BDF file (the 24-bit variant of the
EDF format). Original MATLAB function by Gleb Tcheslavski, distributed with the
ERP_Connectivity_EMG_Analysis toolbox (E. Seraj, K. Mahalingam); OSET fixes (record length, header
field widths) and Python port: R. Sameni, 2026.

**Licence:** "Copyleft by Gleb Tcheslavski", the only licence statement of the original file ([LICENSE](LICENSE);
copies in `matlab/` and `python/`). It is kept under its author's terms, apart from OSET. OSET developers
ported and maintain it, but it is kept under its original licence.

| Folder | Content |
|---|---|
| `matlab/+oset_eeg_read_bdf/` | MATLAB package: `oset_eeg_read_bdf.eeg_read_bdf` |
| `python/` | Python package `oset-eeg-read-bdf` (import `oset_eeg_read_bdf`) |

OSET calls it through `eeg_read_bdf` (MATLAB `matlab/tools/io/`, Python `oset.io`) and
`emg_trials_from_bdf`. MATLAB: `setup_oset` adds `third_party/eeg-read-bdf/matlab` to the path
(without it: error `OSET:missingDependency`, `require_eeg_read_bdf`). Python: an optional package of
OSET, `pip install ./third_party/eeg-read-bdf/python` from the repository root (the folder that contains `python/`)
(without it: a `ModuleNotFoundError` with the install command, `oset._optional.require_eeg_read_bdf`).
