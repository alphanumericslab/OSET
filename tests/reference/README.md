# Parity reference data

Shared by the Python and MATLAB test suites. The data are fixed references, written by the generators of this
folder: a contributor with MATLAB generates the outputs of a new or changed parity case
(`generate_reference`) and of a paired example (`example_reference`), as described in
[../README.md](../README.md#generating-the-reference-outputs-matlab).

| Generator | What it writes |
|---|---|
| `generate_reference.m` | `data/<function>/<case>.mat`: the MATLAB outputs of the parity cases (`generate_reference({'<function>', ...})`; every case without an argument), with the recorded random draws of the cases that have a `"random"` seed |
| `example_reference.m` | `examples/<domain>__example_<name>.mat`: the MATLAB variables of the paired examples of `examples/parity.json` (`example_reference({'<domain>/example_<name>'})`), each run from `rng('default')`; for the examples marked `"random": true`, with their recorded draws. An example that fails ends the run with an error and its previous reference is deleted |
| `make_inputs.m` | `inputs/<name>.mat`: the synthetic (fixed seeds) and real (from `datasets/sample-data`) input signals of the parity cases; calls `make_hrf_inputs.m` and `make_hrv_inputs.m` |
| `make_hrf_inputs.m` | The synthetic heart rate fragmentation series `inputs/hrf_synthetic_*.mat` |
| `make_hrv_inputs.m` | The synthetic heart rate variability series `inputs/hrv_synthetic_*.mat` |
| `make_wfdb_inputs.py`, `make_emg_inputs.py`, `make_lsim_inputs.py` | The WFDB test records, the BDF and EMG/ERP/connectivity trials, and the inputs of the LSIM delineation chain (Python, `python tests/reference/<script>`) |
| `make_python_reference.py` | `python_data/`: the Python reference cases of the functions from the ecg-diagnosis project (in the reference environment of `python_data/ORIGIN.md`) |

The MATLAB generators set up the toolbox themselves; run them from a clean path (`restoredefaultpath`), so that no
other OSET installation shadows the functions under test. The outputs of `python_data_measure/` were recorded once,
from the original ecg-diagnosis helpers, when these functions moved into OSET; they are fixed and are not regenerated.

| Path | Content |
|---|---|
| `cases/<function>.json` | Parity cases: function, domain, and per case the arguments and how each output is compared |
| `inputs/` | Synthetic and real test inputs (`<name>.mat`, variable `data`), created by `make_inputs.m` (real signals come from `datasets/sample-data`); WFDB test records by `make_wfdb_inputs.py` (with `wfdb/read_samp_outputs/`: the MATLAB outputs of OSET's archived WFDB reader `read_samp`, which the [WFDB-x](https://wfdb-x.org) reading must reproduce), BDF trials and EMG/ERP/connectivity trial sets by `make_emg_inputs.py`, the heart rate fragmentation test series by `make_hrf_inputs.m` (called by `make_inputs.m`) |
| `data/<function>/<case>.mat` | MATLAB reference outputs (`out_<name>`, recorded random draws `rng_*`), created by `generate_reference.m` |
| `data/extract_ecg_features/ecg_0006/` | The feature tables written by MATLAB's `extract_ecg_features` for the sample record `datasets/sample-data/ecg_0006.mat` with the default options (`leadwise_features/ecg_0006_features_leadwise.csv`, `multileads_features/ecg_0006_features_multileads.csv`; first distributed with the record in the ecg-diagnosis project); checked by `test_extract_ecg_features_writes_the_tables` (MATLAB, same text) and `test_extract_ecg_features_reproduces_the_reference_tables` (Python, same values); regenerate in MATLAB with `rng(42); extract_ecg_features(<sample-data>/ecg_0006.mat, tests/reference/data/extract_ecg_features/ecg_0006)` |
| `python_data/<function>/<case>.mat` | Python reference cases of the functions from the ecg-diagnosis project (2026): the output and the call that produced it (args, kwargs; format in `python/tests/stored_reference.py`), created by `make_python_reference.py` from the cases of `python/tests/ecg_reference_cases.py` (a 12-lead analysis chain on sample records ecg_0006 and ecg_0007, and synthetic signals), checked by `python/tests/unit/test_stored_references.py` (outputs, and every stored call repeated from the file alone); the MATLAB ports are tested against them |
| `python_data/ORIGIN.md` | Where the args and outputs of those cases come from: the reference environment (NumPy, SciPy, Python, platform) in which every stored call reproduces its output bitwise, and the largest differences in another environment |
| `ecg_diagnosis_data/<function>/<case>.mat` | Outputs of the original ecg-diagnosis code for the functions moved from it, for exactness checks (format of `python/tests/stored_reference.py`); each folder's `ORIGIN.txt` names the ecg-diagnosis commit and the generator (for `ecg_delineate_12lead`: `make_reference_from_ecg_diagnosis.py` in that folder; for the 12-lead detectors, `ecg_detections/`: `make_ecg_diagnosis_detections.py` in that folder; both import ecg_diagnosis and run only in an ecg-diagnosis environment) |
| `python_data/index_map.json` | Which inputs and outputs of those functions are 0-based indexes (a 1-based harness adds 1): `INDEX_ARGS` and `INDEX_OUTPUTS` of `python/tests/ecg_reference_cases.py`, written by `make_python_reference.py` |
| `python_data_measure/<function>/<case>.mat` | Reference cases of the measurement functions from ecg-diagnosis (step 3a): the call of each OSET case and its output, stored by `make_measure_calls.py` after checking it against the outputs of the original `ecg_diagnosis.measure` helpers (generator kept with the patch series, outside OSET); the cases are in `python/tests/ecg_measure_reference_cases.py`, the inputs in `python_data_measure/synthetic_beats.mat` and ecg_0006; checked by `python/tests/unit/test_ecg_measure_references.py` (outputs, and every stored call repeated from the file alone) |
| `python_data_measure/ORIGIN.md` | Where the step-3a calls and outputs come from: the reference environment in which every stored call reproduces its output bitwise, and the differences from the original helpers and in another environment |
| `python_data_measure/index_map.json` | Which inputs and outputs of the step-3a functions are 0-based indexes (`INDEX_ARGS` and `INDEX_OUTPUTS` of `python/tests/ecg_measure_reference_cases.py`), written by `make_measure_calls.py` |
| `examples/` | MATLAB outputs of the paired examples; `examples/parity.json` lists every example that exists in both languages, with the variables compared (MATLAB name -> Python name, `rtol`, optional `rtol_vars`, `random`) or with empty `vars` and a `reason` |
| `+oset_ref/` | MATLAB side of the case machinery (argument decoding, comparison, case runner) |
| `rng_recorder/` | Shims that record MATLAB's `rand`/`randn`/`randi` draws for replay in Python |

Argument encoding (JSON): numbers and lists are literal values (`{"value": v, "as_index": true}`: 1-based, possibly
fractional sample indexes, minus 1 in Python and kept float); `{"input": name}` loads
`inputs/name.mat` (options `row`, `slice`, `column`, `as_index`; a cell array becomes a Python list); `{"range": [a, b]}` and
`{"index": [...]}` are 1-based indexes (converted to 0-based in Python); `{"struct": {...}}`,
`{"cell": [...]}`, `{"special": "nan"}`, `{"func": "name"}` and `{"path": "file"}` encode
other MATLAB values. Output comparisons: `close` (with `rtol`/`atol`: |a - e| <= rtol * max|e| + atol; with
`"elementwise": true`, rtol * |e| + atol element by element, for outputs that span many decades), `exact`, `index`,
`sign_rows`/`sign_cols`, `cell[:kind]` (same number of cells; the kind of the elements, `close` by default), struct
`fields` (field -> kind, `"*"` for the others; the fields must be the same, a key that only Python returns is listed
in `"python_only"`), `skip` (with a `"reason"` when the output is skipped in every case of the function). The
comparison is in `python/tests/reference.py` and `+oset_ref/compare.m`, with the same rules in both languages:

- the function must return every listed output (a case may list only the first outputs, as a MATLAB call with
  fewer output arguments; the outputs of the MATLAB function that no case lists need a reason, `"unlisted_outputs":
  {"<name>": "<reason>"}` at the top of the case file);
- the shape is part of the reference: in MATLAB the size must be that of the stored output (a column does not match
  a row); in Python an output with two or more dimensions must have MATLAB's shape, a 1-D output matches a row or a
  column, and a documented layout difference is declared on the output (`"squeeze": true`, with a `"note"`);
- a case with `"expect_error": true` gives `"error_match"`, a regular expression that the error message must match
  in both languages; Python must raise a `ValueError` or `IndexError`, MATLAB the error whose identifier is stored
  with the reference (`error_identifier`, never empty; `error_message` is stored for information).

`python/tests/unit/test_reference_machinery.py` and `matlab/tests/unit/test_reference_compare.m` check that each of
these comparisons can fail, and that no case file leaves an output unchecked without a reason.

After a change of a function that is meant to change its results, or of a case, regenerate its MATLAB reference
outputs (`generate_reference`) and commit them with the change; only when a function or a case of the ecg-diagnosis
functions changes on purpose, regenerate their Python reference outputs too (`make_python_reference.py`, in the
reference environment named in `python_data/ORIGIN.md`, which is then updated). Regenerating an unchanged case
gives the same values, bitwise, as the committed file (only the creation date of the MAT-file header differs).
