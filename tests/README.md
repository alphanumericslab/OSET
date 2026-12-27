# Tests

| Folder | Content |
|---|---|
| [reference](reference/) | Language-neutral parity cases (`cases/*.json`), their inputs, the MATLAB reference outputs and the paired-example references (`examples/`, with `examples/parity.json`) |
| [../python/tests](../python/tests/) | pytest suite: parity, unit, examples and code base gate tests |
| [../matlab/tests](../matlab/tests/) | MATLAB suite: parity and unit tests (`run_matlab_tests.m`) |

The shared reference data live here, at the top level, because both languages use them; each
language keeps its own test code in its folder (`python/tests/`, `matlab/tests/`).

## Running

```bash
pytest python/tests                                    # Python: everything below (no MATLAB needed)
pytest python/tests/test_parity.py                     # parity cases only
pytest -m examples python/tests                        # Python examples reproduce the MATLAB examples
matlab -batch "run('matlab/tests/run_matlab_tests.m')" # MATLAB: parity + unit tests
python devtools/impact.py --run all                    # only the tests affected by the files changed in the working tree
python devtools/impact.py -f <function> ... --run all  # those of the named functions (separate words)
```

In MATLAB, tests and development sessions put the toolbox on the path with `setup_oset('nosave')`, after
`restoredefaultpath` (the test runner and the reference generators do it themselves): `setup_oset` without an
argument saves the MATLAB path (`savepath`), which is for users who install OSET, not for a development clone.
The notebook tests (`python/tests/test_notebooks.py`) need the `dev` extra (nbformat, nbclient, ipykernel) and are
skipped, with that reason, without it; set `OSET_REQUIRE_NOTEBOOKS=1` in a run that must execute the notebooks (a
release run): missing packages (WFDB-x and the `third_party/` tools that a notebook uses included), kernel or data
are then failures, not skips.

## What is tested

1. **Parity** (`tests/reference/cases/<function>.json`): each case gives the inputs of a
   function call and how each output is compared (exactly, within a tolerance, up to a sign,
   or as 0-based vs 1-based indexes). The comparison also covers the number of outputs (a listed output
   that Python does not return is a failure), the shape (a column does not match a row; a 1-D Python output
   matches either), the fields of a structure and the number of cells; an expected error must carry the
   message given by the case (`error_match`), and the MATLAB error an identifier. An output that no case
   compares needs a reason in the case file (`python/tests/unit/test_reference_machinery.py`).
   MATLAB computes the reference outputs once
   (`tests/reference/generate_reference.m`, committed in `tests/reference/data/`); the Python
   suite compares the Python outputs with them, and the MATLAB suite re-runs MATLAB against
   them (regression test). Functions that draw random numbers are tested by replaying
   MATLAB's draws in Python. The match level of each function is in `devtools/function_index.csv`
   and in the README of its folder.
2. **Unit tests** (`python/tests/unit/`, `matlab/tests/unit/`): properties that do not need MATLAB
   reference data (shapes, invariants, known signals, errors), the deprecated names and the
   legacy Python import paths, and the sample record format.
3. **Examples** (`python/tests/test_examples.py`): the paired examples of `tests/reference/examples/parity.json`
   give the same results in both languages, on the variables listed there (same shape, NaN pattern and
   infinities, complex values as complex, finite values within the tolerance). Every example that exists in both
   languages must be listed, with its compared variables or with the reason why none is compared; the narration
   of the MATLAB and Python versions is written in parallel and is not compared word for word.
4. **Code base gate** (`python/tests/test_codebase.py`): the files generated from the code (folder
   READMEs, `CONTRIBUTORS.md`, the toolbox requirements in the MATLAB function documentation, the notebooks, the
   sample-data inventory) and the help headers are up to date (the `--check` of the tools of
   `devtools/`). The project rules are checked by the same gate (`devtools/rules.py`, one test per rule): every
   shipped MATLAB function and public Python function has a test (a parity case, or a test file that calls it;
   a name in a comment does not count), exists in both languages or is listed in `docs/language_gaps.csv`,
   is documented and is in its domain folder, the deprecated wrappers are complete, the code files have
   snake_case names and the package imports only its declared dependencies; and every function is shown in a
   notebook and in a MATLAB example (`devtools/function_gallery.py`). Exemptions, with a reason, are in
   `devtools/test_exemptions.csv`; the rules are described in `../CONTRIBUTING.md`.
5. **Dependent projects** (`python/tests/unit/test_ecg_diagnosis_compat.py`): every use the ecg-diagnosis project
   makes of OSET (its compatibility manifest, `python/tests/data/`) still resolves: the function exists, accepts
   the arguments passed and returns the keys, attributes and tuple arity read, checked on a real call.

## Adding a function

1. Add `tests/reference/cases/<function>.json` (inputs from `reference/inputs/` or inline values; the format is in
   [reference/README.md](reference/README.md)).
2. Generate its MATLAB reference outputs (below) and commit them with the case file.
3. Add unit tests for properties that parity cases do not cover, use the function in a
   notebook (`python/notebooks/`), and run `pytest` and the MATLAB suite.

## Generating the reference outputs (MATLAB)

The reference generators are in [reference/](reference/README.md); a contributor with MATLAB runs them
from the repository root:

```matlab
restoredefaultpath;                                  % no other OSET installation on the path
addpath('tests/reference');
generate_reference({'<function>'})                   % writes tests/reference/data/<function>/<case>.mat
example_reference({'<domain>/example_<name>'})       % a paired example of tests/reference/examples/parity.json
```

`generate_reference` adds the toolbox itself (`setup_oset('nosave')`), runs every case of the named functions (all
cases without an argument) and saves the outputs; cases with a `"random"` seed are run with the recording shims of
`reference/rng_recorder/`, and their MATLAB draws are saved for replay in Python. A new input signal is added to
`reference/make_inputs.m` (fixed seeds, so that the other inputs are written again unchanged) and created with
`make_inputs`. Then run the parity tests of the function in both languages
(`pytest python/tests/test_parity.py -k <function>` and the MATLAB suite) and commit the case file, the new inputs
and the outputs. Regenerate the outputs of an existing case only when a change is meant to change its results:
otherwise the regenerated files hold the same values as the committed ones (bitwise for nearly every case; only
the creation date in the MAT-file header differs; a few outputs of `peak_det_acoustic` and
`ecg_strip_viewer_waterfall` differ in the last bit from one MATLAB session to another), and there is nothing to
commit. `generate_reference` and `example_reference` end with an error when a case or an example fails (the stale
reference of a failed example is deleted), and an expected error without an identifier is such a failure. Without MATLAB, open the pull request with the case
file: its outputs are then generated by a reviewer with MATLAB before the merge.
