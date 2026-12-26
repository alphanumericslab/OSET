# Contributing to OSET

Contributions are welcome: bug reports, fixes, new functions, examples and documentation. Open an
issue first for a new function or a change of behavior, so that its name and place in the toolbox
can be agreed. Please follow the [code of conduct](CODE_OF_CONDUCT.md).

## License of contributions

OSET is distributed under the GNU Affero General Public License, version 3 or later
(AGPL-3.0-or-later, [LICENSE](LICENSE)), and also under commercial licenses
([COMMERCIAL.md](COMMERCIAL.md)). Contributions are accepted under the
[Contributor License Agreement](CLA.md): you keep the copyright in your work and give the author
the right to license it under both. You accept it by submitting a pull request and ticking its box
in the [pull request template](.github/pull_request_template.md).

## Setting up

From a clone of the repository (run the commands from the repository root, the folder that contains
`python/` and `third_party/`):

```bash
python -m venv .venv && source .venv/bin/activate
pip install ./third_party/wavedet/python ./third_party/eeg-read-bdf/python
pip install -e "./python[dev]"
```

MATLAB: `restoredefaultpath; addpath('matlab'); setup_oset('nosave')`. For development and for every test run,
call `setup_oset('nosave')`: it changes the MATLAB path for the current session only. Calling `setup_oset` without
arguments saves the path for future sessions (`savepath`); that is meant for users who install one copy of OSET,
and it would make your clone the OSET of every later session. The MATLAB test runner and the reference generators
already use `'nosave'`.

## One function, two languages

Every OSET function exists in MATLAB (`matlab/tools/<domain>/[<subpackage>/]<name>.m`) and in Python
(`python/src/oset/<domain>/[<subpackage>/]<name>.py`), with the same name, argument order, defaults
and outputs, and the same behavior (errors and warnings included). A function available in one
language only is listed, with the reason, in [docs/language_gaps.csv](docs/language_gaps.csv).

- **Names**: snake_case, the task first and the method last (`notch_filter_kalman`). A renamed
  function keeps its old name: add the row to [deprecations.csv](deprecations.csv) and run
  `python devtools/sync_deprecations.py`.
- **Data layout**: multichannel data are channels x samples; vectors are accepted in any orientation
  and returned in a consistent one. Sample indexes are 1-based in MATLAB and 0-based in Python.
- **Units**: the help states the units of every input and output (for example uV or mV, ms or s,
  Hz). Units are never assumed or defaulted inside a function, and there are no unit-scaling flags.
- **Sampling frequency**: `fs` is a float (Hz) and is never assumed to be an integer.
- **No hard-coded parameters**: tuning values (thresholds, window lengths, filter orders, priors)
  are inputs, set by the caller or the example; a default is allowed when the help gives it and
  justifies it.
- **Help layout**: first line, description of the method with its references (with DOIs when they
  exist), syntax, inputs and outputs with units, Requirements (MATLAB toolboxes, generated),
  Revision History and Authors; the MATLAB help and the Python docstring say the same. See
  [docs/code-comments.md](docs/code-comments.md); `python devtools/unify_headers.py` gives the headers
  the common layout.
- **Authors**: keep the original authors of the code you change, and add yourself.
- **Index**: add a row to [devtools/function_index.csv](devtools/function_index.csv) for a new function.

## Tests

A change comes with tests in both languages:

- **Unit tests**: `python/tests/unit/test_<name>.py` and `matlab/tests/unit/test_<name>.m`, checking
  properties of the result (not only that it runs), on synthetic signals or on the sample records
  of `datasets/sample-data/`.
- **Parity**: a case file `tests/reference/cases/<name>.json` makes both languages run the same
  calls and compare their outputs with the MATLAB reference outputs (see
  [tests/README.md](tests/README.md)). With MATLAB, generate the reference outputs of a new or changed
  case yourself: `restoredefaultpath; addpath('tests/reference'); generate_reference({'<name>'})` writes
  `tests/reference/data/<name>/`, and `example_reference({'<domain>/example_<name>'})` the reference of a paired
  example; commit them with the case file. Without MATLAB, say so in the pull request: a reviewer with MATLAB
  generates them before the merge.
- **Example and notebook**: a narrated example in `matlab/examples/` and `python/examples/` (same
  results in both languages), named `<domain>/example_<name>.m` and `<domain>/example_<name>.py`, and its
  notebook `python/notebooks/<domain>/example_<name>.ipynb` (`python devtools/example_notebooks.py`). The prefix
  `test_` is reserved for the automated tests; a hand-written topic notebook is
  `python/notebooks/<domain>/tutorial_<topic>.ipynb`.

Run them before opening a pull request:

```bash
pytest python/tests                                     # Python
matlab -batch "run('matlab/tests/run_matlab_tests.m')"  # MATLAB
python devtools/impact.py --run all                        # only the tests affected by your change
python devtools/impact.py -f <function> ... --run all       # or those of the named functions (separate words)
ruff check python devtools benchmarks                    # Python lint
bash cpp/run_tests.sh                                   # only if you change cpp/
```

## The devtools checks

Some files are generated from the code: the folder READMEs, `CONTRIBUTORS.md`, the toolbox
requirements in the MATLAB function documentation, the notebooks and the sample-data inventory. After a
change, run the generators of [devtools/](devtools/README.md) (`folder_readmes.py`, `contributors.py`,
`matlab_requirements.py`, `example_notebooks.py`, `function_gallery.py`, ...). Every new function must be
shown in a Python notebook and in a MATLAB example (see the [function gallery](docs/function-gallery.md)). `python/tests/test_codebase.py` (part of the
Python suite) fails when a generated file is out of date, and when a project rule is broken
(`python devtools/rules.py`: a function without a test, without its counterpart in the other language or a row in
`docs/language_gaps.csv`, without help, outside its domain folder, or an import that `python/pyproject.toml` does not
declare). After changing a Python example, re-run only its notebooks (`python devtools/run_notebooks.py <notebook> ...`;
`--all` re-runs every notebook and is never needed for one change).

## Pull requests

One topic per pull request. Fill in the checklist of the
[pull request template](.github/pull_request_template.md), including the confirmation that the
contribution is made under the [Contributor License Agreement](CLA.md). Never add patient data or private
recordings: tests and examples use the sample records of `datasets/sample-data/` or synthetic
signals. Code of other authors under other terms goes to `third_party/`, with its license file and a
row in [third_party/README.md](third_party/README.md).

## Sources only, no builds

OSET ships source code and the instructions to build it, never the builds: no executables, object files,
static or shared libraries, MEX files, Java classes or Python bytecode, in `third_party/` too. Code that must be
compiled (the C++ folders of `cpp/`, the MEX gateways, the MILCA programs of
`third_party/mutual-information-ica/`) comes with its build command in its README (a makefile or a `mex` line),
and users build it where they use it. The `.gitignore` of the repository ignores the usual build outputs; do not
force-add them.
