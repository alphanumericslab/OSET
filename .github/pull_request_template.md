## What and why

<!-- One topic per pull request. Refer to the issue it addresses. -->

## Checklist

- [ ] The change is made in both languages (MATLAB and Python), with the same name, arguments, defaults and outputs, or the gap is listed in `docs/language_gaps.csv`.
- [ ] Unit tests added or updated in both languages, and they pass (`pytest python/tests`; `matlab -batch "run('matlab/tests/run_matlab_tests.m')"`).
- [ ] New or changed parity cases are in `tests/reference/cases/`, with their MATLAB reference outputs (`tests/reference/generate_reference.m`; without MATLAB, say so: a reviewer generates them).
- [ ] The helps state the units of every input and output; `fs` is a float in Hz; no hard-coded tuning values (they are inputs); the help layout of `docs/code-comments.md`, with references and DOIs.
- [ ] A renamed function keeps its old name (`deprecations.csv`, `python devtools/sync_deprecations.py`).
- [ ] The generated files are up to date (`python devtools/folder_readmes.py`, `contributors.py`, `matlab_requirements.py`, `example_notebooks.py`; `python/tests/test_codebase.py` passes).
- [ ] `ruff check python devtools benchmarks` is clean; `bash cpp/run_tests.sh` passes if `cpp/` changed.
- [ ] No patient data or private recordings anywhere in the change; examples and tests use `datasets/sample-data/` or synthetic signals.
- [ ] Code of other authors under other terms is in `third_party/`, with its license file and a row in `third_party/README.md`.
- [ ] I submit this contribution under the Contributor License Agreement (`CLA.md`): I have the right to submit it, and the author may license it under the AGPL-3.0-or-later and under commercial licenses.
