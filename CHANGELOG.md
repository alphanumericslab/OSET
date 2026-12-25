# Changelog

## 5.0.0 (December 2026)

A redesign of OSET.

- **MATLAB and Python twins.** The main toolbox functions exist in MATLAB (`matlab/tools/`) and in
  Python (package `oset`, `python/src/oset/`), with the same name and folder tree and, as far as each
  language allows, the same argument order, defaults and outputs. The functions available in one
  language only are listed, with the reason, in [docs/language_gaps.csv](docs/language_gaps.csv); the
  two signatures of each function (helps and user's manual) show the differences of optional
  arguments, and the match level of each function (folder READMEs) how closely the results agree on
  the shared reference cases.
- **Tests in both languages.** Unit tests in each language (`matlab/tests/`, `python/tests/`) and
  cross-language parity tests against shared reference data (`tests/reference/`): MATLAB reference
  outputs, recorded random draws replayed in Python, and the paired examples, which give the same
  results in both languages. The reference generators are shipped (`tests/reference/`), so that
  contributors with MATLAB generate the outputs of their parity cases. `oset.generic.random.rng(seed)`
  seeds the random draws of the Python functions as MATLAB's `rng(seed)`.
- **Sources only.** The repository ships source code and build instructions, never build outputs
  (executables, object files, MEX files).
- **New names.** Functions follow snake_case names that say the task first and the method last, in
  folders by modality (`ecg`, `eeg`, `emg`, `ppg`, `acoustic`), method family (`generic`, `bss`,
  `sqi`), `io` and `plot`. The v4 names keep working through deprecated wrappers that warn and call
  their replacement: the list is [deprecations.csv](deprecations.csv), the wrappers are in
  `matlab/tools/deprecated/`. OSET v5 is the first official Python release (the earlier `oset`
  0.1 package was an unannounced preview): Python ships only the new names, with no deprecated
  names, aliases or former import paths.
- **Documentation.** Every function has a help in a common layout, with units, defaults and
  references; every folder has a README listing its functions, their MATLAB/Python match level and
  authors; narrated examples and notebooks cover every function; guides of the included toolboxes
  are in [docs/](docs/README.md).
- **Datasets.** The sample records are unified in one format and naming (`<modality>_<NNNN>.mat`,
  variables `data`, `fs`, `description`), with an inventory in
  [datasets/sample-data/README.md](datasets/sample-data/README.md).
- **Benchmarks.** Benchmarks of the R-peak detectors and the ECG delineators on public databases,
  with their stored results ([benchmarks/](benchmarks/README.md)).
- **Licence.** OSET is distributed under the GNU Affero General Public License, version 3 or later
  (AGPL-3.0-or-later, [LICENSE](LICENSE)), and also under commercial licences
  ([COMMERCIAL.md](COMMERCIAL.md)); contributions are accepted under the
  [Contributor License Agreement](CLA.md).
- **Third-party code** is kept apart, under its own terms, in [third_party/](third_party/README.md).
- **Review notes.** The Revision History of a help, and some comments and tests, cite
  "matlab_issues item N": an issue of the review log of the conversion to version 5, kept by the
  maintainers and not part of this repository. The help itself states each change.
- **Open issues.** The known issues not fixed in this release, and the planned changes, are listed in
  [docs/TODO.md](docs/TODO.md).
- **Legacy code.** The OSET v4 tree is frozen on the branch
  [v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived).

## Earlier versions

- 4.0 (December 2023): code base revision initiated
- 3.14 (June 2018): public release of the Git repository on GitHub
- 3.0 (September 2012): fetal ECG data and fetal ECG extraction code added
- 2.0 (May 2008): source separation algorithms added
- 1.0 (June 2006): initial release
