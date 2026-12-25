<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/oset-logo-dark.svg">
  <img src="docs/oset-logo-light.svg" alt="OSET: The Open-Source Electrophysiological Toolbox" width="100%">
</picture>

**OSET, the Open-Source Electrophysiological Toolbox**, is a collection of open-source tools and data
for biosignal generation, modeling, processing and filtering: the electrocardiogram (ECG),
including the fetal ECG, the electroencephalogram (EEG), the electromyogram (EMG), the
photoplethysmogram (PPG), acoustic and mechanical cardiac signals, and the methods they share
(blind source separation, signal quality indexes, Kalman filters and smoothers, statistics, machine
learning). OSET was created by Reza Sameni, its principal investigator and maintainer, as part of
his PhD thesis research (2003-2008); it has been developed and maintained since, with its first
release in June 2006 ([CONTRIBUTORS.md](CONTRIBUTORS.md)).

**Version 5.0.0** is a fundamental upgrade and redesign of OSET. It was built with AI-assisted
development, and it is unit tested in MATLAB and in Python. OSET v5 provides MATLAB and Python
implementations of the main toolbox functions, with the same names and, as far as each language
allows, the same argument order and defaults. Shared reference cases (the parity tests) check that
the two agree for the inputs and options they cover. See the function signatures (in each help and
in the user's manual), the match level of each function (in the folder READMEs) and the language
gaps ([docs/language_gaps.csv](docs/language_gaps.csv)) for differences in optional arguments,
supported methods and numerical results. Other languages may be supported in the future. Most
renamed MATLAB functions of OSET v4 and earlier have compatibility wrappers
([deprecations.csv](deprecations.csv)); the migration guide (the "Migration from version 4" chapter
of the user's manual) and [CHANGELOG.md](CHANGELOG.md) list the changed behaviour and the retired
functions.

The legacy OSET v4 toolbox is archived, frozen, on the branch
[v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived). It is not maintained.

- Website: <https://sameni.org/OSET/>
- User's manual (PDF): [docs/user-manual/oset-user-manual.pdf](docs/user-manual/oset-user-manual.pdf),
  built from the LaTeX sources of [docs/user-manual/](docs/user-manual/README.md).
- Licence: AGPL-3.0-or-later, with commercial licences available (see [Licence](#licence) and
  [COMMERCIAL.md](COMMERCIAL.md)).

> **Research software, not a medical device.** OSET is distributed for research and education. It
> is not a medical device, has not been cleared or approved by any regulatory agency, and must not
> be used for diagnosis, treatment or any other clinical decision.

## Installation

OSET is installed from a clone of its repository; the full instructions, with the optional
dependencies, are on the [Install](docs/install.md) page (and in the user's manual):

```bash
git clone https://github.com/alphanumericslab/OSET.git
cd OSET
pip install ./python                            # Python 3.10 or later
pip install "./python[wfdb-x]"                  # also reads WFDB (PhysioNet) records, with WFDB-x
pip install ./third_party/wavedet/python        # the wavedet delineator (GPL-2.0), used by the default 12-lead delineation
```

```matlab
run('matlab/setup_oset.m')     % MATLAB: puts OSET on the path and saves the path
```

WFDB (PhysioNet) records are read with [WFDB-x](https://wfdb-x.org), an optional dependency: the WFDB
library with native implementations in MATLAB/Octave, Python and five other languages, tested to give identical
results. In Python it is the package `wfdb-x` (`pip install wfdb-x`, imported as `wfdbx`), not the PhysioNet
`wfdb` package (python-wfdb); in MATLAB, add the `matlab` folder of a clone of WFDB-x to the path
([matlab/README.md](matlab/README.md#reading-wfdb-records-wfdb-x)).

```python
# installation check: R-peaks of a synthetic impulse train (one beat per second at 500 Hz)
import numpy as np
from oset.ecg import peak_det_local_search

fs = 500.0                       # sampling frequency (Hz)
ecg = np.zeros(4 * int(fs))
ecg[200::int(fs)] = 1.0          # one unit impulse per second, from sample 200
peaks, peak_indexes = peak_det_local_search(ecg, 1.2 / fs)  # initial rate 1.2 Hz
np.testing.assert_array_equal(peak_indexes, [200, 700, 1200, 1700])  # 0-based sample indexes
```

## Layout

Each language has its own folder, with the same structure; what both languages share is at the
top level.

| Folder | Content | Installed |
|---|---|---|
| `matlab/tools/` | MATLAB toolbox (`setup_oset.m` in `matlab/`) | on the MATLAB path (`setup_oset`) |
| `matlab/examples/`, `matlab/tests/` | MATLAB examples and tests | no |
| `python/src/oset/` | Python package (`python/pyproject.toml`) | `pip install ./python` |
| `python/examples/`, `python/notebooks/`, `python/tests/` | Python examples (paired with the MATLAB ones, same results), notebooks covering every Python function, and tests | no |
| `cpp/` | C/C++ sources (build them yourself; no binaries are shipped) | no |
| `tests/reference/` | Shared parity cases, inputs and MATLAB reference outputs (also of the paired examples) | no |
| `datasets/` | Sample records (`sample-data/`, unified MATLAB v4 format, inventory in its README) and ECG model parameters used by the examples | no |
| `benchmarks/` | Benchmarks of the ECG methods (fiducial points, R-peak detection, 12-lead measurements, ST level) on public databases, with their stored results and pages | no |
| `docs/` | The user's manual ([docs/user-manual/](docs/user-manual/README.md)), guides of the toolboxes included in OSET, conventions, and the functions available in one language only (`language_gaps.csv`) | no |
| `under-development/` | Experimental: work in progress and research scripts, grouped by application; not part of the API, no MATLAB/Python parity guarantee, may change or be removed | no |
| `third_party/` | Third-party tools and code, each under its own licence, not OSET's AGPL-3.0-or-later (the wavedet, JADE and BDF-reader packages that OSET calls; see its README) | wavedet and the BDF reader: optional, `pip install ./third_party/<tool>/python`; JADE: with `oset` |
| `devtools/` | Maintenance tools: generated READMEs, contributors, toolbox requirements, notebooks, dependency graph of the tests (see [CONTRIBUTING.md](CONTRIBUTING.md)) | no |

## Package organization

OSET is organized by **modality** (`ecg`, `eeg`, `emg`, `ppg`, `acoustic`), by **method family**
shared across modalities (`generic`, `bss`, `sqi`), plus `io` and `plot`. Large domains are split
into subpackages by **task**: every filter is in `generic.filters`, whatever its method, and the
name says the task first and the method last (`notch_filter_cls`, `notch_filter_kalman`,
`adaptive_filter_lms`, `adaptive_filter_rls`). The Python package and the MATLAB toolbox have the same tree:
`oset.ecg.peak_detection` is `python/src/oset/ecg/peak_detection/` and `matlab/tools/ecg/peak_detection/`.

```python
from oset.ecg.peak_detection import peak_det_likelihood  # a subpackage
from oset.ecg import peak_det_likelihood                 # the same function, domain level
import oset.ecg.delineation as deli                      # ECG delineation (LSIM-Deli, sum-of-Gaussians)
from oset.generic.filters import notch_filter_kalman     # every filter is in generic.filters
```

MATLAB has a single namespace: `setup_oset` adds every folder, so functions are called by name.

The domain-level import (`from oset.ecg import peak_det_likelihood`) is the stable interface: it stays the
same if a later release moves a function to another subpackage. MATLAB functions are called by name, so
such a move does not affect MATLAB code either.

| Domain | Subpackages |
|---|---|
| [`ecg`](python/src/oset/ecg/) — electrocardiogram (ECG) processing | `peak_detection`, `denoising`, `delineation`, `features`, `phase`, `beats`, `modeling`, `rhythm`, `morphology`, `pacing` |
| [`eeg`](python/src/oset/eeg/) — electroencephalogram (EEG) processing | `artifacts`, `erp`, `phase`, `connectivity`, `modeling` |
| [`emg`](python/src/oset/emg/) — electromyogram (EMG) processing: onset detection and quantification | — |
| [`ppg`](python/src/oset/ppg/) — photoplethysmogram (PPG) processing | — |
| [`acoustic`](python/src/oset/acoustic/) — acoustic and mechanical cardiac signals (phonocardiogram, seismocardiogram) | — |
| [`sqi`](python/src/oset/sqi/) — signal quality indexes (SQI) | — |
| [`bss`](python/src/oset/bss/) — blind and semi-blind source separation | `ica`, `periodic`, `spectral`, `nonstationary` |
| [`generic`](python/src/oset/generic/) — general-purpose signal processing | `filters`, `modeling`, `time_frequency`, `events`, `statistics`, `machine_learning`, `linear_algebra`, `resampling`, `noise`, `quantization` |
| [`io`](python/src/oset/io/) — reading and writing data files (binary signals, WFDB via the optional [WFDB-x](https://wfdb-x.org), MATLAB v4, BioSemi BDF) | — |
| [`plot`](python/src/oset/plot/) — plotting and reporting: multichannel data, ECG strip viewers and HTML reports | — |

Each domain and subpackage folder has a README listing its functions (MATLAB and Python, match level, authors).
The two ECG delineators, the ECG beat fitter and the EMG and EEG phase toolboxes have their own
guides in [docs/](docs/README.md) ([LSIM-Deli](docs/lsim-deli/README.md),
[GMM-Deli](docs/gmm-deli/README.md), [ECG beat fitter](docs/ecg-beat-fitter/README.md),
[EMG toolbox](docs/emg-toolbox/README.md), [EEG phase toolbox](docs/eeg-phase-toolbox/README.md)).

## Python and MATLAB conventions

- Same function name, argument order and defaults, with the differences shown in the
  signatures of the helps and the manual (e.g. Python keyword-only options that MATLAB takes
  positionally) and in [docs/language_gaps.csv](docs/language_gaps.csv). MATLAB optional
  arguments become Python keyword arguments, and `[]` corresponds to `None`.
- Multichannel data is **channels x samples** in both languages.
- Indexes are **0-based in Python** and 1-based in MATLAB.
- Eigenvector-based outputs (e.g. BSS separation matrices) are defined up to a
  sign.

## Documentation

The [user's manual](docs/user-manual/README.md) (PDF:
[docs/user-manual/oset-user-manual.pdf](docs/user-manual/oset-user-manual.pdf)) gives the
concepts, the toolboxes with their main functions and paired MATLAB and Python examples, and the
index of every function. Each function documents itself (`help <function>` in MATLAB, numpydoc docstrings in Python).
Each folder has a README: the toolbox folders (`matlab/tools/<domain>/[<subpackage>/]`,
`python/src/oset/<domain>/[<subpackage>/]`) list their functions with the match level between the MATLAB and Python versions and the authors;
`matlab/tools/deprecated/` lists the old names and their replacements; `python/notebooks/` lists
the notebooks by topic. The [function gallery](docs/function-gallery.md) shows, for every function, where to see
it in action: the Python notebooks, MATLAB examples and unit tests that use it. The functions available in one language only are listed, with the reason, in
[docs/language_gaps.csv](docs/language_gaps.csv).
The known open issues and the changes planned for the next minor and major releases are listed in
[docs/TODO.md](docs/TODO.md).

## Backward compatibility

Renamed MATLAB functions keep their old name in `matlab/tools/deprecated/`: each one warns and calls
its replacement (list: [deprecations.csv](deprecations.csv)). OSET v5 is the first official
Python release (the earlier `oset` 0.1 package was an unannounced preview): Python has no
deprecated names, aliases or former import paths, only the v5 names (for example
`oset.generic.filters.lp_filter_zero_phase`, `oset.generic.saturation_tanh`).

## Datasets

The sample records used by the examples, notebooks and tests are in
[datasets/sample-data/](datasets/sample-data/README.md), in one format for both languages (MATLAB v4
files `<modality>_<NNNN>.mat` with `data`, `fs` and `description`), with their sources and licences
in the inventory of its README; the Tokarev fetal ECG dataset and the ECG model parameters are
next to them ([datasets/](datasets/README.md)).

## Benchmarks

The ECG methods of OSET are scored on public annotated databases of PhysioNet (MIT-BIH, the noise
stress test, QTDB, LUDB, PTB-XL, the European ST-T database), with one report per benchmark and the
stored results ([benchmarks/](benchmarks/README.md)). The databases are not included: the benchmarks
read them from a local copy. The results pages:

- [Results overview](benchmarks/OVERVIEW.md): which method to use, for which reference, with the evidence
- [How to read the results](benchmarks/HOW-TO-READ.md) and the [protocol](benchmarks/PROTOCOL.md)
- [ECG fiducial points](benchmarks/ecg-fiducial-points/README.md): wave onsets, offsets and intervals
- [R-peak detection](benchmarks/ecg-r-peak-detection/README.md): beat detection, and under noise
- [12-lead measurements](benchmarks/ecg-12lead-measurements/README.md): the per-record values of a 12-lead report
- [ST level](benchmarks/ecg-st-level/README.md): the ST deviation

## Testing

```bash
pytest python/tests                      # Python (no MATLAB needed)
matlab -batch "run('matlab/tests/run_matlab_tests.m')"
```

The Python suite includes a code base gate (`python/tests/test_codebase.py`): the generated READMEs,
`CONTRIBUTORS.md`, the toolbox requirements of the MATLAB helps, the notebooks and the help headers
must be up to date with the code (the tools of [devtools/](devtools/README.md)). See
[tests/README.md](tests/README.md) and [CONTRIBUTING.md](CONTRIBUTING.md).

Golden reference outputs were generated by MATLAB and are committed under `tests/reference/data/`.
Functions that draw random numbers are tested by replaying MATLAB's draws.

```bash
pytest -m examples python/tests          # paired examples agree; notebooks run
python devtools/run_notebooks.py           # re-run the notebooks and save their outputs
```

## History

- Version 1.0 (June 2006): initial release
- Version 2.0 (May 2008): source separation algorithms added
- Version 3.0 (September 2012): fetal ECG data and fetal ECG extraction code added
- Version 3.14 (June 2018): public release of the Git repository on GitHub
- Version 4.0 (December 2023): code base revision initiated
- Version 5.0.0 (December 2026): redesign: MATLAB and Python twins with the same names, arguments and
  outputs, unit and parity tests in both languages, snake_case names (the v4 names are kept as deprecated
  wrappers), unified sample datasets and benchmarks; the legacy v4 code is on the branch
  [v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived) (see [CHANGELOG.md](CHANGELOG.md))

## Citation

R. Sameni, OSET: The Open-Source Electrophysiological Toolbox, 2006-2026.
<https://github.com/alphanumericslab/OSET>

## Licence

Copyright (C) 2006-2026 Reza Sameni and the OSET contributors ([CONTRIBUTORS.md](CONTRIBUTORS.md)).
OSET is distributed under the GNU Affero General Public License, version 3 or later
(AGPL-3.0-or-later; [LICENSE](LICENSE), [NOTICE](NOTICE)).

In plain terms: you may use OSET for any purpose, commercial included, study it, change it and
share it. If you distribute OSET or a work based on it, or let users interact with a modified
version over a network, you must offer them its complete source code under the same licence.
The licence text is authoritative.

**Commercial licences.** For uses that cannot meet the AGPL's terms (a proprietary product or
device, a closed-source service), OSET is also available under commercial licences: see
[COMMERCIAL.md](COMMERCIAL.md), or contact Reza Sameni at reza.sameni@gmail.com.
Contributions are accepted under the [Contributor License Agreement](CLA.md)
([CONTRIBUTING.md](CONTRIBUTING.md)).

OSET source files carry no per-file licence text: this licence covers them, including the
functions adapted from the ERP_Connectivity_EMG_Analysis toolbox (E. Seraj, K. Mahalingam; see
[docs/emg-toolbox/](docs/emg-toolbox/README.md)), from the Cerebral Signal Phase Analysis toolbox
(E. Seraj, R. Sameni: the EEG phase functions of `eeg.phase`, `plv_raw_sig` and `eeg_gen_ar`; see
[docs/eeg-phase-toolbox/](docs/eeg-phase-toolbox/README.md)) and from the chmm-lsim-karimi-toolbox
(S. Karimi: `gmm_pdf`, `gmm_pdf_fast`, `viterbi_chmm`, `em_lsim`, `chmm_cartesian_product`,
`im_para_eqhmm` of `generic.machine_learning`), included with their authors' permission.

**Only the tools under [third_party/](third_party/README.md) may carry a licence other than OSET's.
OSET developers may have contributed to porting or maintaining them, but they are kept under their
original licences, and a commercial licence of OSET does not cover them.** The ones OSET uses are
separate packages, called through OSET functions that hold none of their code: the wavedet port of
ecg-kit (GPL-2.0; `ecg_delineate_wavedet`, optional extra `wavedet`, not part of the OSET
packages), the JADE port (permissive, BSD-like, J.-F. Cardoso; `jade_r`, whose Python port ships
with the package in `oset/_third_party/jade/` with its licence file) and the BDF reader of
G. Tcheslavski (copyleft; `eeg_read_bdf`, optional extra `bdf`). The Tokarev fetal ECG dataset
([datasets/tokarev-fetal-ecg-dataset/](datasets/tokarev-fetal-ecg-dataset/README.md)) is
distributed under the GNU GPL, as stated by its donor. See [third_party/README.md](third_party/README.md)
and [NOTICE](NOTICE).

## Contributors

[CONTRIBUTORS.md](CONTRIBUTORS.md) opens with a note from the author on how OSET began and the people who
supported it, followed by the contributors, the parts each contributed, and the acknowledgements of the other
people who contributed to OSET and its earlier versions.

## Acknowledgement

The OSET project was supported by the American Heart Association Innovative Project Award
[23IPA1054351](https://doi.org/10.58275/AHA.23IPA1054351.pc.gr.171988) and Innovative Project Bridge Award
[26BIPA1622629](https://doi.org/10.58275/AHA.26BIPA1622629.pc.gr.243704).

## Code of conduct

See the [Code of conduct, diversity, equity, and inclusion statement](CODE_OF_CONDUCT.md).

## Contact

- Reza Sameni, Emory University Department of Biomedical Informatics. Web: <https://sameni.info>
- [The Alphanumerics Lab](https://sameni.org)
