# Installing OSET

OSET is installed from a copy (a clone) of its repository:

```bash
git clone https://github.com/alphanumericslab/OSET.git
cd OSET
```

The commands on this page are run from the root of that copy, the folder that holds `matlab/`,
`python/` and `third_party/`. The same instructions are in the
[user's manual](user-manual/README.md) (chapter "Installation").

## Python

### Requirements

The Python package `oset` needs Python 3.10 or later and four packages, which are installed with
it: NumPy (1.23 or later), SciPy (1.9 or later), PyWavelets (1.4 or later) and Matplotlib (3.5 or
later). It is pure Python and needs no compiler.

### Installing the package

```bash
pip install ./python                  # the package oset
pip install -e ./python               # or: editable, for development
python -c "import oset; print(oset.__version__)"
```

The package is imported as `oset`. Its subpackages follow the folders of the toolbox, and every
function of a subpackage is also available at the level of its domain:

```python
from oset.ecg.peak_detection import peak_det_likelihood   # a subpackage
from oset.ecg import peak_det_likelihood                  # the same function, domain level
from oset.generic.filters import notch_filter_kalman      # every filter is in generic.filters
```

After `import oset`, every domain is an attribute of the package (`oset.acoustic`, `oset.bp`, `oset.bss`, `oset.ecg`,
`oset.eda`, `oset.eeg`, `oset.emg`, `oset.generic`, `oset.io`, `oset.plot`, `oset.ppg`, `oset.resp`, `oset.sqi`); `bss`, `ecg`, `generic` and
`io` are loaded with the package, the others at their first use:

```python
import oset
phase = oset.eeg.phase_est            # no separate "import oset.eeg" is needed
```

### Optional dependencies

OSET installs and runs without its optional dependencies. A function that needs one imports it
only when it is called. If the dependency is missing, the function raises a `ModuleNotFoundError`
whose message names the function and the install command. OSET never falls back silently to
another implementation. The optional dependencies are declared as extras in
`python/pyproject.toml`:

| Extra | Package (license) | Needed by |
|---|---|---|
| `wfdb-x` | `wfdb-x` (LGPL-2.1-or-later), installed by pip | the functions that read WFDB (PhysioNet) records, such as `load_and_preprocess_ecg` |
| `wavedet` | `oset-wavedet` (GPL-2.0), from `third_party/wavedet/python` | `ecg_delineate_wavedet`, and the default 12-lead delineation and features |
| `bdf` | `oset-eeg-read-bdf` (the author's copyleft terms), from `third_party/eeg-read-bdf/python` | `eeg_read_bdf` and `emg_trials_from_bdf` |
| `dev` | all of the above, with pytest, nbformat, nbclient, ipykernel and ruff | the tests, the notebooks and the linter |

The extra `wfdb-x` installs [WFDB-x](https://wfdb-x.org) with pip:

```bash
pip install "./python[wfdb-x]"        # oset and WFDB-x
```

The two third-party packages, `oset-wavedet` and `oset-eeg-read-bdf`, are installed from the
clone, before or after `oset`:

```bash
pip install ./third_party/wavedet/python          # wavedet (GPL-2.0), optional
pip install ./third_party/eeg-read-bdf/python     # the BDF reader, optional
pip install -e "./python[dev]"                    # development: tests and every extra
```

The extra `dev` names the two third-party packages, so install them first, as above.

> **wavedet is GPL-2.0.** The wavedet delineator is distributed under the GNU General Public
> License, version 2, and is kept apart from OSET for that reason, so that an installation without
> it holds no GPL-2.0 code ([third_party/](../third_party/README.md)). The default 12-lead
> delineation (`ecg_delineate_12lead`) and features (`ecg_features_12lead`) run it in their
> fusion. Without the package, they stop with an error that gives the install command and names
> the option `wavedet='exclude'`. That option runs the fusion on the other methods only, with a
> warning that the results differ.

The JADE port `jade_r` (BSD-like license) and the SOBI implementation `sobi` (BSD-3-Clause) are
part of the package, in `python/src/oset/_third_party/jade/` and
`python/src/oset/_third_party/sobi/` with their license files, and need no extra.

## MATLAB

### Setup

The MATLAB toolbox is plain MATLAB code. After cloning the repository, run `setup_oset` once,
from any folder:

```matlab
run('matlab/setup_oset.m')     % from the repository root, once (the path is saved)
setup_oset('nosave')           % or: for this session only
help peak_det_likelihood       % the help of any function
```

`setup_oset` adds these folders to the MATLAB path and saves the path (`savepath`):

- the toolbox: `matlab/tools/` and its subfolders, including `matlab/tools/deprecated/` for the
  old names;
- the examples: `matlab/examples/`;
- the datasets: `datasets/`;
- the MATLAB folders of the third-party tools: every `third_party/<tool>/matlab` (and
  `third_party/<tool>/<part>/matlab`) folder, that is the wavedet port, the JADE port
  (`third_party/jade/oset-port/matlab`), the SOBI implementation
  (`third_party/sobi/oset-port/matlab`) and the BDF reader.

When the path cannot be saved, it explains how to add OSET in `startup.m` instead. It warns about
OSET functions shadowed by other folders on the path, such as an older OSET installation.
`setup_oset('remove')` removes OSET from the path. MATLAB has a single namespace: once a function
is on the path, it is called by its name, whatever its folder.

### MathWorks toolboxes

OSET installs and runs without any MathWorks toolbox, and most functions need only base MATLAB.
Some functions call toolbox functions, most often from the Signal Processing Toolbox, then the
Wavelet, Statistics and Machine Learning, Optimization and DSP System toolboxes. Each of these
functions states it in a `Requirements:` section of its help; the full table is in
[matlab/README.md](../matlab/README.md#required-matlab-toolboxes). Without the toolbox, such a
function stops with MATLAB's own error (`Undefined function ...`) when it reaches the call. The
Parallel Computing Toolbox only speeds up `parfor` loops, which run serially without it. The
Python package needs none of these toolboxes.

### Optional dependencies

As in Python, a function needs an optional dependency only if it uses it. Without the dependency,
the function stops with the error `OSET:missingDependency`, whose message explains how to install
it:

- **WFDB-x** (WFDB records): a copy of <https://github.com/alphanumericslab/wfdb-x> (plain MATLAB
  code, MATLAB R2019b or later). Add its `matlab` folder, the one that holds the package `+wfdbx`,
  to the path (`addpath`, then `savepath`).
- **wavedet** and the **BDF reader**: their MATLAB packages are in the clone
  (`third_party/wavedet/matlab`, `third_party/eeg-read-bdf/matlab`), and `setup_oset` adds each of
  them to the path when it is present. Without the wavedet package on the path,
  `ecg_delineate_wavedet` and the default 12-lead functions stop with `OSET:missingDependency`.
  The 12-lead functions run without it with the option `'wavedet', 'exclude'`.

## C/C++ sources

The C/C++ implementations of some filters are kept as source code, with build scripts. They are
not needed by the MATLAB toolbox or the Python package. See [cpp/README.md](../cpp/README.md).

## Checking the installation

The test suites check an installation:

```bash
pytest python/tests                                       # Python (no MATLAB needed)
matlab -batch "run('matlab/tests/run_matlab_tests.m')"    # MATLAB
```

Python tests that need a missing optional dependency are skipped. MATLAB tests that read WFDB
records are skipped when `wfdbx` is not on the path. By default, the notebook tests are also
skipped when their prerequisites (the `dev` extra) are missing. Set `OSET_REQUIRE_NOTEBOOKS=1` for
release testing, so that missing packages, a missing kernel or missing data cause a failure. See
[tests/](../tests/README.md).
