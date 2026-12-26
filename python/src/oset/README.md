# oset (Python package)

The Python implementation of OSET, installed from a clone of the repository with `pip install ./python`
(from the repository root). Every function has the same name, argument order and outputs as its MATLAB
version in `../../../matlab/tools/` (same folder tree); exceptions are listed in
[`docs/language_gaps.csv`](../../../docs/language_gaps.csv).

```python
from oset.ecg.peak_detection import peak_det_likelihood  # function of a subpackage
from oset.ecg import peak_det_likelihood                 # the same, at the domain level
import oset.ecg.delineation as deli                      # a whole subpackage
help(peak_det_likelihood)
```

## Domains and subpackages

The domains are modalities (`ecg`, `eeg`, `emg`, `ppg`, `acoustic`) and method families shared
across modalities (`generic`, `bss`, `sqi`), plus `io` and `plot`. Every function of a
subpackage is also available at the domain level.

The domain-level import (`from oset.ecg import peak_det_likelihood`) is the stable interface: it stays the
same if a later release moves a function to another subpackage. MATLAB functions are called by name, so
such a move does not affect MATLAB code either.

| Domain | Content | Subpackages |
|---|---|---|
| [`oset.ecg`](ecg/) | Electrocardiogram (ECG) processing | [`beats`](ecg/beats/), [`delineation`](ecg/delineation/), [`denoising`](ecg/denoising/), [`features`](ecg/features/), [`modeling`](ecg/modeling/), [`morphology`](ecg/morphology/), [`pacing`](ecg/pacing/), [`peak_detection`](ecg/peak_detection/), [`phase`](ecg/phase/), [`rhythm`](ecg/rhythm/) |
| [`oset.eeg`](eeg/) | Electroencephalogram (EEG) processing | [`artifacts`](eeg/artifacts/), [`connectivity`](eeg/connectivity/), [`erp`](eeg/erp/), [`modeling`](eeg/modeling/), [`phase`](eeg/phase/) |
| [`oset.emg`](emg/) | Electromyogram (EMG) processing: onset detection and quantification | — |
| [`oset.ppg`](ppg/) | Photoplethysmogram (PPG) processing | — |
| [`oset.acoustic`](acoustic/) | Acoustic and mechanical cardiac signals (phonocardiogram, seismocardiogram) | — |
| [`oset.sqi`](sqi/) | Signal quality indexes (SQI) | — |
| [`oset.bss`](bss/) | Blind and semi-blind source separation | [`deflation`](bss/deflation/), [`ica`](bss/ica/), [`nonstationary`](bss/nonstationary/), [`periodic`](bss/periodic/), [`spectral`](bss/spectral/) |
| [`oset.generic`](generic/) | General-purpose signal processing | [`events`](generic/events/), [`filters`](generic/filters/), [`linear_algebra`](generic/linear_algebra/), [`machine_learning`](generic/machine_learning/), [`modeling`](generic/modeling/), [`noise`](generic/noise/), [`quantization`](generic/quantization/), [`resampling`](generic/resampling/), [`statistics`](generic/statistics/), [`time_frequency`](generic/time_frequency/) |
| [`oset.io`](io/) | Reading and writing data files (binary signals, WFDB, MATLAB v4, BioSemi BDF) | — |
| [`oset.plot`](plot/) | Plotting: multichannel data and ECG strip viewers | — |

Other modules:

- `_compat.py`: MATLAB-compatible primitives (rounding, `std`/`var` normalization,
  `filtfilt` padding, `findpeaks`, `pwelch`, `rng`/`rand`/`randn`, ...). They are parity-tested
  against the MATLAB built-ins and keep the Python results identical to MATLAB's.
- `data/`: data used by functions at run time (the NSTDB noise records of
  `generic.noise.biosignal_noise_gen`, MATLAB wavelet filters).
- Private modules (`_*.py`) next to the functions that use them.
- `ecg/peak_detection/` is the location of the ECG peak detectors. OSET v5 is the first official
  Python release (the earlier `oset` 0.1 package was an unannounced preview): the package has one
  deprecated name, `oset.ecg.heart_rate_fragmentation0` (also in `oset.ecg.features`; the earlier
  heart rate fragmentation implementation, in `ecg/features/_deprecated.py`, kept with a
  `DeprecationWarning` so that earlier results can be reproduced; use `hrf`), and no other
  deprecated names, aliases or former import paths (MATLAB keeps the deprecated wrappers of the
  renamed functions, in `../../../matlab/tools/deprecated/`).

## Adding a function

Put `<name>.py` in the subpackage of its topic (or create a subpackage: a folder with an
`__init__.py` that imports its functions, mirrored by `matlab/tools/<domain>/<subpackage>/`), import it
in the subpackage and domain `__init__.py`, put its MATLAB twin in the mirrored folder of `matlab/tools/`, add
its row to `devtools/function_index.csv` and run `devtools/folder_readmes.py` (see `../../../CONTRIBUTING.md`).

## Conventions

- MATLAB optional arguments are Python keyword arguments; MATLAB `[]` is `None`.
- Multichannel data are channels x samples; indexes are 0-based (1-based in MATLAB).
- numpydoc docstrings; each module docstring gives the revision history and the authors
  (the authors of the MATLAB function).
