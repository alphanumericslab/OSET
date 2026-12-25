# Data of the signal quality indexes

`sqi_fetal_band_filter.mat` is the fixed FIR bandpass filter (190 taps, fetal ECG band, designed
from Coiflet wavelet decomposition bands) used by `sqi_fetal_band_energy` (legacy
`ChannelIndex1`, which loaded it from `FiltCoefs.mat`). It is a copy of the sample record of the
same name in `datasets/sample-data/` (MATLAB v4 file with `data` = the filter taps, `fs` and
`description`); the same file ships with the Python package in `python/src/oset/data/`.
