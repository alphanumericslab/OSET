# Noise records for `biosignal_noise_gen`

`nstdb_baseline_wander.mat`, `nstdb_electrode_motion.mat` and `nstdb_muscle_artifact.mat` are
30 s excerpts (2 channels, fs = 360 Hz) of the baseline wander, electrode motion and muscle
artifact records of the MIT-BIH Noise Stress Test Database:
https://physionet.org/content/nstdb/1.0.0/ (Moody, Muldrow and Mark, 1984; PhysioNet,
Goldberger et al., 2000).

They are copies of the sample records of the same names in `datasets/sample-data/` (MATLAB v4
files with the variables `data` (channels x samples), `fs` and `description`; see the README
there). The same files ship with the Python package in `python/src/oset/data/`.

`sqi_fetal_band_filter.mat` (the fixed FIR filter of `sqi_fetal_band_energy`) is likewise a copy
of the sample record of the same name (`data` = the 190 filter taps).
