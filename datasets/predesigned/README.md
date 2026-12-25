# Predesigned filters

Filter coefficients used by OSET examples and research scripts, gathered from the legacy
repository (the former `datasets/filter-designs/` folder and the filter files that were scattered
in `under-develoment/`).

## Format

The `.mat` files are MATLAB v4 MAT-files in the format of the sample records
(`../sample-data/README.md`): `data` = the FIR impulse response (1 x taps, the legacy
coefficients bit for bit), `fs` = the design sampling rate in Hz (NaN when it is not
documented; the description then says so) and `description`. Load them with
`flt = load('bandpass_filter_1hz_to_20hz_at_512hz.mat'); h = flt.data;` in MATLAB (after
`setup_oset`, which puts `datasets/` on the path) or `load_mat("bandpass_filter_1hz_to_20hz_at_512hz")["data"]`
in Python (`python/examples/oset_examples.py`).

The `.fda` files are MATLAB filterDesigner sessions (open them with `filterDesigner`); the `.txt`
files are coefficient lists in text form. Both are kept as in the legacy repository, under
snake_case names.

`sqi_fetal_band_filter.mat` is also shipped, byte-identical, inside the toolboxes
(`matlab/tools/sqi/data`, `python/src/oset/data`) for `sqi_fetal_band_energy`.
Its description is frozen with those copies and still
names its former location (`datasets/filter-designs/FiltCoefs.mat`, removed: it held the same
190 coefficients) and the toolbox folders by their earlier names (`matlab/sqi/data`,
`src/oset/data`).

The design specifications below come from the filterDesigner sessions (`.fda`) or from the file
names and the code that uses the filters. "Measured" values are the -3 dB edges of the magnitude
response of the coefficients. "Unknown" means that no design record was found.

## Files

| File | What it is | Design fs | Band / cut-offs | Taps | Used by |
| --- | --- | --- | --- | --- | --- |
| `bandpass_filter_01.mat` | FIR bandpass (symmetric) | unknown (NaN) | unknown design; measured -3 dB band 0.0044-0.0256 x Nyquist | 816 | none (legacy seizure EEG scripts) |
| `bandpass_filter_1hz_to_55hz_at_400hz.mat` | FIR bandpass (symmetric) | 400 Hz | 1-55 Hz (from the legacy name); measured -3 dB 0.78-55.3 Hz | 1449 | 11 scripts of `under-development/eeg-based-seizure-detection` |
| `bandpass_filter_1hz_to_20hz_at_512hz.mat` | FIR bandpass, equiripple (filterDesigner) | 512 Hz | stopband to 0 Hz, passband 1-20 Hz, stopband from 21 Hz, 0.5 dB ripple, 60 dB attenuation; measured -3 dB 0.74-20.2 Hz | 1128 | `python/notebooks/eeg/tutorial_eeg_artifacts_and_erps.ipynb` |
| `bandpass_filter_1hz_to_20hz_at_512hz.fda` | filterDesigner session of the filter above (same coefficients) | 512 Hz | as above | 1128 | none |
| `bandpass_filter_2hz_to_8hz_at_100hz.mat` | FIR bandpass, equiripple (filterDesigner) | 100 Hz | stopband to 2 Hz, passband 3-7 Hz, stopband from 8 Hz, 0.1 dB ripple, 40 dB attenuation; measured -3 dB 2.63-7.38 Hz | 212 | none |
| `bandpass_filter_2hz_to_8hz_at_100hz.fda` | filterDesigner session of the filter above (paired by name, date and response) | 100 Hz | as above | - | none |
| `bandpass_filter_4hz_to_8hz_at_100hz.mat` | FIR bandpass, equiripple (filterDesigner) | 100 Hz | stopband to 4 Hz, passband 5-7 Hz, stopband from 8 Hz, 0.1 dB ripple, 40 dB attenuation; measured -3 dB 4.62-7.38 Hz | 212 | `under-development/peak-detection/test_peak_det_acoustic.m` |
| `bandpass_filter_4hz_to_8hz_at_100hz.fda` | filterDesigner session of the filter above (paired by name, date and response) | 100 Hz | as above | - | none |
| `bandpass_filter_7hz_at_100hz.mat` | FIR bandpass, equiripple (filterDesigner) | 100 Hz | stopband to 4 Hz, passband 5-9 Hz, stopband from 10 Hz, 0.1 dB ripple, 40 dB attenuation; measured -3 dB 4.63-9.38 Hz | 212 | none |
| `bandpass_filter_7hz_at_100hz.fda` | filterDesigner session of the filter above (paired by name, date and response) | 100 Hz | as above | - | none |
| `bandpass_filter_7hz_narrow_at_100hz.mat` | FIR bandpass, equiripple (filterDesigner) | 100 Hz | stopband to 5 Hz, passband 6-8 Hz, stopband from 9 Hz, 0.1 dB ripple, 40 dB attenuation; measured -3 dB 5.62-8.38 Hz | 212 | none |
| `bandpass_filter_7hz_narrow_at_100hz.fda` | filterDesigner session of the filter above (paired by name, date and response) | 100 Hz | as above | - | none |
| `bandpass_filter_7hz_very_narrow_at_100hz.mat` | FIR bandpass, equiripple (filterDesigner) | 100 Hz | stopband to 6 Hz, passband 6.5-7.5 Hz, stopband from 8 Hz, 0.1 dB ripple, 40 dB attenuation; measured -3 dB 6.31-7.69 Hz | 423 | none |
| `bandpass_filter_7hz_very_narrow_at_100hz.fda` | filterDesigner session of the filter above (paired by name, date and response) | 100 Hz | as above | - | none |
| `bandpass_filter_design_4hz_to_10hz_at_100hz.fda` | filterDesigner session only (no coefficient file matches it) | 100 Hz | bandpass: stopband to 3 Hz, passband 4-10 Hz, stopband from 11 Hz, 0.1 dB ripple, 60 dB attenuation | - | none |
| `bp_filter_coefs_4410hz.mat` | FIR bandpass (symmetric) for acoustic (Doppler) recordings resampled to 4410 Hz | 4410 Hz | unknown design; measured -3 dB about 231-419 Hz | 187 | `under-development/peak-detection/test_peak_det_acoustic.m` (commented) |
| `differentiator_filter_11_taps.mat` | FIR differentiator (antisymmetric, zero gain at DC) | unknown (NaN) | unknown design | 11 | 9 scripts of `under-development/ecg-smoothness-priors` (commented) |
| `differentiator_filter_51_taps.mat` | FIR differentiator (antisymmetric, zero gain at DC, gain rising towards the Nyquist frequency) | unknown (NaN) | unknown design | 51 | `under-development/ecg-smoothness-priors/PaperFigures_SmoothComponentAnalysis.m`, `testECGSplineFilteringLTIVersion11.m` (commented) |
| `lowpass_filter_01.mat` | FIR lowpass (symmetric) | unknown (NaN) | unknown design; measured -3 dB at 0.122 x Nyquist | 361 | none |
| `lowpass_filter_50hz_at_250hz.mat` | FIR lowpass (symmetric) | 250 Hz | "50 Hz" (legacy name), design unknown; measured -3 dB at 43.7 Hz | 54 | `under-development/ecg-smoothness-priors/testKalmanSmoothingPriorsFilter.m` |
| `lowpass_filter_9hz_at_512hz.mat` | FIR lowpass, equiripple (filterDesigner) | 512 Hz | passband to 8 Hz, stopband from 9.5 Hz, 0.1 dB ripple, 35 dB attenuation; measured -3 dB at 8.59 Hz | 669 | none |
| `lowpass_filter_9hz_at_512hz.fda` | filterDesigner session of the filter above (paired by name) | 512 Hz | as above | - | none |
| `lpf_1khz_at_48khz.mat` | FIR lowpass (symmetric) | 48 kHz | 1 kHz (from the legacy name); measured -3 dB at about 1.0 kHz | 387 | `under-development/nonuniform-sampling/testNonUniformSamplingDopplerSaturationReconstruction.m` (commented) |
| `sqi_fetal_band_filter.mat` | FIR bandpass (symmetric) of the fetal ECG band, designed from Coiflet wavelet decomposition bands | unknown (NaN) | unknown design; measured -3 dB 0.017-0.123 x Nyquist | 190 | `sqi_fetal_band_energy` (MATLAB and Python, through the toolbox copies) |
| `sqi_fetal_band_filter.txt` | the coefficients of `sqi_fetal_band_filter.mat` as text (6 significant digits) | unknown | as above | 190 | none |
| `coif1_coefs.txt` ... `coif5_coefs.txt` | Coiflet wavelet filters (coif1 to coif5): a lowpass then a highpass filter, comma-terminated text | not applicable | - | 6, 12, 18, 24, 30 per filter | none |
