# Noninvasive Fetal ECG Dataset

The data in this folder are real fetal cardiac signals recorded from 8 channels on the abdomen of
pregnant women. This database has been donated to [OSET](https://github.com/alphanumericslab/OSET)
by Dr. A. Tokarev from the [Biomedical Signal Processing Laboratory of National Aerospace
University, Kharkiv, Ukraine](http://www.xai-medica.com/), and may be used under the GNU General
Public License, with proper reference to the authors.

The data have variable qualities, ranging from low to high. An analog band-pass filter with a
passband of 0.05-100 Hz has been applied during preprocessing. For research interests, the raw data
(after the A/D) and the processed data are provided. The processed data were obtained with the
donor's script `preprocessing.m`, which uses basic [OSET](https://github.com/alphanumericslab/OSET)
tools (that script is not included in this repository). A processed record has the same name as
its raw record with a `_processed` suffix. In order to allow advanced processing, the processing is
rather minimal, consisting of baseline wander removal and out-of-band noise rejection. More
advanced tools for preprocessing, filtering, and extracting the fetal ECG from these data can be
found in the [Open-Source Electrophysiological Toolbox](https://github.com/alphanumericslab/OSET).

| Record | Processed record | Maternal age (years) | Gestational age (weeks) | Sampling rate (Hz) | Channels | ADC (bits) | ADC full scale (mV) | Quantization (µV/bit) |
|---|---|---|---|---|---|---|---|---|
| [fetal_ecg_1001](records/fetal_ecg_1001.mat) | [fetal_ecg_1001_processed](records/fetal_ecg_1001_processed.mat) | 25 | 33 | 1000 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1002](records/fetal_ecg_1002.mat) | [fetal_ecg_1002_processed](records/fetal_ecg_1002_processed.mat) | 25 | 35 | 1000 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1003](records/fetal_ecg_1003.mat) | [fetal_ecg_1003_processed](records/fetal_ecg_1003_processed.mat) | 27 | 36 | 1000 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1004](records/fetal_ecg_1004.mat) | [fetal_ecg_1004_processed](records/fetal_ecg_1004_processed.mat) | 31 | 34 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1005](records/fetal_ecg_1005.mat) | [fetal_ecg_1005_processed](records/fetal_ecg_1005_processed.mat) | 30 | 25 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1006](records/fetal_ecg_1006.mat) | [fetal_ecg_1006_processed](records/fetal_ecg_1006_processed.mat) | 28 | 38 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1007](records/fetal_ecg_1007.mat) | [fetal_ecg_1007_processed](records/fetal_ecg_1007_processed.mat) | 26 | 40 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1008](records/fetal_ecg_1008.mat) | [fetal_ecg_1008_processed](records/fetal_ecg_1008_processed.mat) | 32 | 33 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1009](records/fetal_ecg_1009.mat) | [fetal_ecg_1009_processed](records/fetal_ecg_1009_processed.mat) | 28 | 37 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1010](records/fetal_ecg_1010.mat) | [fetal_ecg_1010_processed](records/fetal_ecg_1010_processed.mat) | 25 | 31 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1011](records/fetal_ecg_1011.mat) | [fetal_ecg_1011_processed](records/fetal_ecg_1011_processed.mat) | 27 | 35 | 1000 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1012](records/fetal_ecg_1012.mat) | [fetal_ecg_1012_processed](records/fetal_ecg_1012_processed.mat) | 25 | 39 | 1000 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1013](records/fetal_ecg_1013.mat) | [fetal_ecg_1013_processed](records/fetal_ecg_1013_processed.mat) | 25 | 39 | 1000 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1014](records/fetal_ecg_1014.mat) | [fetal_ecg_1014_processed](records/fetal_ecg_1014_processed.mat) | 26 | 36 | 1000 | 8 | 16 | ± 2 | 0.0625 |
| [fetal_ecg_1015](records/fetal_ecg_1015.mat) | [fetal_ecg_1015_processed](records/fetal_ecg_1015_processed.mat) | 34 | 39 | 1000 | 8 | 16 | ± 2 | 0.0625 |
| [fetal_ecg_1016](records/fetal_ecg_1016.mat) | [fetal_ecg_1016_processed](records/fetal_ecg_1016_processed.mat) | 34 | 39 | 1000 | 8 | 16 | ± 2 | 0.0625 |
| [fetal_ecg_1017](records/fetal_ecg_1017.mat) | [fetal_ecg_1017_processed](records/fetal_ecg_1017_processed.mat) | 32 | 37 | 500 | 8 | 12 | ± 1 | 0.5 |
| [fetal_ecg_1018](records/fetal_ecg_1018.mat) | [fetal_ecg_1018_processed](records/fetal_ecg_1018_processed.mat) | 31 | 38 | 500 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1019](records/fetal_ecg_1019.mat) | [fetal_ecg_1019_processed](records/fetal_ecg_1019_processed.mat) | 33 | 38 | 500 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1020](records/fetal_ecg_1020.mat) | [fetal_ecg_1020_processed](records/fetal_ecg_1020_processed.mat) | 33 | 38 | 500 | 8 | 16 | ± 8 | 0.25 |
| [fetal_ecg_1021](records/fetal_ecg_1021.mat) | none | not documented | not documented | unknown (`fs = NaN`) | 4 | not documented | not documented | not documented |
| [fetal_ecg_1022](records/fetal_ecg_1022.mat) | none | not documented | not documented | unknown (`fs = NaN`) | 4 | not documented | not documented | not documented |
| [fetal_ecg_1023](records/fetal_ecg_1023.mat) | none | not documented | not documented | unknown (`fs = NaN`) | 4 | not documented | not documented | not documented |
| [fetal_ecg_1024](records/fetal_ecg_1024.mat) | none | not documented | not documented | unknown (`fs = NaN`) | 4 | not documented | not documented | not documented |
| [fetal_ecg_1025](records/fetal_ecg_1025.mat) | none | not documented | not documented | unknown (`fs = NaN`) | 4 | not documented | not documented | not documented |
| [fetal_ecg_1026](records/fetal_ecg_1026.mat) | none | not documented | not documented | unknown (`fs = NaN`) | 4 | not documented | not documented | not documented |

The records `fetal_ecg_1021` to `fetal_ecg_1026` were found in this folder without documentation:
each has 4 channels; their sampling rate (stored as `fs = NaN`), acquisition settings and
whether they are raw or processed are unknown.

## Format

Every record is in the standard OSET record format described in
[sample-data/README.md](../sample-data/README.md#format): a MATLAB v4 MAT-file with `data`
(channels x samples), `fs` (sampling frequency in Hz) and `description` (source, raw or processed,
channels, duration, sampling rate, ADC settings, gestational and maternal ages, licence and the
legacy file name). The samples are bit-identical to the donated files: float64 for the raw
records, float32 for the processed records (SciPy returns float32; MATLAB `load` returns double
for MATLAB v4 files, with the same values). The amplitude unit is not documented by the donor.

Record names are unique across the repository: `<modality>_<NNNN>`, with four digits whose leading
digit is the collection (0 = `sample-data`, 1 = this dataset).

The file names changed in v5.0.0 (they were `signal_NN.mat`, `signal_NN_preprocessed.mat` and
`record_N_x.mat`; the v4 files are on the branch [v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived)).
