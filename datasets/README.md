# Datasets

Data used by the examples, notebooks and tests. Not part of the pip package.

| Folder | Content |
|---|---|
| [sample-data](sample-data/) | Sample records (real recordings) in a unified format: MATLAB v4 files named `<modality>_<NNNN>.mat` with `data`, `fs` and `description`, used identically by MATLAB and Python. Inventory in its README. |
| [predesigned](predesigned/) | Predesigned filter coefficients (in the same format) and filterDesigner sessions, used by some examples and research scripts (e.g. `bandpass_filter_1hz_to_20hz_at_512hz.mat`); it replaces the legacy `filter-designs/` folder. Table of the filters in its README. |
| [ecg-parameters-dataset](ecg-parameters-dataset/) | Gaussian ECG model parameters (`params{k}.a/.b/.theta`) of normal and abnormal beats, used by the ECG generators. |
| [tokarev-fetal-ecg-dataset](tokarev-fetal-ecg-dataset/) | Tokarev noninvasive fetal ECG dataset (collection 1 of the record names): records `fetal_ecg_1001` to `fetal_ecg_1026` (and the `_processed` versions of 1001 to 1020) in the `sample-data` record format (see its README for the source and licence). |
| [test-data](test-data/) | External and private recordings used by research scripts (not committed); read with `test_data_path(...)`. The README lists the expected files. |

Record names are `<modality>_<NNNN>.mat`, globally unique across the repository; the leading digit is the
collection (0 = `sample-data/`, 1 = `tokarev-fetal-ecg-dataset/`). The records and filter files were renamed in
v5.0.0 (the v4 files are on the branch [v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived)). `ecg-parameters-dataset/` is kept
exactly as in the legacy repository. New data files go to `sample-data/` (filters to `predesigned/`) in its format (see
its README); MAT-files are not kept outside `datasets/`, except the test inputs of `tests/reference/` and the toolbox
copies of some records.
