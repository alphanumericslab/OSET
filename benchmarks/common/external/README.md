# External comparison methods

Two delineators that are not OSET's, run by the benchmarks as **compared methods** (never as references): the
original ecg-kit 1.0 wavedet, run in MATLAB, and NeuroKit2's `ecg_delineate`; and six of NeuroKit2's R-peak
detectors (`ecg_peaks`), compared in the QRS-detection section (below). None is part of the oset package, none is in
`python/pyproject.toml`, and none is shipped with OSET.

| Key | Label | Source | Licence |
|---|---|---|---|
| `ecgkit_wavedet` | wavedet, ecg-kit 1.0 (original MATLAB code) | ecg-kit 1.0 (Demski and Llamedo Soria 2016), the user's own copy | GPL-2.0 |
| `ecgkit_wavedet_baseline` | the same, median baseline removed first | the same | GPL-2.0 |
| `neurokit_dwt` | NeuroKit2 0.3.0 ecg_delineate, dwt | `pip install neurokit2==0.3.0` | MIT |
| `neurokit_cwt` | NeuroKit2 0.3.0 ecg_delineate, cwt | the same | MIT |
| `neurokit_peak` | NeuroKit2 0.3.0 ecg_delineate, peak | the same | MIT |

OSET's own wavedet (`oset.ecg.delineation.ecg_delineate_wavedet`, the package `oset_wavedet` in
`third_party/wavedet`) is a reimplementation for OSET inspired by the ecg-kit code and the authors' published
papers. `ecgkit_wavedet` runs the authors' code itself, so that the two can be compared; OSET's code is not the
reference.

One more compared method is read, not run: **ECGDeli** (Pilia et al. 2021, doi:10.1016/j.softx.2020.100639), whose
fiducial points PTB-XL+ 1.0.1 (Strodthoff et al. 2023, doi:10.1038/s41597-023-02153-8) precomputed for every PTB-XL
record (`fiducial_points/ecgdeli/`, in the PTB-XL+ folder, under the PTB-XL+ terms of use). Key
`ecgdeli`, label "ECGDeli, precomputed by PTB-XL+ (Pilia et al.)", in ecg-fiducial-points/ptbxl_12sl and
ecg-12lead-measurements/ptbxl_12sl (`ecgdeli.py`, the one loader of both). Its interval of a record
is the median over the beats of ECGDeli's own global points of each beat (`<id>_points_global.atr`). This was chosen
among three readings on 300 records of the PTB-XL v2 training pool (seed 0, never scored), against 12SL (RMS of PR,
P duration, QRS duration, QT in ms): the global file 14 / 35 / 33 / 56; the extremes over the lead files 51 / 111 /
88 / 178; PTB-XL+'s "Global" feature columns (the maxima over the leads) 109 / 94 / 69 / 132. ECGDeli was not run
here and its version is the one PTB-XL+ used; the report states the coverage of each interval.

## Files

| File | Content |
|---|---|
| `records.py` | the entry points: `ludb_record`, `qtdb_record`, `whole_record`, `ptbxl_record`, `nstdb_record`, `qtdb_wavedet` (the signatures of the benchmarks' raw-output functions), `prefetch`, `prefetch_nstdb`, `prefetch_qtdb_wavedet`, the R peaks given to the methods |
| `ecgkit.py` | ecg-kit: where it is, the copy of the files wavedet needs, the MATLAB batch, the marks cache |
| `ecgkit_wavedet_batch.m` | the MATLAB driver: `wavedet_interface` on every input file of a folder |
| `neurokit.py` | NeuroKit2: the lazy import, the call, the mapping of its keys, the beat assignment |
| `neurokit_peaks.py` | NeuroKit2's R-peak detectors: the lazy import, the lead, the call |
| `marks.py` | the multilead rule of the single-lead methods and the layout of the raw outputs |
| `validate.py` | checks (no report): ecg-kit against OSET's faithful reimplementation; NeuroKit2 sanity |
| `ecgdeli.py` | ECGDeli's points precomputed by PTB-XL+: the reader of the WFDB files, the record's intervals, the choice of the definition (`python -m benchmarks.common.external.ecgdeli`) |

## Installing and pointing to them

ecg-kit (GPL-2.0) is read from your own copy; it is never shipped, committed or copied into the repository (the
files wavedet needs are copied outside it, below):

```
export ECGKIT_ROOT=/path/to/ecgkit/1.0          # e.g. the PhysioNet release physionet.org/files/ecgkit/1.0
export MATLAB=/Applications/MATLAB_R2024b.app/bin/matlab   # optional: else `matlab` on the PATH
```

`ECGKIT_ROOT` has no default: without it (or when it does not hold `common/wavedet/wavedet_interface.m`), the
ecg-kit methods raise `Unavailable` with a message, and their tests skip. MATLAB needs the Signal Processing,
Statistics and Machine Learning and Optimization toolboxes (the products `requiredFilesAndProducts` names for
`wavedet_interface`).

NeuroKit2 (MIT) is a benchmark-only package, installed in the benchmark environment only:

```
pip install neurokit2==0.3.0
```

It is imported lazily: without it the NeuroKit2 methods raise `Unavailable` naming the package, and their tests
skip.

## ecg-kit: the path and the call

The MATLAB path holds only the ecg-kit files wavedet needs, after `restoredefaultpath` (so no OSET code is on it).
They are copied once into `<stage>/ecgkit-<tree hash>/`, because wavedet writes its wavelet filter cache into its own
folder for a sampling rate without a stored filter bank, and because ecg-kit's folders hold files that shadow MATLAB's
(prtools' `kmeans.m`). `<stage>` is `$OSET_BENCH_EXTERNAL_CACHE`, else `~/.cache/oset-benchmarks`: outside the
repository, since the copy holds ecg-kit's own files (licence headers, authors' e-mail addresses, .mat filter banks)
and the repository's audit, which reads the whole working tree (git-ignored folders included), does not allow them
under `public/`. The minimal set, from
`matlab.codetools.requiredFilesAndProducts('wavedet_interface.m')` on ecg-kit 1.0:

- `common/wavedet/` (copied whole: `wavedet_interface.m`, `wavedet_3D.m`, `SLR.m`, `qrswavef.m`, `twavef.m`, `t5.m`,
  `pwavef.m`, the other .m files it calls, and the stored filter banks `wt_filters_5 scales_<fs> Hz.mat`);
- nine files of `common/`: `Seconds2HMS.m`, `adjust_string.m`, `colvec.m`, `modmax.m`, `positions2matrix.m`,
  `progress_bar.m`, `qs_filter_design.m`, `qs_wt.m`, `rowvec.m`.

prtools is not needed and is not copied.

The call is the one OSET's reimplementation follows ("the single-lead path of wavedet_3D.m with external QRS marks,
as called by wavedet_interface.m"):

```
cfg.setup.wavedet.QRS_detection_only = false;           % ECGtask_ECG_delineation's own default
[multi, single] = wavedet_interface(sig, header, qrs, 1:nsig, cfg, [1 n], 1, []);
```

`sig` is samples x leads in uV (wavedet's thresholds are relative to its wavelet transform, so the unit does not
change the marks), `qrs` the given R peaks (1-based), `header` holds `nsig`, `freq`, `nsamp` and the lead names.
Every lead is delineated by the single-lead `wavedet_3D` with external QRS marks; with at least 3 delineated leads,
ecg-kit's multilead rules (`SLR.m`) give the multilead marks (with fewer, ecg-kit returns the first delineated lead).
Every other setting is wavedet's default. `ecgkit_wavedet` passes the signal as recorded (ecg-kit's own delineation
task applies no filter); `ecgkit_wavedet_baseline` removes the median baseline first (two medians of 200 and 600 ms,
as the "faithful" variant of the wavedet_martinez benchmark).

MATLAB starts slowly, so the records are delineated in batches: `records.prefetch(db, recs, method, ...)` computes
the pipeline's R peaks of the records in parallel, then writes every record that is not cached as a .mat file into a
temporary folder, starts MATLAB once per batch of 200 records and reads the outputs. The benchmarks call it once per
benchmark and method before their raw outputs (`framework.raw_outputs(..., prefetch=...)`), for the records whose
raw output is not cached. A record that was not prefetched starts MATLAB for itself.

## NeuroKit2: the call and the mapping

As NeuroKit2 documents it, lead by lead, with the R peaks given (its QRS detection is not part of the comparison)
and every other argument at its default:

```
cleaned = nk.ecg_clean(lead_mV, sampling_rate=fs)        # "neurokit": 0.5 Hz high-pass (Butterworth, order 5), 50 Hz powerline filter
_, waves = nk.ecg_delineate(cleaned, rpeaks=r, sampling_rate=fs, method="dwt" | "cwt" | "peak")
```

NeuroKit2 states no unit; its examples are in mV and its thresholds are relative to the signal; the lead is passed in
mV.

| NeuroKit2 key | Point | Methods | Beat (side of its R peak) |
|---|---|---|---|
| ECG_P_Onsets | p_onset | dwt, cwt, peak | the next R peak |
| ECG_P_Peaks | p_peak | dwt, cwt, peak | the next R peak |
| ECG_P_Offsets | p_offset | dwt, cwt | the next R peak |
| ECG_R_Onsets | qrs_onset | dwt, cwt | the nearest R peak |
| ECG_R_Offsets | qrs_offset | dwt, cwt | the nearest R peak |
| ECG_T_Onsets | t_onset | dwt, cwt | the previous R peak |
| ECG_T_Peaks | t_peak | dwt, cwt, peak | the previous R peak |
| ECG_T_Offsets | t_offset | dwt, cwt, peak | the previous R peak |
| ECG_Q_Peaks, ECG_S_Peaks | q_peak, s_peak (kept, not scored) | dwt, cwt, peak | the nearest R peak |

The QRS onset and end are ECG_R_Onsets and ECG_R_Offsets for "dwt" and "cwt". "peak" gives no QRS onset or end (nor
P end or T onset); its Q and S peaks are wave peaks, not QRS boundaries, and are not substituted: the QRS onset and
end of "peak" are misses.

The marks are assigned to beats by their position, not by their index in NeuroKit2's lists: "cwt" finds the P and T
peaks between consecutive R peaks (its i-th P peak precedes R peak i + 1, n - 1 of them), and `ecg_delineate` drops
every value <= 0 from its lists, which shifts the values after it. A mark with no beat on its side (a P point after
the last R peak, a T point before the first) is dropped; two marks of one key on one beat keep the one nearer to its
R peak (counted as conflicts). "cwt" fails on the whole lead when an R peak lies within 0.1 s of an end of the signal
(its QRS onset and end search reads 0.1 s on each side of the peak), so those R peaks are not passed to "cwt" and
their beats get no marks.

## The multilead rule

The benchmarks score the global (multilead) points of a beat where they need one value per beat. ecg-kit has its own
multilead rules (SLR) and keeps them. For a single-lead method without its own rule, the global point of a beat is
the **median over the leads** that give the point, rounded to a sample, and missing when no lead gives it: the rule
OSET applies to its own single-lead delineator (LSIM) in `ecg_delineate_12lead` (`external_outs`). It is applied to
every single-lead method (the three NeuroKit2 methods).

## The R peaks and the raw outputs

The R peaks are given to every method (`r_source`): "pipeline" (the default for the 12-lead benchmarks) takes the R
peaks and dominant flags of `ecg_delineate_12lead` (fiducial_source "average"), window by window as
`delineation/raw.record` runs it, the R peaks OSET's own wavedet and LSIM are given there; "reference" takes the
annotated beats (QTDB: atr, else man; LUDB: the QRS marks of the 12 leads grouped by overlap).

The outputs have the layout of `delineation/raw.record` (windows with `r`, `beats`, `dominant`, `global`,
`lead_points`, `avg_center`), so the benchmarks score them unchanged. Each method runs once on the processed span,
and each beat goes to the window whose core holds its R peak. A window's `global` and `lead_points` are template
points on an axis with the R peak at `avg_center`: per wave, the median over the window's dominant beats of
(point - R), when at least half of them have the whole wave (the merge rule of `ecg_delineate_12lead`). Each window
also holds `beat_leads`, every beat's own lead points: the lead-by-lead LUDB scoring (`scoring.ludb_rows`) takes
the k-th kept beat's lead points from `beat_leads[k]` (on every matched beat, dominant or not) instead of the
template shifted by the beat's QRS onset, so NeuroKit2 "peak", which gives no QRS onset, is scored lead by lead too;
OSET's own methods, without `beat_leads`, keep the template rule. The noise stress test (`nstdb_record`) delineates
each 10 s window alone, with the pipeline's R peaks of that window, as `raw.nstdb_record` does for OSET's methods;
PTB-XL (`ptbxl_record`) reads the 500 Hz record.
`qtdb_wavedet` gives the layout of `raw.qtdb_wavedet` (per lead, every point per reference R peak) for the
wavedet_martinez check.

## Caching

- ecg-kit's marks: `benchmarks/.cache/ecgkit-marks/<db>_<rec>_<method>_<r_source>_<key>.json`, the key a hash of the
  ecg-kit tree (`ecgkit.tree_hash`: the copied files, by content), the driver (`ecgkit.driver_hash`:
  `ecgkit_wavedet_batch.m`, `ecgkit.py`, `marks.py`), the record digest (`common.data.fingerprint` and the span), the
  R peaks and the preprocessing.
- the copy of ecg-kit: `<stage>/ecgkit-<tree hash>/` (`$OSET_BENCH_EXTERNAL_CACHE`, else `~/.cache/oset-benchmarks`),
  made once.
- the pipeline's R peaks: `benchmarks/.cache/external_beats/` through `common.runner.cached` (keyed by the oset code,
  the benchmark code and the record's data files).
- the benchmarks' own raw-output cache (`runner.cached`) applies to the outputs of `records`; its key covers the
  files in `common/runner.RAW_CODE`, which holds `records.py`, `marks.py`, `ecgkit.py`, `neurokit.py` and
  `ecgkit_wavedet_batch.m`, so a change of any of them invalidates the cached outputs.

## In the benchmarks

The methods are entries of `config/methods.json` (`external_delineators`, `"external": true`), listed after OSET's
methods; `benchmarks/README.md` and every report's Methods table give them as "external, not OSET" (linked here),
compared methods, never references and never the reference row: the paired comparisons stay against
`reference_method` (Per-beat median (OSET)). They are scored in ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl and
nstdb (the self-consistency of the points only: their R peaks are the pipeline's, so they are not in its R-peak
tables), and the two ecg-kit methods in wavedet_martinez (single lead, the reference R peaks, as OSET's wavedet
variants), with a table of ecg-kit's marks against the reimplementation in faithful mode on the same input. A
method whose dependency is missing (`records.available`: ECGKIT_ROOT, MATLAB, neurokit2) is skipped with a message
stated in the report, never a failure (`framework.select_methods`). They are in the error-correlation matrices.

## NeuroKit2's R-peak detectors (the QRS-detection section)

Six R-peak detectors of NeuroKit2 0.3.0 are compared with OSET's in ecg-r-peak-detection (mitdb, ludb, nstdb):
external, not OSET, compared methods, never references and never the reference row (the paired comparisons stay
against the pipeline's R peaks). NeuroKit2 is benchmark-only: it is never an oset dependency and is not shipped
with OSET; without it the six detectors are skipped with a message (`detectors.selected`). Entries of
`config/methods.json` (`external_peak_detectors`, `"external": true`); the adapter is `neurokit_peaks.py`.

| Key | Label | NeuroKit2 `method` | Reference |
|---|---|---|---|
| `neurokit_peaks_neurokit` | NeuroKit2 0.3.0 ecg_peaks, NeuroKit2's default | `neurokit` | Makowski D, et al. NeuroKit2: a Python toolbox for neurophysiological signal processing. Behav Res Methods. 2021;53:1689-1696. doi:[10.3758/s13428-020-01516-y](https://doi.org/10.3758/s13428-020-01516-y) (NeuroKit2's own detector; NeuroKit2 cites its validation: Brammer JC. biopeaks. J Open Source Softw. 2020;5(55):2621, doi:[10.21105/joss.02621](https://doi.org/10.21105/joss.02621)) |
| `neurokit_peaks_hamilton2002` | NeuroKit2 0.3.0 ecg_peaks, Hamilton 2002 | `hamilton2002` | Hamilton P. Open source ECG analysis. Comput Cardiol. 2002;29:101-104. doi:[10.1109/CIC.2002.1166717](https://doi.org/10.1109/CIC.2002.1166717) |
| `neurokit_peaks_engzeemod2012` | NeuroKit2 0.3.0 ecg_peaks, Engzee, modified 2012 | `engzeemod2012` | Engelse WAH, Zeelenberg C. A single scan algorithm for QRS detection and feature extraction. Comput Cardiol. 1979;6:37-42 (no DOI), as modified by Lourenço A, et al. Real time electrocardiogram segmentation for finger based ECG biometrics. BIOSIGNALS 2012:49-54. doi:[10.5220/0003777300490054](https://doi.org/10.5220/0003777300490054) |
| `neurokit_peaks_christov2004` | NeuroKit2 0.3.0 ecg_peaks, Christov 2004 | `christov2004` | Christov II. Real time electrocardiogram QRS detection using combined adaptive threshold. Biomed Eng Online. 2004;3:28. doi:[10.1186/1475-925X-3-28](https://doi.org/10.1186/1475-925X-3-28) |
| `neurokit_peaks_elgendi2010` | NeuroKit2 0.3.0 ecg_peaks, Elgendi 2010 | `elgendi2010` | Elgendi M, Jonkman M, De Boer F. Frequency bands effects on QRS detection. BIOSIGNALS 2010:428-431. doi:[10.5220/0002742704280431](https://doi.org/10.5220/0002742704280431) |
| `neurokit_peaks_kalidas2017` | NeuroKit2 0.3.0 ecg_peaks, Kalidas 2017 | `kalidas2017` | Kalidas V, Tamil L. Real-time QRS detector using stationary wavelet transform for automated ECG analysis. IEEE BIBE 2017:457-461. doi:[10.1109/BIBE.2017.00-12](https://doi.org/10.1109/BIBE.2017.00-12) |

The call, as NeuroKit2 documents it (`ecg_process`: `ecg_clean`, then `ecg_peaks` with the same method), on one
lead in mV, on the same overlap-and-discard 10 s windows as OSET's detectors:

```
cleaned = nk.ecg_clean(lead_mV, sampling_rate=fs, method=m)
_, info = nk.ecg_peaks(cleaned, sampling_rate=fs, method=m, correct_artifacts=False)
r_peaks = info["ECG_R_Peaks"]
```

- **The lead.** The detectors are single-lead: MLII on MIT-BIH and NSTDB (read as "II" by `benchmarks.common.data`),
  lead II on LUDB, else the record's first signal (MIT-BIH 102 and 104, which have no MLII: V5).
- **Cleaning** (`ecg_clean`, 0.3.0): `neurokit` 0.5 Hz high-pass Butterworth (order 5) and a 50 Hz powerline
  filter; `hamilton2002` 8-16 Hz band-pass (order 1); `elgendi2010` 8-20 Hz (order 2); `engzeemod2012` a 48-52 Hz
  band-stop (order 4); `christov2004` and `kalidas2017` none (their filtering is inside the detector).
- **Arguments.** `sampling_rate` is fs (Hz); `correct_artifacts=False` (NeuroKit2's default, stated); every other
  argument is NeuroKit2's default.

## ECGDeli (precomputed, the measurement section)

The 12-lead measurement benchmark (`benchmarks/ecg-12lead-measurements/ptbxl_12sl`) shows ECGDeli (Pilia et al. 2021,
SoftwareX 13:100639, doi:10.1016/j.softx.2020.100639), a MATLAB delineation toolbox, as a compared method beside OSET
(`config/methods.json`, `measurement_methods`, key `ecgdeli`, `"external": true`, `"precomputed"`). It is **not run**:
its values are the outputs the PTB-XL+ authors computed with it and published in PTB-XL+ 1.0.1 (CC BY 4.0,
doi:10.13026/g6h6-7g88), read for the scored records only, each in the way that matches GE 12SL's definition best
(the choice made on training records only):

- the four global intervals (PR, P duration, QRS duration, QT) from ECGDeli's own global points
  (`fiducial_points/ecgdeli/<id>_points_global.atr`, the median over the beats), with the same loader and definition
  as the delineation section (`ecgdeli.py`, above). PTB-XL+'s "Global" feature columns (PRi_max, PWd_max, QRSd_max,
  QTi_max: the maxima over the leads; its PR columns need not end at the QRS onset) are a different definition from
  12SL's multilead intervals and are not scored; the report's appendix shows them beside the scored definition;
- the per-lead entries (amplitudes, the per-lead P duration) and the RR interval from `features/ecgdeli_features.csv`
  (the median over the beats of each feature), mapped to 12SL's entries through PTB-XL+'s own ids
  (`features/feature_description.csv`; `benchmarks/ecg-12lead-measurements/entries.py`) where the definitions match.

It is never used as a reference, never the reference row, and nothing of it is installed or shipped.

## Checks

```
python -m benchmarks.common.external.validate ecgkit --db ludb --records 1,2,3
python -m benchmarks.common.external.validate ecgkit --db qtdb --records sel100,sel102 [--baseline]
python -m benchmarks.common.external.validate neurokit --db ludb --records 1,2,3
```

The first compares ecg-kit 1.0 with OSET's reimplementation in faithful mode (`params={'faithful': True}`) on the same
input and R peaks, lead by lead and for the SLR marks; the last checks NeuroKit2's marks (order within a beat,
counts, conflicts, failed leads, time). The tests are in `python/tests/test_benchmarks_external.py`.
