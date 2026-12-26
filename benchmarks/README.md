# OSET benchmarks

The benchmark suite of OSET: every OSET method of an application scored on public annotated databases, with one
report per benchmark and one leaderboard per application. The suite is **not part of the oset package** (the wheel
and the sdist are built from `python/` only) and uses the public `oset` API only. The rules, the statistics and the
data-use labels are defined in [the protocol](PROTOCOL.md).

**Start here:** [Which method to use](OVERVIEW.md) recommends a method for each task and reference, with the evidence
for it. [How to read these pages](HOW-TO-READ.md) explains the colors, statistics and data-use labels.

## Applications

<!-- index -->

| Application | Method comparison | Detailed reports |
|---|---|---|
| [Multilead delineation of the 12-lead ECG](ecg-delineation-detailed-report/delineation_detailed_report.md)<br>Technical report: the design, the alternatives explored and the validation of the 12-lead delineator | [Validation results](ecg-delineation-detailed-report/delineation_detailed_report.md#v-results) | [Read it on the website](https://sameni.org/OSET/benchmarks/ecg-delineation-detailed-report/delineation_detailed_report.html)<br>[About the files](ecg-delineation-detailed-report/README.md) |
| [ECG fiducial points](ecg-fiducial-points/README.md)<br>P, QRS and T boundaries and the PR, QRS and QT intervals | [Delineators compared](ecg-fiducial-points/LEADERBOARD.md) | [LUDB, lead by lead](ecg-fiducial-points/ludb_lead/results/LATEST/report.md)<br>[LUDB, across the 12 leads](ecg-fiducial-points/ludb_across/results/LATEST/report.md)<br>[LUDB, cross-fitted fusion](ecg-fiducial-points/ludb_crossfit/results/LATEST/report.md)<br>[QT Database, every annotated beat](ecg-fiducial-points/qtdb/results/LATEST/report.md)<br>[Wavedet against its published results](ecg-fiducial-points/wavedet_martinez/results/LATEST/report.md)<br>[P waves in arrhythmia](ecg-fiducial-points/pwave/results/LATEST/report.md)<br>[PTB-XL against GE 12SL](ecg-fiducial-points/ptbxl_12sl/results/LATEST/report.md)<br>[PTB-XL against the University of Glasgow Program (Uni-G)](ecg-fiducial-points/ptbxl_unig/results/LATEST/report.md)<br>[Fused features or fused points](ecg-fiducial-points/features_fusion/results/LATEST/report.md)<br>[Robustness to noise](ecg-fiducial-points/nstdb/results/LATEST/report.md)<br>[Run time](ecg-fiducial-points/timing/results/LATEST/report.md)<br>[Sensitivity to the options](ecg-fiducial-points/options/results/LATEST/report.md)<br>[Median, mean or trimmed mean over the beats](ecg-fiducial-points/per_beat_merge/results/LATEST/report.md) |
| [R-peak detection](ecg-r-peak-detection/README.md)<br>Beat detection in ambulatory, 12-lead and noisy ECGs | [Detectors compared](ecg-r-peak-detection/LEADERBOARD.md) | [MIT-BIH arrhythmia database](ecg-r-peak-detection/mitdb/results/LATEST/report.md)<br>[LUDB, 12 leads](ecg-r-peak-detection/ludb/results/LATEST/report.md)<br>[Noise stress test](ecg-r-peak-detection/nstdb/results/LATEST/report.md) |
| [ST level](ecg-st-level/README.md)<br>ST deviation during ischemic episodes | [ST measurement methods compared](ecg-st-level/LEADERBOARD.md) | [European ST-T database](ecg-st-level/edb/results/LATEST/report.md) |
| [12-lead measurements](ecg-12lead-measurements/README.md)<br>Amplitudes, durations, ST levels, axes and heart rate | [Measurements compared with GE 12SL](ecg-12lead-measurements/LEADERBOARD.md) | [PTB-XL against GE 12SL](ecg-12lead-measurements/ptbxl_12sl/results/LATEST/report.md) |
| [Wavedet variants](ecg-wavedet-variants/README.md)<br>OSET's wavedet beside the original ecg-kit code | [Implementations compared](ecg-wavedet-variants/LEADERBOARD.md) | [Accuracy and agreement on the same beats](ecg-wavedet-variants/implementations/results/LATEST/report.md) |

<!-- /index -->

## Layout

```
benchmarks/
  README.md          this overview
  PROTOCOL.md        the rules of the suite and the definition of every statistic
  config/            protocol.json (the scoring protocol, its switches, the frozen-list hashes, the cross-fitting),
                     methods.json (the fixed method and detector sets), data_splits.json (which list trains,
                     validates and tests, per database; the table every page opens with), split_subjects.json (the
                     subjects of the PTB-XL lists, count_subjects.py), splits/<name>.json (the stored record lists,
                     their history and data use), databases.json (folder, version, terms of use and PhysioNet page of
                     every database), expected_counts.json (counts the smoke test checks), sources/ (the inputs of
                     the lists), build_splits.py (regenerates splits/ and the counts)
  common/            external/ (the external comparison methods: ecg-kit 1.0 wavedet, NeuroKit2; README.md),
                     config.py (protocol, lists, frozen-list check, disclosures), data.py (data root, readers, AAMI
                     classes, data fingerprints), matching.py (optimal one-to-one matching), windows.py
                     (overlap-and-discard windows), stats.py (the named statistics, the record bootstrap, the paired
                     comparisons with their unadjusted intervals, the highlight rule), style.py (figures), metadata.py
                     (run record, clean-tree check), report.py (reports, references, leaderboards, the index, the chapters'
                     generated blocks, LaTeX tables), measure.py (measured values against a reference: the ST-level
                     and measurement sections),
                     models.py (each model's OSET function and source links), report_only.py (--report-only),
                     runner.py (parallel runs, cache), archive.py (the run archive: raw outputs, data-read tape,
                     per-beat tables, WFDB annotation files, manifest, replay)
  ecg-fiducial-points/   README.md (the chapter), LEADERBOARD.md; the benchmarks ludb_lead/, ludb_across/, ludb_crossfit/,
                     qtdb/, wavedet_martinez/, pwave/, ptbxl_12sl/, ptbxl_unig/, features_fusion/, per_beat_merge/, nstdb/,
                     timing/, options/; shared:
                     methods.py, raw.py (the delineator calls), scoring.py (reference beats and keyed rows),
                     framework.py (evaluation, comparisons, report sections), literature.py (published results),
                     ludb.py, bayes_calibrate.py and features_calibrate.py (the calibrations' fitting code),
                     export.py (the archive tables of the delineation benchmarks), archive_analyses.py (the
                     post-hoc analyses of a run folder)
  ecg-r-peak-detection/ README.md, LEADERBOARD.md; the benchmarks mitdb/, ludb/, nstdb/; shared: detectors.py,
                     export.py (the archive's detections table)
  ecg-st-level/      README.md, LEADERBOARD.md; the benchmark edb/; shared: reference.py (the EDB ST-episode peaks),
                     raw.py (the delineations and ST readings of the windows)
  ecg-12lead-measurements/  README.md, LEADERBOARD.md; the benchmark ptbxl_12sl/; shared: entries.py (the measurement
                     entries, their units and PTB-XL+ columns), raw.py (the features of each record)
  ecg-wavedet-variants/  README.md, LEADERBOARD.md; the benchmark implementations/ (OSET's wavedet against the
                     original ecg-kit code, paired from a run folder of the archive)
  common/ (pages)    splits.py (the data-splits table every page opens with), test_split.py (the PTB-XL test beside
                     validation), pages.py (the benchmark pages of one run: OVERVIEW.md, HOW-TO-READ.md and, per application,
                     README.md, LEADERBOARD.md, METHODS.md, APPENDIX-agreement.md and their figures, with the build
                     checks), pagedata.py (the readers of a run folder), pagestyle.py (the page figures and their
                     collision and color checks), figures_fiducial.py and figures_other.py (the figures and tables),
                     reference/ (one LUDB beat for the conventions figure, and make_ludb_beat.py that extracts it)
  run_all.py         every benchmark in order, then the leaderboards and the pages
```

**The pages.** `python -m benchmarks.common.pages --run RUN_DIR [--out DIR] [--test-run SEALED_DIR] [--rescored BENCH_DIR]` writes the
benchmark pages of one run folder of the archive (default under `benchmarks/`); `--test-run` adds the sealed run that
scored the PTB-XL test set once, shown beside validation in Section 8 of the fiducial page (`common/test_split.py`); a complete `run_all` and `run_all --from-archive RUN_DIR`
(without `--only`) end with it. `--rescored` names a benchmarks folder whose `results/LATEST` hold the
reports scored from that run's stored outputs (`run_all --from-archive`, which passes it); the pages then read the
score tables of those reports (`pagedata.rescored`). Every number, title and caption comes from the run folder and the checkout's
configuration; a figure, table or section whose data the run does not hold is replaced by the note "Not available
in this run (...)", never drawn from invented values. The build fails on a text collision, a text crossing a line
or marker, a color clash or more than eight colored series in a panel, a table row with a wrong cell count, or an
image that no page shows. OVERVIEW.md (the decision table with evidence grades) and HOW-TO-READ.md (the rules,
colors, data use and who made each reference) are written at the root of the pages.

Each benchmark is a folder `<application>/<benchmark>/` with `benchmark.py` (its protocol in the module docstring
and `main(argv)`), `__main__.py`, `__init__.py`, and its results in `results/LATEST/` (report.md, scores.csv,
metadata.json, figures/*.png, and per_record.csv.gz, the compact per-record table of the archived run whose run_id
and manifest checksum head the file; a rerun replaces LATEST/). Every per-beat measurement of a run is kept outside
the repository in the run archive (Running, and PROTOCOL.md, "Stored results").

**Figures.** Every section draws its figures with one style (`common/style.py`): one color and marker per method
(`METHOD_STYLES`, keyed by the method's key in `config/methods.json`), the same in every section and on the pages
(an ST-level or measurement row takes the style of the delineator it reads), the color from the one color table
of the suite (`style.METHOD_COLOR`: an 8-slot palette checked for color-vision deficiency, and a gray for the
methods beyond the eight), text of 8 pt or more at print size, and one forest plot (`style.forest`) and one LaTeX
table writer (`report.write_latex`) for every section. Each figure is written as a 300-dpi PNG, which the reports
and chapters embed, and as a vector PDF next to it. The PDFs under `results/` are git-ignored and never linked from
a page: rerunning a benchmark (or `python -m benchmarks.run_all`) writes them again in
`<application>/<benchmark>/results/LATEST/figures/`.

An application folder is named `ecg-<name>`, which is not a Python identifier: `benchmarks/__init__.py` registers
every `ecg-*` folder under `benchmarks/` as the package `benchmarks.ecg_<name>` (the folder name with "-" replaced
by "_"), found from the folder names, so `import benchmarks.ecg_fiducial_points.qtdb` and
`python -m benchmarks.ecg_fiducial_points.qtdb` work without a hard-coded list.

## Running

From the repository root, with oset, its optional WFDB reader [WFDB-x](https://wfdb-x.org) and the wavedet reimplementation importable
(`pip install ./third_party/wavedet/python` then `pip install -e "python[wfdb-x,wavedet]"`, or `pip install wfdb-x`
with `PYTHONPATH=python/src:third_party/wavedet/python/src`). The wavedet reimplementation (GPL-2.0) is kept in
`third_party/wavedet/` under its own license; the delineation benchmarks need it (wavedet_martinez, and every
benchmark of the Bayesian fusion, which runs it), and stop with an ImportError naming the extra without it:

```
export OSET_DATA_ROOT=/path/to/physionet.org/files          # default: datasets/test-data
python -m benchmarks.run_all --workers 11                   # regenerates every report and leaderboard
python -m benchmarks.ecg_fiducial_points.qtdb --methods per_beat_median,bayes
python -m benchmarks.ecg_fiducial_points.ludb_lead --limit 20   # a subset, stated in the report's disclosure
python -m benchmarks.ecg_r_peak_detection.mitdb
python -m benchmarks.run_all --report-only                  # report text only, from the stored results
```

Options: `--methods` (delineation) or `--detectors` (QRS detection), `--workers`, `--limit` (first N records; the
full run is the default), `--no-cache`, `--out` (another results root: `<out>/<application>/<benchmark>/results/`),
`--allow-dirty`. A run on a tree with uncommitted changes is refused unless `--allow-dirty` is given; the report
header then names the commit with `+dirty` and the sha256 of the diff. The databases are read in place, never
copied; their layout, sources and licenses are in `datasets/test-data/README.md`. A benchmark whose databases are
missing prints a message and writes nothing.

The raw output of each method on each record is cached in `$OSET_BENCH_CACHE` (default
`~/oset-bench-cache`, outside the repository), keyed by a digest of
the imported oset package, of the benchmark code that produces it (`common/runner.RAW_CODE`), of the call fields of
`config/methods.json` (a new label keeps the cache), of the protocol parameters it depends on and of the record's
data files. The scoring and the reports are recomputed on every run, so a change of the protocol, a report or a
figure re-renders from the cache, and a run that is stopped resumes.

**The run archive.** Every run also writes one folder `$OSET_BENCH_ARCHIVE/<run_id>/` (default
`~/oset-bench-archive`; run_id `<UTC time>_<commit>`; never in git): the raw output of every method
on every record (`raw/`), the data reads of the scoring (`tape/`), the per-beat and per-record tables
(`per_beat/`, `per_record/`, `method_points/`, `ref_beats/`, `fusion/`, `detections/`, `values/`), the WFDB
annotation files of every method and reference (`annotations/<db>/<scenario>/<record>.oset`), the representative
beats (`rep_beats/`), `records.csv`, `scenarios.csv`, `timing.csv`, `failures.csv` and `manifest.json` (commit,
configuration checksums, software, machine, seeds, the method ids and every column's type and unit). Any table,
figure or statistic can be computed from it without running a method again; PROTOCOL.md, "Stored results", lists the
files. A run of a test list (`test_set` = `locked`) goes under `$OSET_BENCH_ARCHIVE/sealed/` and leaves only `sealed_run.json`
(the manifest checksums) in results/LATEST/.

```
python -m benchmarks.run_all --workers 11                           # a new run folder
python -m benchmarks.run_all --workers 11 --archive-run RUN_DIR     # resume an interrupted run into its folder
python -m benchmarks.run_all --from-archive RUN_DIR [--out DIR]     # every report, figure and scores.csv again,
                                                                    # from the archive alone (no data, no method)
```

**Additions to a run.** New methods or benchmarks are added to a completed (or running) run without recomputing or
overwriting what it holds:

```
python -m benchmarks.run_all --archive-run RUN_DIR --add NAME --only APP.BENCH[,...] --bench-args "--methods A,B"
```

`--add NAME` (letters, digits, `_`, `-`) needs `--archive-run` and `--only`; `--bench-args` is passed to every
benchmark run (e.g. `--methods` or `--detectors`, with the reference row the report needs). The addition's tables,
manifest sections and results are named `<benchmark>+NAME` beside the run's own; its reports go to
`RUN_DIR/additions/NAME/` (not to results/LATEST/, and the leaderboards are not rewritten); every raw output the run
already holds is read from its archive (never recomputed; the run's raw files, tapes and records.csv values are
never rewritten), so only the new methods are computed; a new method takes the next free method id; and
`manifest.json` records the addition under `additions` (its commit, start and end times, command line, sections and
tables). `--from-archive` replays the additions after the run's own benchmarks. Without `--add`, rerunning a
benchmark the run completed with another commit is refused.

`--from-archive` reruns each completed benchmark of the run with the command line it ran with, serving every raw
output and data read from the archive (the data root points at nothing; a missing item is an error, never a
recomputation); it warns when the commit or a configuration file differs from the archived run's.
`OSET_BENCH_ARCHIVE_MODE=off` writes no archive (the smoke tests).
`python -m benchmarks.ecg_fiducial_points.archive_analyses --run RUN_DIR` computes the post-hoc analyses of the
delineation benchmarks from a run folder alone (bias-corrected baselines, fusion against each method, the spread
decomposition with repeated-measures limits of agreement, best against second, and the patient-clustered bootstrap
of the PTB-XL scenarios, `patient_bootstrap.csv`: the suite's intervals with the patients as the resampled units, a
sensitivity beside the record intervals; PROTOCOL.md, "Stored results") into `RUN_DIR/analyses/`.

`--report-only` (`common/report_only.py`) runs no benchmark: it rewrites the text of each stored
`<application>/<benchmark>/results/LATEST/` (method labels, wording, the Methods table, the bold marks of runs older
than the current protocol_version) and the leaderboards, and keeps every number; a report whose numbers would move
is left as it is and listed, and an application whose report is written from a run archive
(`ecg-wavedet-variants`) is skipped with the reason.

`python -m benchmarks.config.build_splits` rebuilds the record lists from `config/sources/` and the databases and
writes `expected_counts.json`; a frozen list that changes is refused by every benchmark until `frozen_lists` is
updated (PROTOCOL.md). A split with a spent list (the PTB-XL v2 test list, scored once on 2026-12-25) keeps its
recorded use (`test_locked`, `spent`, `history`, `data_use`) through a rebuild, and a rebuild that would change its
lists stops.

## Models and the functions they call

Every model of the reports is an entry of `config/methods.json` with its label, the fully qualified OSET function
it calls (`function`), the function that computes its points when it is a source of `ecg_delineate_12lead`
(`points_by`), the input preprocessing of a peak detector (`preprocess`) and its keyword arguments (`kwargs`,
`params`). A label ending in " (OSET)" is an OSET tool; the references (the cardiologists' annotations, GE 12SL)
and published results (Martínez et al. 2004) carry no such suffix. The reference row of the delineation benchmarks
(`reference_method` of `config/protocol.json`) is Per-beat median (OSET), except where
`reference_method_by_scenario` names another one: on PTB-XL the rows pre-registered for the test list (scored once, now spent), the
12SL-trained fusion against 12SL (`ptbxl_12sl`) and the fusion calibrated to Uni-G against Uni-G (`ptbxl_unig`); a
table without that row falls back to `reference_method`, and every scores.csv row names the row used
(`reference_row`). `ecg_delineate_12lead`'s own default `fiducial_source` is the Bayesian fusion.

The calls are explicit in the code, one per model: `ecg-fiducial-points/methods.py` (`delineate`:
`ecg_delineate_12lead` with each delineator's keyword arguments), `ecg-fiducial-points/raw.py` (`ecg_delineate_wavedet`
for the wavedet variants), `ecg-fiducial-points/features_calibrate.py` (`ecg_delineate_12lead` per point method, then
`method_intervals`) with `ecg-fiducial-points/features_fusion/benchmark.py` (`fusion_blue`, as `ecg_features_12lead`
fuses the features), `ecg-fiducial-points/ludb_crossfit/benchmark.py` (the fusion with each fold's calibration) and
`ecg-r-peak-detection/detectors.py` (`detect`). The external comparison methods (ecg-kit 1.0's wavedet in MATLAB,
NeuroKit2's `ecg_delineate`; `config/methods.json`, `external_delineators`) are not OSET's: their rows say "external,
not OSET" and link [common/external/README.md](common/external/README.md), their labels carry no " (OSET)", and they
are compared methods, never references (PROTOCOL.md). On PTB-XL the references are two commercial programs,
GE 12SL (ptbxl_12sl) and Uni-G (ptbxl_unig, the same methods and raw outputs; its global points aligned on Uni-G's
median beats, and a Uni-G against 12SL table), scored apart and never pooled. The 12SL refit (`refit_methods`) is
scored by ptbxl_12sl and ptbxl_unig once
`ptbxl_12sl/refit_12sl.py` has been run. The fusion calibrated against Uni-G (`unig_calibration_methods`,
`bayes_unig`: benchmark-only, the 12SL procedure on the PTB-XL v2 training pool) is scored by ptbxl_12sl,
ptbxl_unig, ludb_lead, ludb_across and qtdb once `ptbxl_unig/refit_unig.py` has been run. NeuroKit2's R-peak
detectors (`external_peak_detectors`) are external QRS detectors, benchmark-only like its delineators. The tables below are generated by `common/models.models_table` (the smoke
test checks that they match `config/methods.json`).

ECG delineation:

<!-- models:ecg-fiducial-points -->

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| Bayesian fusion, 12SL-trained (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `fiducial_source='bayes', bayes_reference='12sl'` | every delineation benchmark but wavedet_martinez, features_fusion and ludb_crossfit |
| Per-beat median (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median'` | every delineation benchmark but wavedet_martinez, features_fusion and ludb_crossfit |
| Average beat (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_avg_beat`](../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | `fiducial_source='average'` | every delineation benchmark but wavedet_martinez, features_fusion and ludb_crossfit |
| wavedet reimplementation (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `fiducial_source='wavedet'` | every delineation benchmark but wavedet_martinez, features_fusion and ludb_crossfit |
| LSIM (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_lsim`](../python/src/oset/ecg/delineation/ecg_delineate_lsim.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_lsim.m)) | `fiducial_source='lsim'` | every delineation benchmark but wavedet_martinez, features_fusion and ludb_crossfit |
| wavedet reimplementation, ecg-kit behavior (params.faithful), raw signal (OSET) | [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `params={'faithful': True}`; R peaks given; the signal as recorded | wavedet_martinez |
| wavedet reimplementation, ecg-kit behavior (params.faithful), median baseline removed (OSET) | [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `params={'faithful': True}`; R peaks given; median baseline removed first (`baseline_sliding_window`, 200 then 600 ms) | wavedet_martinez |
| wavedet reimplementation, OSET corrections, median baseline removed (OSET) | [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `params=None`; R peaks given; median baseline removed first (`baseline_sliding_window`, 200 then 600 ms) | wavedet_martinez |
| Fused points (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) | `bayes_reference='<ref>'` | features_fusion |
| Fused features (OSET) | [`fusion_blue`](../python/src/oset/generic/statistics/fusion_blue.py) ([MATLAB](../matlab/tools/generic/statistics/fusion_blue.m)) | `gate=40.0` | features_fusion |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) | `fiducial_source='per_beat_median', delineator={'t_end_rule': 'fusion', 'p_end_edge_rule': 'knee'}` | features_fusion |
| Per-beat median (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median'` | ludb_crossfit |
| Bayesian fusion, cardiologist-trained, 5-fold cross-fitted (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `fiducial_source='bayes', bayes_reference='cardiologists', bayes_calibration='<fold calibration>'` | ludb_crossfit |
| Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `fiducial_source='bayes', bayes_reference='12sl', bayes_calibration='<refit calibration>'` | ptbxl_12sl and ptbxl_unig (once the refit has been run) |
| Bayesian fusion, cardiologist-trained (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `fiducial_source='bayes', bayes_reference='cardiologists'` | ptbxl_12sl, ptbxl_unig and qtdb (the calibration x reference grid) |
| Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `fiducial_source='bayes', bayes_reference='unig', bayes_calibration='benchmarks/ecg-fiducial-points/ptbxl_unig/results/refit_unig/refit_unig.json'` | ptbxl_12sl, ptbxl_unig, ludb_lead, ludb_across and qtdb (once refit_unig has been run; the calibration x reference grid) |
| wavedet, ecg-kit 1.0 (original MATLAB code) | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: none (the signal as recorded); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl, ptbxl_unig, nstdb (self-consistency of the points); the ecg-kit methods also in wavedet_martinez |
| wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: median baseline removed (baseline_sliding_window, 200 then 600 ms); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl, ptbxl_unig, nstdb (self-consistency of the points); the ecg-kit methods also in wavedet_martinez |
| NeuroKit2 0.3.0 ecg_delineate, dwt | external, not OSET: `neurokit2.ecg_delineate (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='dwt'`; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: neurokit2.ecg_clean; multilead: median_over_leads; requires neurokit2==0.3.0 | ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl, ptbxl_unig, nstdb (self-consistency of the points); the ecg-kit methods also in wavedet_martinez |
| NeuroKit2 0.3.0 ecg_delineate, cwt | external, not OSET: `neurokit2.ecg_delineate (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='cwt'`; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: neurokit2.ecg_clean; multilead: median_over_leads; requires neurokit2==0.3.0 | ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl, ptbxl_unig, nstdb (self-consistency of the points); the ecg-kit methods also in wavedet_martinez |
| NeuroKit2 0.3.0 ecg_delineate, peak | external, not OSET: `neurokit2.ecg_delineate (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='peak'`; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: neurokit2.ecg_clean; multilead: median_over_leads; requires neurokit2==0.3.0 | ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl, ptbxl_unig, nstdb (self-consistency of the points); the ecg-kit methods also in wavedet_martinez |
| ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | external, not OSET: `ECGDeli (KIT, MATLAB; fiducial points precomputed by PTB-XL+ 1.0.1)` ([README](common/external/README.md)) | outputs precomputed by others, read, never run; source: `ptb-xl-plus fiducial_points/ecgdeli/<id>_points_global.atr`; global: ECGDeli's own global (multilead) points of each beat; the record's interval the median over the beats (chosen on the PTB-XL v2 training pool; common/external/ecgdeli.py); requires PTB-XL+ fiducial_points/ecgdeli | ptbxl_12sl and ptbxl_unig (its outputs exist for PTB-XL only) |
| Per-beat median, delineator_params t_end_rule 'zhang' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'t_end_rule': 'zhang'}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params t_end_rule 'half_gaussian' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'t_end_rule': 'half_gaussian'}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params t_end_rule 'tangent' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'t_end_rule': 'tangent'}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params p_reference 'tp_pr_line' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'p_reference': 'tp_pr_line'}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params p_end_edge_rule None (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'p_end_edge_rule': None}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params p_end_edge_rule 'slope_min' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'p_end_edge_rule': 'slope_min'}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params p_onset_edge_rule 'knee' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'p_onset_edge_rule': 'knee'}` | options (each paired against its base fiducial_source) |
| Per-beat median, delineator_params p_onset_edge_rule 'not_found' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', delineator_params={'p_onset_edge_rule': 'not_found'}` | options (each paired against its base fiducial_source) |
| Average beat, avg_kind 'mean' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_avg_beat`](../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | `fiducial_source='average', avg_kind='mean'` | options (each paired against its base fiducial_source) |
| Average beat, avg_kind 'robust_median' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_avg_beat`](../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | `fiducial_source='average', avg_kind='robust_median'` | options (each paired against its base fiducial_source) |
| Average beat, avg_kind 'robust_mean' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_avg_beat`](../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | `fiducial_source='average', avg_kind='robust_mean'` | options (each paired against its base fiducial_source) |
| Average beat, avg_kind 'best_beat' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_avg_beat`](../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | `fiducial_source='average', avg_kind='best_beat'` | options (each paired against its base fiducial_source) |
| Per-beat median, baseline_method 'lp' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', baseline_method='lp'` | options (each paired against its base fiducial_source) |
| Per-beat median, baseline_method 'median_200_600' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', baseline_method='median_200_600'` | options (each paired against its base fiducial_source) |
| Per-beat median, baseline_method 'mdmn' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', baseline_method='mdmn'` | options (each paired against its base fiducial_source) |
| Per-beat median, baseline_method 'md_md_mn' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', baseline_method='md_md_mn'` | options (each paired against its base fiducial_source) |
| Per-beat median, global_points 'extremes' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', global_points='extremes'` | options (each paired against its base fiducial_source) |
| Per-beat median, global_curve_leads 'all' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', global_curve_leads='all'` | options (each paired against its base fiducial_source) |
| Per-beat median, t_end_global 'leads' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `fiducial_source='per_beat_median', t_end_global='leads'` | options (each paired against its base fiducial_source) |
| wavedet reimplementation, wavedet_slr_leads 'independent' (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `fiducial_source='wavedet', wavedet_slr_leads='independent'` | options (each paired against its base fiducial_source) |

<!-- /models:ecg-fiducial-points -->

The wavedet methods above run OSET's reimplementation of wavedet (`third_party/wavedet/`), inspired by the ecg-kit
code and the authors' published papers; it is not the reference design and not a reference implementation of
wavedet (PROTOCOL.md).

QRS detection:

<!-- models:ecg-r-peak-detection -->

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| ecg_delineate_12lead R peaks (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) | `fiducial_source='average'`; input: all leads | mitdb, ludb, nstdb (each detector on the databases it lists) |
| peak_det_likelihood ENV (OSET) | [`peak_det_likelihood`](../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params=None` (multilead mode ENV, the default); input: all leads after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| peak_det_likelihood EIG (OSET) | [`peak_det_likelihood`](../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params={'MULTILEAD_MODE': 'EIG'}`; input: all leads after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| peak_det_likelihood EIG-ENV, k = 1 (OSET) | [`peak_det_likelihood`](../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params={'MULTILEAD_MODE': 'EIG-ENV', 'NUM_EIG_COMPONENTS': 1}`; input: all leads after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| peak_det_likelihood EIG-ENV, k = 2 (OSET) | [`peak_det_likelihood`](../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params={'MULTILEAD_MODE': 'EIG-ENV', 'NUM_EIG_COMPONENTS': 2}`; input: all leads after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| peak_det_likelihood EIG-ENV, k = 3 (OSET) | [`peak_det_likelihood`](../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params={'MULTILEAD_MODE': 'EIG-ENV', 'NUM_EIG_COMPONENTS': 3}`; input: all leads after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| peak_det_likelihood ENV, lead II alone, reference-offset check (OSET) | [`peak_det_likelihood`](../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params=None` (multilead mode ENV, the default); input: lead II after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| Modified Pan-Tompkins (OSET) | [`peak_det_modified_pan_tompkins`](../python/src/oset/ecg/peak_detection/peak_det_modified_pan_tompkins.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_modified_pan_tompkins.m)) | `defaults`; input: the first lead after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| Modified Pan-Tompkins without refractory period, pre-2026 (OSET) | [`peak_det_modified_pan_tompkins`](../python/src/oset/ecg/peak_detection/peak_det_modified_pan_tompkins.py) ([MATLAB](../matlab/tools/ecg/peak_detection/peak_det_modified_pan_tompkins.m)) | `refractory=False`; input: the first lead after `ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5)` | mitdb, ludb, nstdb (each detector on the databases it lists) |
| NeuroKit2 0.3.0 ecg_peaks, NeuroKit2's default | external, not OSET: `neurokit2.ecg_peaks (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='neurokit', correct_artifacts=False`; input: one lead, in mV: MLII (MIT-BIH, NSTDB) or II (LUDB), else the record's first signal (MIT-BIH 102 and 104: V5), after `neurokit2.ecg_clean(method='neurokit'): 0.5 Hz high-pass Butterworth, order 5, then a 50 Hz powerline filter` | mitdb, ludb, nstdb (when neurokit2 is installed) |
| NeuroKit2 0.3.0 ecg_peaks, Hamilton 2002 | external, not OSET: `neurokit2.ecg_peaks (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='hamilton2002', correct_artifacts=False`; input: one lead, in mV: MLII (MIT-BIH, NSTDB) or II (LUDB), else the record's first signal (MIT-BIH 102 and 104: V5), after `neurokit2.ecg_clean(method='hamilton2002'): 8-16 Hz Butterworth band-pass, order 1` | mitdb, ludb, nstdb (when neurokit2 is installed) |
| NeuroKit2 0.3.0 ecg_peaks, Engzee, modified 2012 | external, not OSET: `neurokit2.ecg_peaks (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='engzeemod2012', correct_artifacts=False`; input: one lead, in mV: MLII (MIT-BIH, NSTDB) or II (LUDB), else the record's first signal (MIT-BIH 102 and 104: V5), after `neurokit2.ecg_clean(method='engzeemod2012'): 48-52 Hz Butterworth band-stop, order 4` | mitdb, ludb, nstdb (when neurokit2 is installed) |
| NeuroKit2 0.3.0 ecg_peaks, Christov 2004 | external, not OSET: `neurokit2.ecg_peaks (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='christov2004', correct_artifacts=False`; input: one lead, in mV: MLII (MIT-BIH, NSTDB) or II (LUDB), else the record's first signal (MIT-BIH 102 and 104: V5), after `neurokit2.ecg_clean(method='christov2004'): none (the signal unchanged; the filtering is inside the detector)` | mitdb, ludb, nstdb (when neurokit2 is installed) |
| NeuroKit2 0.3.0 ecg_peaks, Elgendi 2010 | external, not OSET: `neurokit2.ecg_peaks (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='elgendi2010', correct_artifacts=False`; input: one lead, in mV: MLII (MIT-BIH, NSTDB) or II (LUDB), else the record's first signal (MIT-BIH 102 and 104: V5), after `neurokit2.ecg_clean(method='elgendi2010'): 8-20 Hz Butterworth band-pass, order 2` | mitdb, ludb, nstdb (when neurokit2 is installed) |
| NeuroKit2 0.3.0 ecg_peaks, Kalidas 2017 | external, not OSET: `neurokit2.ecg_peaks (NeuroKit2 0.3.0)` ([README](common/external/README.md)) | `method='kalidas2017', correct_artifacts=False`; input: one lead, in mV: MLII (MIT-BIH, NSTDB) or II (LUDB), else the record's first signal (MIT-BIH 102 and 104: V5), after `neurokit2.ecg_clean(method='kalidas2017'): none (the signal unchanged; the filtering is inside the detector)` | mitdb, ludb, nstdb (when neurokit2 is installed) |

<!-- /models:ecg-r-peak-detection -->

ST level (`ecg-st-level/raw.py`: the delineator by `ecg-fiducial-points/methods.py`, `delineate`, then
`st_level_model` or `ecg_features_12lead` on the same delineation):

<!-- models:ecg-st-level -->

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| Bayesian fusion, 12SL-trained: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | delineator `bayes`; `model='sample', reference='mean', ref_ms=10.0` | edb |
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `model='sample', reference='mean', ref_ms=10.0` | edb |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_avg_beat`](../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | delineator `average`; `model='sample', reference='mean', ref_ms=10.0` | edb |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | delineator `wavedet`; `model='sample', reference='mean', ref_ms=10.0` | edb |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_lsim`](../python/src/oset/ecg/delineation/ecg_delineate_lsim.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_lsim.m)) | delineator `lsim`; `model='sample', reference='mean', ref_ms=10.0` | edb |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `model='line', reference='mean', ref_ms=10.0` | edb |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `model='quad', reference='mean', ref_ms=10.0` | edb |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `model='sample', reference='pr_line', ref_ms=10.0` | edb |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `model='line', reference='pr_line', ref_ms=10.0` | edb |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | [`st_level_model`](../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `model='quad', reference='pr_line', ref_ms=10.0` | edb |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | [`ecg_features_12lead`](../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `delineation='<the delineation>'` | edb |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | [`ecg_features_12lead`](../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `delineation='<the delineation>'` | edb |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | [`ecg_features_12lead`](../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `delineation='<the delineation>'` | edb |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | [`ecg_features_12lead`](../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `per_beat_median`; `delineation='<the delineation>'` | edb |

<!-- /models:ecg-st-level -->

12-lead measurements (`ecg-12lead-measurements/raw.py`: `ecg_features_12lead` per record; ECGDeli precomputed, external,
not OSET, [common/external/README.md](common/external/README.md)):

<!-- models:ecg-12lead-measurements -->

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| ecg_features_12lead, default delineation (OSET) | [`ecg_features_12lead`](../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `defaults` | ptbxl_12sl |
| ecg_features_12lead, per-beat median delineation (OSET) | [`ecg_features_12lead`](../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `delineate_params={'fiducial_source': 'per_beat_median'}` | ptbxl_12sl |
| ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | external, not OSET: `ECGDeli (KIT, MATLAB; fiducial points and features precomputed by PTB-XL+ 1.0.1)` ([README](common/external/README.md)) | outputs precomputed by others, read, never run; source: `ptb-xl-plus fiducial_points/ecgdeli/<id>_points_global.atr (the global intervals) and features/ecgdeli_features.csv (the per-lead entries and RR)`; global: the global intervals from ECGDeli's own global (multilead) points of each beat, the record's interval the median over the beats: the definition of ecg-fiducial-points/ptbxl_12sl (common/external/ecgdeli.py, chosen on the PTB-XL v2 training pool), not PTB-XL+'s Global columns (the maxima over the leads); the per-lead entries and RR through the ids of feature_description.csv, where the definition matches 12SL's; requires PTB-XL+ fiducial_points/ecgdeli, PTB-XL+ features/ecgdeli_features.csv | ptbxl_12sl |

<!-- /models:ecg-12lead-measurements -->

Wavedet variants (`ecg-wavedet-variants/implementations`: the errors of the fiducial-point benchmarks of a run, paired; nothing delineated again):

<!-- models:ecg-wavedet-variants -->

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| wavedet reimplementation (OSET) | [`ecg_delineate_12lead`](../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_wavedet`](../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `fiducial_source='wavedet'` | implementations |
| wavedet, ecg-kit 1.0 (original MATLAB code) | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: none (the signal as recorded); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | implementations |
| wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: median baseline removed (baseline_sliding_window, 200 then 600 ms); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | implementations |

<!-- /models:ecg-wavedet-variants -->

## Tests

`python/tests/test_benchmarks_smoke.py` checks the shared code on synthetic data with known answers (matching,
bootstrap and its paired differences, robust statistics, the bold rule), the application aliases, the stored lists, the frozen-list
check and the cross-fitting folds, and, with the databases present, the counts. Its slow test
`test_wavedet_reproduces_martinez_2004` runs `ecg_fiducial_points.wavedet_martinez` and compares the reimplementation
with Martínez et al. 2004, Table III, within one s_CSE per point: the P end s, QRS onset s, QRS end m and s and T end
m and s agree; the P onset m and s, P end m and QRS onset m do not, and are strict expected failures (PROTOCOL.md).

## Adding a method, a benchmark or an application

- A delineator: add it to `config/methods.json` (its `fiducial_source` and keyword arguments); every delineation
  benchmark then scores it. A peak detector: `config/methods.json` and `ecg-r-peak-detection/detectors.py` (`detect`);
  a peak_det_likelihood variant needs only a methods.json entry (its `params`, the `databases` it runs on and the
  `requires_param` the installed oset must document).
- A benchmark: a folder `<application>/<benchmark>/` whose `main(argv)` returns None after printing a "skipped"
  message when `common.data.require(...)` fails, writes its run folder with `common.report.run_dir` and
  `common.report.finish` (with its data-use label), bolds only by `common.stats.highlight` (the paired 95 % interval excludes 0 on the side of a lower error; not
  adjusted for the number of comparisons, which the report states), and is listed in
  `common/report.py` (`ORDER`, which `run_all.py` follows) and in the smoke test.
- An application: a folder `ecg-<name>/` (imported as `benchmarks.ecg_<name>` without further registration) with an
  `__init__.py`, a `README.md` (its chapter) and a row in `common/report.APPLICATIONS` and `ORDER`; its
  `LEADERBOARD.md` is written by `common/report.write_leaderboards`, and its model table by a `GROUPS` entry of
  `common/models.py`. A new benchmark topic (a comparison that is not one more method on an existing page, such as
  the wavedet implementations) is a new application folder, never a section added to another page.
- A benchmark computed from a run folder (nothing delineated again; e.g. `ecg-wavedet-variants/implementations`):
  `main(argv)` takes `--run RUN_DIR` and is listed in `common/report.FROM_RUN` as well as `ORDER`; `run_all.py` runs
  it after the others on the run it has just written (or replayed). It writes only its own application's
  leaderboard and chapter (`report.write_leaderboards(apps=...)`).
- Every page opens with the data splits (`common/splits.py`, from `config/data_splits.json`): a new database or
  list gets its entry there (which list trains, validates and tests, and what for), and a new application its
  databases under `applications`.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
