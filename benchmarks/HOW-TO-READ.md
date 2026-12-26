# How to read the benchmark pages

## The results

- **The reference** is the measurement an error is calculated against. LUDB, QTDB, EDB and MIT-BIH provide human
  annotations for the tasks listed here (who made them: [below](#who-made-the-references)). For interval
  measurements on PTB-XL, the PTB-XL+ tables report agreement with two programs, GE 12SL and the University of Glasgow Program (Uni-G), separately:
  they are algorithms, so those benchmarks measure concordance. The PTB-XL diagnostic statements are not a
  reference of these pages. The **comparison method** (the reference row of a table) is the algorithm against
  which a difference in error is computed: in the PTB-XL QT rows GE 12SL or Uni-G is the reference and an OSET
  method is the comparison method. The references place the
  boundaries by different conventions (L, X, G: see the
  [fiducial page](ecg-fiducial-points/README.md#1-the-references-disagree)); a method calibrated to one shows an
  offset against another.
- **Data use.** *Validation (seen)*: records used while the methods were developed. *Cross-fitted*: each record is
  scored by a calibration fitted on the other folds. *Validation, not used for calibration*: PTB-XL fold 9. *Test*:
  PTB-XL fold 10, scored once (the locked test), its numbers only in the [fiducial page, Section 8](ecg-fiducial-points/README.md#8-the-locked-test-pre-registered), beside validation.
- **Mean ± SD of the error** (method − reference) is the pair these pages show first; the reports' headline
  tables give the robust bias and robust SD. Every SD names its observation: **over beats** (LUDB, QTDB: the SD
  of the beat-level errors, one error per reference beat), **over records** (PTB-XL: one global value per record)
  or **over episode peaks** (EDB). "Over beats" names the observations, not the resampling unit: confidence
  intervals resample records, keeping the beats of a record together. The leaderboards add the within-record and
  between-record SDs; beside them the **robust bias** (the median over records of each record's median error),
  the **robust SD** (1.4826 × the median absolute deviation of those record medians), the RMS (RMS² = mean² +
  SD²) and the MAE.
- **Limits of agreement.** The Bland–Altman lines of a figure are the bias and the bias ± 1.96 SD of the scored
  records (peaks on EDB), the points outside the axes included, so they equal the mean and SD of the tables;
  the captions add the repeated-measures limits over beats (Bland and Altman 2007, several observations per
  subject) with their 95 % CIs.
- **Differences.** Each paired comparison uses the observations available for both methods. Δ is the method's score minus the score of the comparison method (the reference row of the table), with its 95 % CI. Where the CI excludes 0 the text gives the size of the change and the interval of that size, *lower by 7.5 ms (95 % CI 6.1 to 8.9 ms)* for Δ = -7.5 ms; otherwise it gives the signed difference, *no difference detected (Δ = +0.7 ms, 95 % CI -3.2 to +6.5 ms)*: an interval that includes 0 leaves the direction unresolved and does not show that the methods are equivalent. The rule sets no minimum effect size for practical importance: the reader judges relevance. Where the intervals include 0 the row lists those methods and states how one was selected (the fastest in this run without an optional dependency); a row without a paired comparison is *descriptive, no recommendation*. The robust bias moves in whole samples (2 ms at 500 Hz on LUDB), which is why its CI can touch the estimate. **Bold** indicates that the entire 95 % CI of the paired difference against the reference row favors the method: a lower error, or a higher sensitivity or positive predictive value. One rule for every statistic (ΔRMS, ΔSD, Δ|robust bias|, Δrobust SD, ΔSe). The intervals are not adjusted for the number of comparisons: each is a 95 % interval for its own difference, so among many comparisons a few marked differences are expected by chance (about one in twenty of the comparisons with no true difference).
- **Uncertainty in the estimates.** An ECG parameter, from a human or an algorithm, is an estimate valid only
  within the model and estimation scheme that produced it, and is reported with its confidence interval
  ([Fattahi & Sameni 2022](https://doi.org/10.1109/TSP.2022.3182113)); these pages follow that rule.
- **Resampling.** 4000 bootstrap resamples, seed 0. The
  resampling unit is the record; the patient-clustered tables (labeled as such) resample
  patients, and the noise stress tests resample (record, segment) units. A paired comparison uses the same
  resampled units for both methods.

**Evidence grades.** **A**: a paired 95 % CI on the same records supports the row. **B**: validation numbers only (no paired CI supports the choice, e.g. the fastest of several methods whose intervals include 0). **C**: not scored in this run.

## The figures

- **One fixed color per method**, the same on every page, from one 8-color palette (blue, orange, aqua, yellow,
  magenta, green, violet, red; checked for color-vision deficiency; benchmarks/common/style.py): OSET per-beat
  median blue, ecg-kit wavedet orange, OSET fusion (12SL) green, OSET fusion (human annotations) violet, OSET
  wavedet red, NeuroKit2 DWT aqua, OSET average beat yellow, ECGDeli magenta; further methods are gray and differ by
  marker. The references (12SL, Uni-G, the human annotations and the inter-observer band) are neutral grays and
  black. No panel has more than eight colored series, and no two series of a panel share color and marker (a
  build check).
- **Marker fill is the family and the record set.** Filled: an OSET method; hollow with a thicker edge: an external
  method (ecg-kit, ECGDeli, NeuroKit2); hollow on a dashed bar: a bias-corrected variant (its base method's color);
  half-filled: the same method on another record set (the cross-fitted LUDB records); faded: the paired 95 % CI
  includes 0. Four colors are pale on white, so a method is always **named in text** (the y axis of an
  error-interval chart, a direct label or the legend), never by color alone.
- **The error-interval (forest) chart** is the lead figure of each page: one panel per measure, each on its own
  scale; per method a dot at the mean error, a thick bar for ± 1 SD and thin caps for the 95 % CI of the mean. The
  gray band is the reference disagreement (two human annotators on QTDB; Uni-G against 12SL on PTB-XL). A row far off
  the scale is clipped at the edge with its mean ± SD written there. The fusion has the largest filled marker; a
  *bias-corrected* single method (the method minus its per-point bias, estimated on the other folds, the fair contrast for
  the fusion) is hollow with a dashed bar.
- **One quantity per axis.** No axis carries two measures, and no claim compares or averages different measures.
- **Titles and captions.** Each figure's assertion title is printed above it and its caption below; the images
  carry no title. Both are written from the run's numbers. Every figure passes a collision check (no two texts
  overlap; none leaves the canvas or crosses a line or marker) when it is built.
- **Not available in this run.** A figure, table or section whose data the run does not hold is left out with that
  note; nothing is drawn from invented values.
- Bias–SD planes, the full method sets and the paired ΔRMS charts are in the full method comparison of each page.

## How differences are reported

Every comparison is reported as the paired difference (method − reference row) with its 95 % percentile bootstrap CI over records (over patients where a patient has several records), in the unit of the measure; the two methods are compared on the same resampled records. A CI that excludes 0 is reported as "lower (or higher) by X (95 % CI a to b)", the size of the change with the interval of that size, both endpoints positive; otherwise as "no difference detected (Δ = X, 95 % CI a to b)", signed. No p value is printed and none is adjusted. The rule sets no minimum effect size, and the sampling floor is descriptive only; the words better, relevant, clinically meaningful and negligible are not used. Bold marks a CI that lies entirely on the favorable side of 0; an interval that includes 0 leaves the direction unresolved. The intervals are not adjusted for the number of comparisons: each is a 95 % interval for its own difference, so among many comparisons a few marked differences are expected by chance (about one in twenty of the comparisons with no true difference). Where several pairs are shown the number of comparisons is stated. The CSE 2σ tolerances are descriptive context (the share within tolerance, the ECDF markers), never a threshold for a claim. The sample quantization (Ts/√6 for a point, Ts/√3 for an interval) is quoted only where it explains the width of a CI. On a measure quantized to the sampling grid (a median of errors that are whole samples, e.g. a robust bias in steps of 2 ms at 500 Hz) an interval can end exactly at 0 or be a single value such as [+2.0, +2.0]; it is read by the same rule (marked only when it excludes 0), and a zero is printed without a minus sign.

## Who made the references

The references of LUDB, QTDB, EDB and MIT-BIH are called *human annotations* on these pages; GE 12SL and Uni-G are named as programs. This table quotes what each database's source says about it, attributed.

| Database | Who made the reference, as the source states it |
|---|---|
| [LUDB](https://physionet.org/content/ludb/1.0.1/) | "The boundaries and peaks of P, T waves and QRS complexes were determined by certified cardiologists" by "an eye inspection of each ECG signal and independently for each of 12 leads"; the page does not say how many (Kalyakulina et al., IEEE Access 8, 2020, [doi:10.1109/ACCESS.2020.3029211](https://doi.org/10.1109/ACCESS.2020.3029211)) |
| [QTDB](https://physionet.org/content/qtdb/1.0.0/) | q1c: "manually determined waveform boundary measurements for selected beats (annotator 1 only -- second pass)"; q2c: "(annotator 2 only -- second pass; available for only 11 records)"; the page names the annotators "annotator 1" and "annotator 2" only (Laguna et al., Computers in Cardiology 24, 1997) |
| [European ST-T (EDB)](https://physionet.org/content/edb/1.0.0/) | "Two cardiologists worked independently to annotate each record beat-by-beat"; "Annotations made by the two cardiologists were compared, disagreements were resolved by the coordinating group in Pisa" (Taddei et al., Eur. Heart J. 13, 1992) |
| [MIT-BIH arrhythmia](https://physionet.org/content/mitdb/1.0.0/) | "Two cardiologists independently reviewed each recording, correcting beat detections and classifications"; "Disagreements were reviewed and resolved by consensus to produce the reference annotations" (Moody and Mark, MIT-BIH Arrhythmia Database Directory) |
| [PTB-XL](https://physionet.org/content/ptb-xl/1.0.3/) | the diagnostic statements: "The raw waveform data was annotated by up to two cardiologists" (Wagner et al., Sci. Data 7, 2020, [doi:10.1038/s41597-020-0495-6](https://doi.org/10.1038/s41597-020-0495-6)). The fiducial and measurement references of these pages are not those statements but the GE 12SL and Uni-G outputs of PTB-XL+, two algorithms |

## Data use and the test set

> [!IMPORTANT]
> **Tuned on these records.** OSET's methods were tuned and selected on LUDB, QTDB, EDB, MIT-BIH DS1 and PTB-XL records of the legacy lists; the external methods were not tuned on any of them. Performance estimates for OSET on those records may therefore be optimistic. In cross-fitting, each held-out fold is excluded from the calibration that scores it; this cannot undo earlier use of the records in method development. The locked test (PTB-XL fold 10) is a separate analysis, scored once.

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| QTDB | human annotations (q1c), 2 leads | 105 records | 52 records, to develop OSET's delineators | 53 records, seen during development | **none**: every record was seen during development |
| PTB-XL | GE 12SL and Uni-G (PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |
| MIT-BIH arrhythmia | human beat labels | 48 records (47 subjects) | 22 records (22 subjects), DS1, to develop OSET's R-peak detectors | 22 records (22 subjects), DS1 again, not a separate validation set | 22 records (22 subjects), DS2; reported during development by ecg-diagnosis, so not untouched, **locked** |
| MIT-BIH noise stress test | beats of the clean records | 12 records (2 subjects) | none set aside | 12 records (2 subjects), every noisy record, seen during development; its two clean records are in MIT-BIH DS1 | **none**: every record was seen during development |
| European ST-T | human ST annotations | 90 records (79 subjects) | none set aside | 90 records (79 subjects), every record, seen during development | **none**: every record was seen during development |
| BUT PDB | human P-wave annotations | 50 records | none set aside | 50 records, every record, seen during development | **none**: every record was seen during development |
| PWAVE | human P-wave annotations | 12 records | none set aside | 12 records, every record, seen during development | **none**: every record was seen during development |

- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.
- QTDB: The tuning and validation halves are record-disjoint (the database does not name its subjects).
- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).
- MIT-BIH arrhythmia: DS1 and DS2 are record-disjoint (de Chazal et al. 2004); records 201 and 202 come from the same subject, 201 in DS1 and 202 in DS2.

The legacy PTB-XL lists of ecg-diagnosis (400 tuning, 500 held-out and 1000 end-to-end records) are **patient-disjoint** from folds 9 and 10: the split by patient v2 leaves out every record whose patient has a record in any used list (2780 patients; `config/splits/ptbxl_patient_v2.json`). Fold 9 keeps 1420 records of 1318 patients, fold 10 1341 of 1233.

## Honesty notes

- **The PTB-XL test set (fold 10) was scored once**, by a sealed run of the pre-registered rows; its numbers are only in the [fiducial page, Section 8](ecg-fiducial-points/README.md#8-the-locked-test-pre-registered), beside the validation numbers. Every other number on these pages is a validation number.
- **No untouched human-annotation test set exists.** LUDB, QTDB, EDB, MIT-BIH DS1 and the noise stress test were used during development.
- **Paced MIT-BIH records (open point).** The R peaks of ecg_delineate_12lead lie +73.6 [+0.0, +88.9] ms from the reference R on the 4 paced records (robust bias).
- **Known failure modes.** Non-conducted P waves are missed by construction; no P wave is reported in atrial fibrillation or flutter.

## Protocol in brief

See also [the full protocol](PROTOCOL.md) (protocol version 3). Each reference beat is matched one to one to a method beat within 150 ms; errors are method − reference; every interval is a 95 % percentile interval of the record bootstrap (4000 resamples, seed 0); each method is compared with the reference row on the same resampled records. The seed is fixed, so a rebuild from the same run prints the same intervals and the same marks. The intervals are not adjusted for the number of comparisons: each is a 95 % interval for its own difference, so among many comparisons a few marked differences are expected by chance (about one in twenty of the comparisons with no true difference). The databases are never merged.

## Where the numbers come from

Every number on the pages comes from the archived run 20261224T162447Z_93b9d5c; no method is run to build them. The marks (bold cells, faded markers, the counts of marked differences) are decided from the paired intervals by the rule of protocol version 3. Each per-benchmark report under `results/LATEST/` scores the stored method outputs of that run, and the pages read the score tables of those reports (14 benchmarks, 10394 score rows): every estimate, interval, paired difference, reference row and stratum on a page is the one its report prints. The 12-lead delineators ran with `cluster_exclude_incomplete=False`: a beat cut by the start or end of the record is clustered and delineated like the others. The function leaves such beats out by default, so pass this argument to reproduce the numbers with OSET v5.1.0. The post-hoc analyses of the pages (the bias-corrected single methods, the fusion against each method, the spread decomposition, the patient-clustered intervals) are computed from the run's per-beat tables by the same protocol.

## How the pages are made

From the public folder of the repository: `python -m benchmarks.common.pages --run RUN_DIR` regenerates every page, table and figure from one run folder of the archive (`python -m benchmarks.run_all --from-archive RUN_DIR` does it after regenerating the reports). Figures are 7.2 in wide (double column) at 300 dpi; `--pdf` writes a vector PDF beside each PNG (not committed). The build checks every figure for text collisions, texts crossing lines or markers, color clashes and the number of colored series, every Markdown table for its cell count, and every image for a page that shows it.
