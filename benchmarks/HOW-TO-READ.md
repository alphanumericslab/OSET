# How to read the benchmark pages

## The results

- **The reference.** The human annotations (LUDB, QTDB, EDB, MIT-BIH; who made them: [below](#who-made-the-references))
  come first; GE 12SL and Uni-G (PTB-XL+) are algorithms, so their benchmarks measure concordance. They place the
  boundaries by different conventions (L, X, G: see the
  [fiducial page](ecg-fiducial-points/README.md#1-the-references-disagree)); a method calibrated to one shows an
  offset against another.
- **Data use.** *Validation (seen)*: records used while the methods were developed. *Cross-fitted*: each record is
  scored by a calibration fitted on the other folds. *Validation, not used for calibration*: PTB-XL fold 9. *Test*:
  PTB-XL fold 10, scored once (the locked test), its numbers only in the [fiducial page, Section 8](ecg-fiducial-points/README.md#8-the-locked-test-pre-registered), beside validation.
- **Mean ± SD of the error** (method − reference) is the primary pair. Every SD names its level: **over beats**
  (LUDB, QTDB: one error per reference beat), **over records** (PTB-XL: one global value per record) or **over
  episode peaks** (EDB). The leaderboards add the within-record and between-record SDs; beside them the robust bias
  and robust SD (over record medians), the RMS (RMS² = mean² + SD²) and the MAE.
- **Limits of agreement.** The Bland–Altman lines of a figure are the bias and mean ± 1.96 SD of the points drawn;
  the captions add the repeated-measures limits over beats (Bland and Altman 2007, several observations per
  subject) with their 95 % CIs.
- **Differences.** Each row gives the measured result and its evidence, nothing more: the paired difference against the reference row with its 95 % CI (Holm-adjusted for the ΔRMS within a table). Where the CI excludes 0 the text says *lower by X [a, b]*; otherwise *no difference detected (X [a, b])*. There is no minimal relevant difference and no threshold: the reader judges relevance. Where the CIs include 0 the row names the tied methods and the factor that picks one (the tie-break); a row without a paired test is *descriptive, no recommendation*. The robust bias moves in whole samples (2 ms at 500 Hz on LUDB), which is why its CI can touch the estimate. **Bold** marks a paired 95 % CI against the reference row that excludes 0 on the lower side; for the ΔRMS, the only Δ with a Holm p, the Holm-adjusted p within the database's table is also below 0.05. Nothing else is implied.
- **Why every number carries a CI.** An ECG parameter, from a human or an algorithm, is an estimate valid only
  within the model and estimation scheme that produced it, and is reported with its confidence interval
  ([Fattahi & Sameni 2022](https://doi.org/10.1109/TSP.2022.3182113)); these pages follow that rule.
- **Resampling.** 4000 bootstrap resamples, seed 0, unit
  record; the paired tests use the same resampled records.

**Evidence grades.** **A**: a paired 95 % CI on the same records supports the row. **B**: validation numbers only (no paired CI supports the choice, e.g. a tie decided by the tie-break). **C**: not scored in this run.

## The figures

- **One fixed colour per method**, the same on every page, from one 8-colour palette (blue, orange, aqua, yellow,
  magenta, green, violet, red; checked for colour-vision deficiency; benchmarks/common/style.py): OSET per-beat
  median blue, ecg-kit wavedet orange, OSET fusion (12SL) green, OSET fusion (human annotations) violet, OSET
  wavedet red, NeuroKit2 DWT aqua, OSET average beat yellow, ECGDeli magenta; further methods are grey and differ by
  marker. The references (12SL, Uni-G, the human annotations and the inter-observer band) are neutral greys and
  black. No panel has more than eight coloured series, and no two series of a panel share colour and marker (a
  build check).
- **Marker fill is the family and the record set.** Filled: an OSET method; hollow with a thicker edge: an external
  method (ecg-kit, ECGDeli, NeuroKit2); hollow on a dashed bar: a calibrated variant (its base method's colour);
  half-filled: the same method on another record set (the cross-fitted LUDB records); faded: the paired 95 % CI
  includes 0. Four colours are pale on white, so a method is always **named in text** (the y axis of an
  error-interval chart, a direct label or the legend), never by colour alone.
- **The error-interval (forest) chart** is the lead figure of each page: one panel per measure, each on its own
  scale; per method a dot at the mean error, a thick bar for ± 1 SD and thin caps for the 95 % CI of the mean. The
  grey band is the reference disagreement (two human annotators on QTDB; Uni-G against 12SL on PTB-XL). A row far off
  the scale is clipped at the edge with its mean ± SD written there. The fusion has the largest filled marker; a
  *calibrated* single method (the method minus a per-point offset fitted on the other folds, the fair contrast for
  the fusion) is hollow with a dashed bar.
- **One quantity per axis.** No axis carries two measures, and no claim compares or averages different measures.
- **Titles and captions.** Each figure's assertion title is printed above it and its caption below; the images
  carry no title. Both are written from the run's numbers. Every figure passes a collision check (no two texts
  overlap; none leaves the canvas or crosses a line or marker) when it is built.
- **Not available in this run.** A figure, table or section whose data the run does not hold is left out with that
  note; nothing is drawn from invented values.
- Bias–SD planes, the full method sets and the paired ΔRMS charts are in each page's LEADERBOARD.md.

## How differences are reported

Every comparison is reported as the paired difference (method − reference row) with its 95 % percentile bootstrap CI over records, and, where several pairs are shown, with Holm's correction within the table and the family size stated. A CI that excludes 0 is reported as "lower (or higher) by X [a, b]", otherwise as "no difference detected (X [a, b])". No minimal relevant difference is defined and no floor gates a result; the words better, relevant, clinically meaningful and negligible are not used. Bold marks a CI that excludes 0 after Holm's adjustment and nothing more. The CSE 2σ tolerances are descriptive context (the share within tolerance, the ECDF markers), never a threshold for a claim. The sample quantisation (Ts/√6 for a point, Ts/√3 for an interval) is quoted only where it explains the width of a CI.

## Who made the references

Every reference is called *human annotations* on these pages, whoever made it; this table quotes what each database's source says about it, attributed.

| Database | Who made the reference, as the source states it |
|---|---|
| [LUDB](https://physionet.org/content/ludb/1.0.1/) | "The boundaries and peaks of P, T waves and QRS complexes were determined by certified cardiologists" by "an eye inspection of each ECG signal and independently for each of 12 leads"; the page does not say how many (Kalyakulina et al., IEEE Access 8, 2020, [doi:10.1109/ACCESS.2020.3029211](https://doi.org/10.1109/ACCESS.2020.3029211)) |
| [QTDB](https://physionet.org/content/qtdb/1.0.0/) | q1c: "manually determined waveform boundary measurements for selected beats (annotator 1 only -- second pass)"; q2c: "(annotator 2 only -- second pass; available for only 11 records)"; the page names the annotators "annotator 1" and "annotator 2" only (Laguna et al., Computers in Cardiology 24, 1997) |
| [European ST-T (EDB)](https://physionet.org/content/edb/1.0.0/) | "Two cardiologists worked independently to annotate each record beat-by-beat"; "Annotations made by the two cardiologists were compared, disagreements were resolved by the coordinating group in Pisa" (Taddei et al., Eur. Heart J. 13, 1992) |
| [MIT-BIH arrhythmia](https://physionet.org/content/mitdb/1.0.0/) | "Two cardiologists independently reviewed each recording, correcting beat detections and classifications"; "Disagreements were reviewed and resolved by consensus to produce the reference annotations" (Moody and Mark, MIT-BIH Arrhythmia Database Directory) |
| [PTB-XL](https://physionet.org/content/ptb-xl/1.0.3/) | the diagnostic statements: "The raw waveform data was annotated by up to two cardiologists" (Wagner et al., Sci. Data 7, 2020, [doi:10.1038/s41597-020-0495-6](https://doi.org/10.1038/s41597-020-0495-6)). The fiducial and measurement references of these pages are not those statements but the GE 12SL and Uni-G outputs of PTB-XL+, two algorithms |

## Data use and the test set

> [!IMPORTANT]
> **Tuned on these records.** OSET's methods were tuned and selected on LUDB, QTDB, EDB, MIT-BIH DS1 and PTB-XL records of the legacy lists; the external methods were not tuned on any of them. This favours OSET on every number that is not a test number.

Training, validation and the unseen test set, per database, never mixed. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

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

The full protocol is [PROTOCOL.md](PROTOCOL.md) (protocol version 2). Each reference beat is matched one to one to a method beat within 150 ms; errors are method − reference; every interval is a 95 % percentile interval of the record bootstrap (4000 resamples, seed 0); each method is compared with the reference row on the same resampled records, with Holm's correction within a table. The databases are never merged.

## How the pages are made

From the public folder of the repository: `python -m benchmarks.common.pages --run RUN_DIR` regenerates every page, table and figure from one run folder of the archive (`python -m benchmarks.run_all --from-archive RUN_DIR` does it after regenerating the reports). Figures are 7.2 in wide (double column) at 300 dpi; `--pdf` writes a vector PDF beside each PNG (not committed). The build checks every figure for text collisions, texts crossing lines or markers, colour clashes and the number of coloured series, every Markdown table for its cell count, and every image for a page that shows it.
