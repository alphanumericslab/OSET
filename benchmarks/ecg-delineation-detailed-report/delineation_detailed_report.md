# Multilead Delineation of the 12-Lead ECG by Per-Beat Medians and Bayesian Fusion: Design, Development Study and Validation in the OSET Benchmark

*Technical report, 2026-12-26. Development data come from an earlier reference implementation of the same designs, which is not public. Validation data come from the OSET benchmark [ECG fiducial points](../ecg-fiducial-points/README.md), run `20261224T162447Z_93b9d5c` (2026-12-24), scored under protocol version 3.*

## Abstract

**Objective:** To design and evaluate a multilead delineator of the resting 12-lead ECG that reports the P, QRS and T boundaries, globally and lead by lead. **Methods:** Every dominant beat is delineated separately and each fiducial point is the median over the beats (OSET per-beat median). QRS boundaries come from the spatial velocity and P and T boundaries from an area indicator. The T end is the median of three estimators, and a P end at the QRS onset is moved to the knee of the P curve. A best linear unbiased (Bayesian) fusion combines the per-beat median, a wavelet delineator and a third configuration, each corrected by its bias on a training set. More than 70 configurations in six families were compared during development. The OSET implementation was then scored in the OSET benchmark against cardiologists' annotations (LUDB, QTDB) and the GE 12SL program (PTB-XL). **Results:** PTB-XL validation fold 9 contained 1420 records from 1318 patients, none of them in the training records or in any record list used in development. On the 1413 records with a QT for both methods, the fusion calibrated to 12SL had a QT error of +1.3 ± 15.4 ms against 12SL and reduced the RMS QT error relative to the per-beat median by 1.8 ms (95 % CI 1.1 to 2.6 ms). On LUDB under 5-fold cross-fitting, the fusion calibrated to the annotations reduced the RMS QT error relative to the per-beat median by 7.5 ms (95 % CI 6.1 to 8.9 ms). On QTDB no difference in RMS QT error from the per-beat median was detected. **Conclusion:** Against the same-lead LUDB marks, the per-beat median had a lower RMS error than both wavedet implementations at every point; against 12SL, no compared method had a lower RMS error than the fusion calibrated to 12SL. Across leads on LUDB, the wavedet implementations had lower RMS errors at the QRS boundaries. The fusion calibrated to 12SL moved the estimates away from the LUDB annotations, and the fusion calibrated to the annotations moved them away from 12SL. **Significance:** The design, its alternatives and an open, reproducible benchmark are reported together, with development and validation numbers kept apart.

**Index Terms:** electrocardiography, ECG delineation, fiducial points, QT interval, wavelet transform, Bayesian fusion, best linear unbiased estimator, benchmark, LUDB, QTDB, PTB-XL.

## I. Introduction

### A. Background

Automated ECG interpretation rests on the fiducial points of each wave: the P onset and end, the QRS onset and end, and the T end. The clinical intervals (PR, P duration, QRS duration and QT) are differences of these points. A program that reports one value per point for the whole 12-lead recording must define that value. The usual definition is the earliest onset and the latest end over the leads, measured on a representative beat [9], [10]. The QT interval is to be measured in the lead with the longest QT, and leads that differ by more than 40 ms are to be distrusted [26].

The difficulty of delineation is uneven across the points. The QRS boundaries are sharp. The P and T boundaries are where a slow wave merges into the baseline, so their position depends on the noise, the baseline and the definition of "end". On 402 QTDB beats marked by both annotators, the mean difference in T-end time (second annotator minus first) was +5.8 ms (SD 39.8 ms; Section V-A).

### B. Related work

Multilead QRS boundaries are commonly found on the spatial velocity, the root sum of squares of the lead derivatives, by a threshold on its range [9], [10]. For the T end, Zhang et al. proposed an area indicator that is robust to noise and baseline wander [11]. Martínez et al. described a wavelet delineator (wavedet) evaluated on the standard databases [12]. Almeida et al. extended it to multiple leads by spatially projected leads and selection rules [13]; the ecg-kit toolbox implements it [14]. Model-based approaches fit wave models and derive the boundaries from the parameters, and their Cramér–Rao bounds depend on the wave width, the number of beats, the sampling rate and the leads [19]. Robust weighted averaging forms a representative beat that down-weights outlying beats [15]. Li et al. estimated the QT as the median of several independent estimators [16]. Subspace methods enhance a wave before delineation: nonstationary component analysis (NSCA) [17] for a wave's own window, and periodic component analysis (PiCA) [18] for the beat-to-beat periodic part of the signal.

Public references are scarce. LUDB provides lead-by-lead annotations of every wave on 200 12-lead records [2]. QTDB provides two-lead annotations of selected beats, with a second annotator on part of them [3]. For large 12-lead sets, PTB-XL+ provides the global measurements of two commercial programs, GE 12SL and the University of Glasgow Program (Uni-G), on the PTB-XL records [4], [5]. Agreement with a program is concordance, not accuracy.

### C. Contributions

- A multilead delineator (OSET per-beat median) that delineates every dominant beat separately and takes the median of each point over the beats. It uses a three-estimator T end and a knee rule for a P end that runs into the QRS onset.
- A minimum-variance (best linear unbiased) fusion of three delineators per wave, calibrated to a chosen reference (12SL or human annotations). It uses robust bias and covariance estimates, non-negative weights and an outlier gate.
- A controlled comparison of more than 70 configurations in six families (boundary rule, wave model, baseline, representative beat, baseline filter, fusion) against cardiologists' annotations and against 12SL.
- A validation of the OSET implementation in an open benchmark. The benchmark uses PTB-XL splits with no patients in common, one-to-one matching with misses counted, record-bootstrap confidence intervals, and external delineators (ecg-kit wavedet, ECGDeli, NeuroKit2).

### D. Organization

Section II describes the databases and references. Section III describes the pipeline, the methods and the fusion. Section IV gives the evaluation protocol. Section V reports the development study and the validation in the OSET benchmark. Section VI discusses where the two sets of numbers agree and where they differ, and Section VII lists the limitations. Section VIII concludes. The appendices give the parameters, the source of every number and the reproduction steps.

## II. Materials

### A. Databases

All databases are from PhysioNet [1] and were read in place, without modification. Table I lists them and, for each, the training, validation and test sets used in this report.

The terms are used in their standard sense. The **training set** holds the records used to fit or tune a method. The **validation set** holds the records used to compare and choose methods, so numbers on it are optimistic for the chosen method. The **test set** is held out of every fit, tuning and choice, and is scored once. Every number in this report comes from a training or validation set. No human-annotated database has a test set, because every LUDB, QTDB and MIT-BIH record was seen during development.

**Table I. Databases, references and data use.** Records seen during development are validation records. PTB-XL splits have no patients in common.

| Database | Content | Reference | Training set | Validation set | Used for |
|---|---|---|---|---|---|
| LUDB [2] | 200 records × 10 s, 12 leads, 500 Hz | cardiologists: onset, peak and end of P, QRS and T in every lead | 100 records (fixed half, seed 96): settings of earlier rounds and the human-annotation fusion of the development study; in the OSET benchmark, 5-fold cross-fitting for the human-annotation fusion | 100 records (the other half); development tables also report all 200 records | all points, lead by lead and across leads |
| QTDB [3] | 105 records × 15 min, 2 leads, 250 Hz; about 3500 beats marked by annotator 1 (q1c), about 400 also by annotator 2 (q2c) | annotators: P onset, peak, end; QRS onset, end; T peak, end | 52 records (fixed half) | 53 records; development tables also report all records | all points; inter-annotator agreement |
| PTB-XL [4] with PTB-XL+ [5] | 21 799 records × 10 s, 12 leads, 500 Hz | GE 12SL global PR, P duration, QRS duration, QT; Uni-G (OSET benchmark only) | 400 records (seed 7099; 399 patients): calibration of OSET fusion (12SL); OSET benchmark only: folds 1–8 (15 409 records) for OSET fusion (12SL, refit) and OSET fusion (Uni-G) | development: 500 records (method comparison and choice) and 1000 records (seed 2030; end-to-end checks); OSET benchmark: fold 9, 1420 records (1318 patients), not used for any training, no patient in common with any record list used in development | intervals |
| MIT-BIH arrhythmia [6] | 48 records × 30 min, 360 Hz (paced records 102, 104, 107, 217 left out: 44 records) | beat labels (AAMI classes) | DS1 [20] (22 records): R-peak detector development | DS1 + DS2 in the development study | QRS detection, beat classes |
| MIT-BIH noise stress test [7] | records 118 and 119 at 24 to −6 dB SNR | beat labels of the clean records | none | all noisy records | QRS detection under noise |
| BUT PDB [28] | 50 records × 2 min, 2 leads, 360 Hz, pathological rhythms, drawn from MIT-BIH databases | cardiologists: P peaks of every atrial event | none | all records | P-wave detection |
| MIT-BIH P-wave annotations (`pwave`) [27] | 12 records × 30 min, 360 Hz | cardiologists: P peaks of every atrial event | none | all records | P-wave detection |
| European ST-T [8] | 90 records × 2 h, 2 leads, 250 Hz | cardiologists: ST deviation at J + 80 ms at the episode peaks | none | all ST episodes | ST level |

PTB-XL fold 10 (1341 records, 1233 patients) is the benchmark's test set. OSET has scored it once, by a sealed run of pre-registered rows. Those results are published in the OSET benchmark and are not reproduced here.

### B. References and why they disagree

The references are used in a fixed order: the cardiologists' annotations first, GE 12SL second. No other algorithm is used as a reference. The external delineators of Section III-F are compared methods, never references. Three properties of the references shape every result in Section V.

1) *Lead marks versus global points.* LUDB marks every point lead by lead, while the methods report one global point per record. Two comparisons are therefore made (Fig. 1). *Lead by lead* (convention "L against L") compares each lead's point with the mark in the same lead. *Across leads* (convention "G against X") compares the global point with the earliest onset and latest end marked in any lead, the definition of the global point [9], [10]. In the OSET benchmark, the across-lead reference of a beat is built from the leads that mark its QRS complex: each lead contributes its own QRS onset and end, its last P mark peaking up to 0.4 s before its QRS onset, and its first T mark peaking up to 0.6 s after its QRS end. The reference onset is the earliest and the reference end the latest of these lead marks, with no outlier rule; a lead without a mark of a wave is left out for that wave. The development study applied an outlier rule to the T end (Section IV-B). On the same LUDB beats, the cardiologists' earliest QRS onset lies 12.4 ms before their median lead onset, and their latest QRS end 16.2 ms after it. For the P wave the figures are 19.2 and 17.3 ms, and the latest T end lies 30.0 ms after the median lead T end. An extreme of 12 marks moves away from the typical lead by these amounts whatever the method measures. The across-lead error therefore mixes the accuracy of the method with the definition of the reference.

2) *Two annotators on QTDB.* The disagreement between q2c and q1c bounds the accuracy that can be shown on QTDB. In the OSET benchmark, the SD of q2c − q1c is 14.5 ms (QRS onset), 18.6 ms (QRS end), 31.7 ms (T end), 21.0 ms (QRS duration) and 38.4 ms (QT) (7 records, 271 beat pairs).

3) *Programs as references.* 12SL and Uni-G are algorithms with their own conventions. On PTB-XL fold 9, Uni-G − 12SL is −0.1 ms (SD 15.7) for the P duration, −3.6 ms (SD 14.0) for the PR, +1.8 ms (SD 8.6) for the QRS duration and +0.6 ms (SD 17.3) for the QT. 12SL places the QRS onset 13–17 ms later than the LUDB annotators. A method calibrated to one reference is expected to move away from the other.

![Fig. 1](figures/oset_conventions_ludb.png)

**Fig. 1.** The two LUDB scoring conventions on one beat. (a) One beat, four of the 12 leads. (b) The QRS complex: L, the annotator's mark in one lead; X, the earliest onset and latest end over the 12 leads (dashed); G, a method's global point (blue). "L against L" compares lead marks; "G against X" compares the global point with the 12-lead extremes. *Figure: OSET benchmark `benchmarks/ecg-fiducial-points`, run 20261224T162447Z_93b9d5c, reproduced with credit.*

## III. Methods

### A. Naming

Table II defines the name of every method used in this report. The same names are used in the text, tables and figures. OSET methods are calls of one function, `ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source=...)`, in the OSET toolbox (Python and MATLAB). The development study used an earlier reference implementation of the same designs, which is not public. Its configurations are named by the codes of Table III. The configuration selected in the development study, code C_pend_knee, is the design published as OSET per-beat median.

**Table II. Method names.** Origin: *literature*, a published method applied as published; *adapted*, a published method with stated changes; *designed here*, a design of this work (it may combine published components).

| Name | Call or source | Logic | Origin |
|---|---|---|---|
| OSET per-beat median | `fiducial_source="per_beat_median"` (`ecg_delineate_per_beat_median`) | every dominant beat delineated alone by the rules of Section III-C; each point the median over the beats; development code C_pend_knee | designed here, from published components [9]–[11], [16] |
| OSET average beat | `fiducial_source="average"` (`ecg_delineate_avg_beat`) | the same rules on the sample-wise median beat of the dominant beats; development code D | designed here, from published components [9]–[11] |
| OSET wavedet | `fiducial_source="wavedet"` (`ecg_delineate_wavedet`) | OSET's reimplementation of the wavelet delineator [12] with the multilead selection rules [13], run on every dominant beat given the pipeline's R peaks; per-beat marks merged as medians | adapted from [12]–[14]: a reimplementation inspired by the ecg-kit code and the published papers, not a reference implementation; given external R peaks; median merge over beats |
| OSET LSIM | `fiducial_source="lsim"` (`ecg_delineate_lsim`) | every dominant beat delineated lead by lead by latent structure influence models (OSET's implementation); global point the median over the leads; merged like the per-beat median | OSET implementation; the global rule and the merge designed here |
| OSET fusion (12SL) | default of `ecg_delineate_12lead`; `bayes_reference="12sl"` (`ecg_delineate_fusion_bayes`) | minimum-variance fusion (Section III-E) of OSET per-beat median, OSET wavedet and a third configuration per wave, calibrated to 12SL on the 400-record PTB-XL training set (calibration sha256 prefix bd892a91) | designed here (the estimator is the standard best linear unbiased estimator) |
| OSET fusion (12SL, refit) | benchmark only | the same fusion refitted on PTB-XL folds 1–8 | designed here |
| OSET fusion (Uni-G) | benchmark only | the same fusion calibrated to Uni-G on PTB-XL folds 1–8; not distributed with OSET | designed here |
| OSET fusion (human annotations) | `bayes_reference="cardiologists"` | the same fusion calibrated to the LUDB across-lead marks (calibration sha256 prefix 04f7a9ec); in the benchmark also *cross-fitted*: each LUDB fold scored by the calibration fitted on the other four | designed here |
| hybrid (development only) | development study only | OSET per-beat median with the global QRS end and T end the mean of OSET per-beat median and OSET wavedet; lead points unchanged | designed here |
| ecg-kit wavedet | ecg-kit [14] | the original MATLAB wavedet code, run by the OSET benchmark | literature [12]–[14] |
| ECGDeli | PTB-XL+ [5] | the ECGDeli fiducial points distributed with PTB-XL+ (read, not run) | literature [5] |
| NeuroKit2 DWT, CWT, peak | NeuroKit2 0.3.0 | NeuroKit2's delineators; the variant chosen by the benchmark's pre-registered rule | literature (software) |

### B. Pipeline

The pipeline processes 10 s windows of the 12-lead ECG, in µV, matching the resting ECG for which it is designed. Longer records are processed as consecutive 10 s windows. It has five stages.

1) *Filtering.* A zero-phase linear high-pass filter with a 0.5 Hz cutoff, and a zero-phase notch at the mains frequency when present. The AHA recommendations allow zero-phase linear filters up to 0.67 Hz [25]. Pacemaker spikes are removed before delineation.

2) *R peaks.* A likelihood-based multilead detector (`peak_det_likelihood`) combines the leads by their power envelope. The peaks are then refined to the main QRS peak, so that every beat has one fiducial time for all leads (refractory period 200 ms, search half-width 100 ms).

3) *Beat clustering.* Beats are grouped by QRS shape (correlation threshold 0.9, amplitude ratio 2). The most frequent group is the dominant beat. A beat that the record does not wholly contain (its clustering window leaves the record, or enters a run at the record's edge in which every lead is constant) can be left unclustered, with no points and its R peak kept for the RR intervals (`cluster_exclude_incomplete=True`, the function's default). All numbers in this report were obtained with `cluster_exclude_incomplete=False`, so that beats cut by the start or end of the record are clustered. With OSET v5.1.0, pass `cluster_exclude_incomplete=False` to reproduce them; with this setting, OSET v5.1.0 reproduces the run's OSET per-beat median output exactly on all 1673 records (53 QTDB, 200 LUDB and 1420 PTB-XL records). This was not checked for the other methods.

4) *Representative beat.* The sample-wise median of the dominant beats is formed in every lead, over a window from 500 ms before to 700 ms after the R peak. The window is capped by the RR interval minus a 60 ms margin.

5) *Delineation and merging.* The fiducial points are found on every dominant beat separately (OSET per-beat median) or on the median beat (OSET average beat). In the per-beat method each point is the median over the beats. The points of the other beats are found by matching each beat to its group's representative beat.

The *global* points are found on curves that combine the leads: the spatial velocity for the QRS complex, and the root mean square (RMS) over the leads for the P and T waves. The RMS is taken over the eight independent leads (I, II, V1–V6). The *lead* points are searched inside the global windows on each lead's own signal. The global T end is the latest lead T end. A lead whose T end is more than 40 ms after the next latest is set aside, following the AHA recommendation to distrust a lead that differs by more than 40 ms [26]. In the per-beat method, the global T end of a record is the median over the beats of each beat's latest lead T end.

### C. Boundary rules of OSET per-beat median

1) *QRS onset and end.* The spatial velocity (the root sum of squares of the lead derivatives) falls below a fraction of its range before and after its peak [9], [10]. The lead QRS boundaries are searched inside the global QRS.

2) *P onset, P end and T end: the area indicator.* For a candidate boundary, the area indicator of Zhang et al. [11] is the area between the curve and its value at the candidate over a sliding window. The boundary is where the indicator is largest. It is applied to the RMS curve for the global points and to each lead for the lead points.

3) *P end: slope tightening.* The P end found by the area indicator is moved earlier to where the RMS of the lead derivatives falls to 0.2 of its steepest value within 60 ms of the P peak. This is a rule designed here. A P end placed on a flat tail after the wave is too late, and the derivative locates where the wave stops changing.

4) *P end: the knee rule.* Where the PR segment slopes toward the reference level at the QRS onset, the P curve does not settle after the wave. This happens with atrial repolarization or a drifting baseline. The curve then falls all the way to the QRS onset, and the area indicator returns the edge of its search window. The knee rule, designed here, is applied when the P end lies within 10 ms (`p_gap_ms`) of the QRS onset. The P end is then set to the knee of the P curve: the sample farthest below the chord from the P peak to 10 ms before the QRS onset. The last 10 ms are the reference window, where the curve is forced to zero. Rationale: a bound at the search limit is not a measurement. The knee is where the falling wave meets the sloping PR segment. A tested alternative, the minimum of the slope curve after the P downstroke, was later and gave larger errors on every measure.

5) *T end: three estimators.* The lead T end is the median of three estimators: (i) the area indicator; (ii) the end of the support of a half raised cosine fitted to the descending half of the T wave; (iii) the intersection of the tangent at the steepest point of a cubic fitted to the descending limb with the level of the fitted wave. Rationale: on LUDB the three have biases of different sign. The area indicator is late, the raised-cosine support is near zero with a larger spread, and the cubic-fit tangent is early (Section V-A). The median of independent estimators follows Li et al. [16]. The individual estimators are designed here, except the area indicator [11].

6) *Peaks.* The P and T peaks are the largest values of the RMS curve in the wave's search window. For the P wave, the latest hump reaching half the largest is taken.

7) *P onset at the search edge.* A P onset equal to the start of its search window is reported as found. The configuration C_pon_none, which reports it as not found, is used as a fusion input (Section III-E).

![Fig. 2](figures/dev_t_end_estimators.png)

**Fig. 2.** T-end estimators on one beat (LUDB record 1, lead II, median beat). (a) Tangents at the steepest point of the descending limb, taken from the recorded samples and from fitted models (half-Gaussian, cubic, half raised cosine), meeting a line fitted to the TP segment. Squares mark the model-based ends: partial-sigmoid inflection tangent, half-Gaussian end at three widths, and half-raised-cosine support. The dotted lines are the area-indicator end and the cardiologist's mark. (b) The half-Gaussian tangent meeting three baselines: the fitted level, the reference level before the QRS onset, and the TP-segment line. *Figure: development study.*

### D. Method families of the development study

The development study varied one element of the median-beat design at a time (code D, OSET average beat), and then combined the changes that helped. Table III gives the configurations grouped by idea. Each entry states the logic, the rationale and the origin.

**Table III. Configurations of the development study.** Each changes one element of D unless stated. Origin as in Table II.

| Code | Logic | Rationale | Origin |
|---|---|---|---|
| *Boundary rule: T end* | | | |
| D | median beat; area-indicator T end per lead; global T end the latest lead (40 ms guard) | baseline design | designed here, from [9]–[11], [26] |
| T_rms | global T end at the end of the RMS curve over leads | single-curve alternative to the latest lead | designed here |
| T_bazett | T-end search window scaled by (RR / 1 s)^0.5 | the T wave lengthens with the RR interval | adapted (Bazett scaling, [26]) |
| T_u150 | a second T lobe within 150 ms of the T summit counted as T wave, else U wave | separation of notched T from U waves | adapted from [26] |
| T_tan, T_tan_ref, T_tan_seg | tangent at the steepest descent of the recorded samples, meeting a fitted level, the reference level before the QRS onset, or a line fitted on the TP segment | the clinical tangent method | literature [26] (tangent); baselines designed here |
| *Wave model* | | | |
| T_hg (k = 2, 3, 4), T_hg_nls, T_hg_res | half-Gaussian fitted to the descending half; end at center + k widths (center fixed; free center by nonlinear least squares; k where the fit falls to its residual) | model-based end with a known error bound | adapted from [19] |
| T_tanhg (_ref, _seg) | tangent of the fitted half-Gaussian at its inflection point, meeting a level | a smooth tangent instead of a noisy sample slope | designed here, from [19], [26] |
| T_tanpoly (_ref, _seg) | tangent of a cubic fitted on the descending limb, meeting a level | as above, with a local polynomial | designed here |
| T_hann, T_tanhann | half raised cosine (finite support) fitted on the descending half; end at its support end, or its tangent meeting the level | a model whose end is defined, unlike a Gaussian tail | designed here |
| T_sig, T_sig_seg | partial sigmoid fitted on the descending limb; inflection tangent meeting its level (t0 + 2τ) | a monotone model of the T return | designed here |
| T_fuse3, T_fuse5 | median of three (area indicator, half raised cosine, cubic tangent) or five (adding half-Gaussian k = 3 and partial sigmoid) estimators | combination of estimators with opposite biases | adapted from [16] |
| *Boundary rule: P wave* | | | |
| P_tan (_ref, _seg) | tangents at the steepest rise and fall meeting baselines on either side | tangent method by analogy with the T wave | adapted from [26] |
| P_slope2 | both P onset and P end tightened on the derivative curve | symmetric use of the P-end rule | designed here |
| P_hg, P_hg_res, P_tanhg (_seg), P_tanpoly_seg, P_hann, P_tanhann, P_sig | P onset and end from half-Gaussian, cubic, half-raised-cosine or partial-sigmoid fits to the two limbs | as for the T wave | as for the T-wave models |
| P_line | P curve referred to the line between the TP and PR levels | removal of a sloping baseline under the P wave | adapted from the MEANS and Philips programs [9] |
| P_search500 | P search to 500 ms before the QRS; P onset within 120 ms of the P peak | long PR intervals | designed here |
| C_pend_knee | knee rule for a P end at the QRS onset (Section III-C4), with the per-beat median and T_fuse3 | P end at the search limit is not a measurement | designed here |
| C_pend_slopemin | P end at the slope-curve minimum when it lies at the QRS onset | alternative to the knee | designed here |
| C_pon_none, C_pon_knee | P onset at its search start reported as not found, or moved to the knee | mirror of the P-end rule | designed here |
| *Representative beat* | | | |
| A_mean | mean beat instead of the median beat | standard averaging | literature (Philips program) |
| A_rwmed, A_rwmean | robust weighted average initialized at the median or the mean (`robust_weighted_average`) | down-weighting of outlying beats | literature [15] |
| A_best | the recorded beat closest to the median beat, all leads from that beat | a real beat instead of a synthetic one | designed here |
| A_perbeat | every dominant beat delineated alone; each point the median over the beats | the median of estimates is robust to a beat-level failure, unlike the estimate on a median beat | adapted from [16] (median of estimates) |
| *Baseline filter* | | | |
| B_median | two-stage median filter (200 ms, then 600 ms), subtracted | a common nonlinear baseline estimate | literature [20] |
| B_mdmn, B_mdmdmn | 200 ms median then 600 ms moving mean; two-stage median then 200 ms moving mean (`baseline_filter`) | smoother baseline estimates | designed here (OSET filters) |
| B_lp | subtraction of a 0.5 Hz zero-phase low-pass | linear alternative to the high-pass | designed here |
| *Global curve and subspace* | | | |
| C_std8, C_std12, C_stdsig8 | global curves as the SD across the 8 (or 12) leads, of the derivatives (QRS) or of the signal | spread across leads as a wave indicator | designed here |
| C_nsca, C_nsub2, C_nsub3 | second round: each wave's global points re-delineated on its NSCA component, or on the 8 leads back-projected from the first 2 or 3 NSCA components | enhancement of each wave against the rest | adapted from [17] |
| C_pica1–3 | second round on the 8 leads back-projected from the first 1–3 periodic components (`periodic_component_analysis`) | enhancement of the beat-periodic part | adapted from [18] |
| *External delineator and fusion* | | | |
| E_wavedet, E_wd_Kron, E_wavedet_slr8 | OSET wavedet; with a tuned QRS threshold; with its multilead rules over the 8 independent leads | a published, independent delineator | adapted from [12]–[14] |
| E_lsim | OSET LSIM | an independent, model-based delineator | OSET implementation |
| E_fuse_wd, E_fuse3 | per beat, each point the mean of OSET per-beat median and OSET wavedet, or the median of these and OSET LSIM | combination of independent delineators | adapted from [16] |
| hybrid, C_fuse_global | global QRS end and T end (hybrid) or every global point (C_fuse_global) fused; lead points unchanged | fuse only where the delineators disagree most | designed here |
| Bayesian fusion | Section III-E | weights by error covariance against a reference | designed here |

### E. Bayesian fusion

For each global point (P onset, P end, QRS onset, QRS end, T end), method k gives an estimate x_k in ms from its own aligned R peak. On a training set, its error e_k = x_k − reference has bias b_k, and the errors of the methods have covariance S. The fused point is

x̂ = Σ_k w_k (x_k − b_k),  w = S⁻¹1 / (1ᵀS⁻¹1),

the minimum-variance unbiased linear combination (best linear unbiased estimator). With a diagonal S, it is the inverse-variance weighted mean of the bias-corrected estimates. The following choices make the estimate robust. They were designed here.

- *Robust moments.* The bias is the median error. The robust SD is 1.4826 times the median absolute deviation. The covariance is computed on the records whose errors all lie within 3 robust SDs.
- *Covariance or diagonal.* The full covariance is used when there are at least 10 records per entry (60 for three methods), otherwise the diagonal.
- *Non-negative weights.* The weights are constrained to be non-negative: the best subset of methods with non-negative weights is used. Two strongly correlated methods then do not receive extrapolating weights of opposite sign.
- *Outlier gate.* A method more than 40 ms from the median of the corrected estimates is left out for that point.
- *Variance floor.* Every SD is floored at the sampling floor, Ts/√6 = 0.82 ms at 500 Hz (Section IV-C).
- *Scope.* Only the global points are fused. The presence of each wave and every lead point are those of OSET per-beat median. Fusing the lead points was tried and degraded the downstream diagnostic statements.

*Inputs.* The inputs are OSET per-beat median, OSET wavedet and, per wave, a third configuration. The third configuration is the computationally efficient configuration (no fusion, LSIM or NSCA) with the lowest error against the chosen reference on the training set. In the development calibration against 12SL, the third configurations were C_pon_none (P wave), P_hann (QRS) and C_std8 (T wave). Against the cardiologists they were P_hann (P wave), E_wd_Kron (QRS) and A_mean (T wave).

*Training sets.* For 12SL: the 400-record PTB-XL training set. 12SL's global points lie on its own median beat, so they were placed on the pipeline's time axis at the R peak. 12SL's QRS onset is the pipeline's R peak, in the lead where 12SL's R wave is largest, minus 12SL's R-peak time in that lead. For the cardiologists: the LUDB training half, against the across-lead marks. QTDB was not used for training, because its two leads follow another convention. The user selects the reference with `bayes_reference` and may recalibrate on other records (`ecg_delineate_fusion_bayes_fit`).

Table IV gives the development calibration against 12SL. The weights show what the fusion learned. At the QRS onset, OSET per-beat median receives weight 0.07 against 0.64 for P_hann; at the T end it receives 0.06, and C_std8 and OSET wavedet share the rest.

**Table IV. Development calibration of the fusion against 12SL** (400-record PTB-XL training set). Error = method − 12SL (ms). Bias: median; robust SD: 1.4826 × MAD; trimmed SD: classical SD within 3 robust SDs; fused SD: the expected SD of the fused estimate.

| Point | Method | Bias | Robust SD | Trimmed SD | Weight | n | Fused SD |
|---|---|---|---|---|---|---|---|
| P onset | OSET per-beat median | −4.0 | 8.9 | 7.8 | 0.43 | 346 | 7.4 |
| | OSET wavedet | −14.0 | 8.9 | 8.9 | 0.33 | | |
| | C_pon_none | −4.0 | 7.4 | 7.8 | 0.24 | | |
| P end | OSET per-beat median | −6.0 | 5.9 | 5.7 | 0.91 | 346 | 5.6 |
| | OSET wavedet | −6.0 | 8.9 | 7.6 | 0.09 | | |
| | C_pon_none | −6.0 | 5.9 | 5.7 | 0.00 | | |
| QRS onset | OSET per-beat median | −4.0 | 3.0 | 2.7 | 0.07 | 400 | 2.4 |
| | OSET wavedet | −12.0 | 3.0 | 3.2 | 0.30 | | |
| | P_hann | −2.0 | 3.0 | 2.6 | 0.64 | | |
| QRS end | OSET per-beat median | −2.0 | 3.0 | 3.7 | 0.56 | 400 | 3.7 |
| | OSET wavedet | +6.0 | 5.9 | 5.5 | 0.08 | | |
| | P_hann | −2.0 | 3.0 | 3.7 | 0.35 | | |
| T end | OSET per-beat median | −2.0 | 8.9 | 8.6 | 0.06 | 400 | 7.1 |
| | OSET wavedet | −2.0 | 8.9 | 8.5 | 0.40 | | |
| | C_std8 | −4.0 | 8.9 | 7.8 | 0.54 | | |

The calibrations distributed with OSET (sha256 prefixes bd892a91 and 04f7a9ec) were fitted with the OSET implementation. The OSET method documentation reports that the predicted fused SD is 0.4–16 % below the smallest input SD and that the input errors correlate at 0.29–1.00. High correlation between inputs limits what any linear fusion can gain.

### F. External delineators

ecg-kit wavedet is the original MATLAB implementation [14] of [12], [13]. ECGDeli's points are those distributed in PTB-XL+ [5]. NeuroKit2 0.3.0 provides three variants (DWT, CWT, peak). All are scored by the OSET benchmark under the same protocol. None was tuned on the benchmark records.

### G. Other functions evaluated

*ST level.* The ST deviation at J + 80 ms was read as a single sample, or from a line or quadratic fitted on the ST segment. It was referred to the mean of the 10 ms before the QRS onset or to a line fitted on the PR segment, under two baseline filters.

## IV. Evaluation Protocol

### A. Error measures

For every point, the error is the method's time minus the reference time, in ms. The mean (bias) and the standard deviation (SD) are reported separately, because a constant offset and a random scatter have different causes and remedies. They are combined into the root-mean-square error, RMS = (mean² + SD²)^½. Interval errors are computed beat by beat (LUDB, QTDB) or record by record (PTB-XL, one global value per record). Bland–Altman limits of agreement (bias ± 1.96 SD) are given with the scatter plots. For repeated beats per record, the repeated-measures form of Bland and Altman is used [21]. Detection is reported as sensitivity (Se) and positive predictive value (PPV).

### B. Development study

The development study scored every configuration on all records of LUDB and QTDB, and on its validation halves. A detected beat matched an annotated beat when its R peak lay within 60 ms of the annotated QRS (LUDB, QTDB) or 150 ms (MIT-BIH, AAMI EC57). Paired comparisons used a bootstrap over records (4000 resamples) of the change in RMS error. A P wave was found when the estimated P peak lay within 60 ms of a mark. The 60 ms value is a choice of this work, not a published value. For the LUDB across-lead reference, the development scoring pooled the lead T marks of a beat, kept those whose T peak lay within 80 ms of the earliest T peak, and took the latest end among them; the 80 ms grouping is also a choice of this work. The configuration was chosen on the cardiologists' annotations. Agreement with 12SL was reported beside it and not used for the choice.

### C. Sampling floor

A point is a sample index, so even a perfect method differs from the true instant by its rounding to the sampling grid. Taking the rounding error as uniform over one sampling period Ts, its SD is Ts/√12. The reference is quantized independently, so a perfect method differs from the reference with SD Ts/√6 at a point. An interval has error SD Ts/√3. At 500 Hz (LUDB, PTB-XL) the floors are 0.58, 0.82 and 1.15 ms. At 360 Hz they are 0.80, 1.13 and 1.60 ms, and at 250 Hz (QTDB, European ST-T) 1.15, 1.63 and 2.31 ms. They are an order of magnitude below the measured errors (10–40 ms). The practical floor is the disagreement between annotators.

### D. OSET benchmark

The OSET benchmark (protocol version 3) matches each reference beat one to one to a method beat within 150 ms, by an optimal assignment (the most pairs, then the smallest total distance). A missed beat or point counts as a miss and is never excluded. A pair beyond the 150 ms pairing tolerance counts as a miss and a false detection, and stays out of the error statistics. The headline sensitivity of a point is the share of reference points within the CSE tolerance [22]: ±10.2 ms (P onset), ±12.7 ms (P end), ±6.5 ms (QRS onset), ±11.6 ms (QRS end) and ±30.6 ms (T end), as printed in Table III of [12]. Every interval is a 95 % percentile interval of a record bootstrap (4000 resamples, seed 0). Each method is compared with a reference row on the same resampled records (OSET per-beat median on LUDB and QTDB; OSET fusion (12SL), the default, on PTB-XL), as the paired difference in RMS error (ΔRMS = RMS_method − RMS_reference). Patient-clustered intervals are computed as a sensitivity analysis. The intervals are not adjusted for the number of comparisons: each is a 95 % interval for its own difference, so among many comparisons with no true difference about one in twenty is expected to be marked. The databases are never pooled.

### E. Highlighting in the tables

*Development-study tables:* bold marks the best value in a column (or row), within the methods shown. Best means the lowest RMS for mean ± SD and for RMS; the value closest to zero for a bare mean; the highest for detection rate, PPV and correlation. Ties are all bold, and nothing is bold where all values are equal. In tables of paired differences, bold marks a 95 % bootstrap interval entirely below 0, that is, a lower RMS error than the reference.

*OSET benchmark tables:* bold marks an RMS error whose paired 95 % bootstrap CI of ΔRMS against the table's reference row lies entirely below 0. For sensitivities, the CI of the paired difference lies entirely above 0. Nothing else is implied.

## V. Results

### A. Development study

*The numbers in this subsection come from the earlier reference implementation, which is not public. They are validation numbers on records seen during development; tables marked "all records" also include the training halves. They document how the design was reached. Section V-B gives the validation of the OSET implementation.*

#### 1) Per-beat delineation against the median-beat baseline

Table V compares the baseline design D (median beat) with the selected configuration (OSET per-beat median, code C_pend_knee) against the cardiologists.

**Table V. Median-beat baseline (D) and OSET per-beat median against the cardiologists** (development study, all records). Error = method − annotation, mean ± SD (ms); n beats in brackets. LUDB: lead by lead. QTDB annotator agreement: q2c − q1c on the same beats. Bold: lowest RMS of the two methods.

| Point | LUDB, D | LUDB, OSET per-beat median | QTDB, D | QTDB, OSET per-beat median | QTDB, q2c − q1c |
|---|---|---|---|---|---|
| P onset | −0.2 ± 17.3 (16296) | **−0.3 ± 17.1** (16308) | +2.9 ± 28.1 (3032) | **+2.8 ± 26.8** (3100) | – |
| P end | +2.8 ± 17.4 (16296) | **+1.4 ± 16.3** (16308) | −2.7 ± 22.3 (3032) | **−3.1 ± 22.2** (3100) | – |
| QRS onset | +2.7 ± 12.0 (21008) | **+1.9 ± 11.4** (21008) | −0.2 ± 14.8 (3502) | **+0.4 ± 11.3** (3502) | +3.8 ± 14.2 (404) |
| QRS end | −0.4 ± 12.2 (21008) | **+0.2 ± 11.7** (21008) | +8.3 ± 24.4 (3502) | **+7.4 ± 21.7** (3502) | +2.7 ± 16.9 (404) |
| T end | +11.9 ± 28.6 (18096) | **−0.6 ± 26.5** (18168) | −1.5 ± 44.2 (3306) | **−5.8 ± 43.1** (3337) | +5.8 ± 39.8 (402) |
| PR | +3.5 ± 18.9 (16296) | **+3.0 ± 18.7** (16308) | −2.7 ± 27.5 (3032) | **−2.5 ± 26.9** (3100) | – |
| P duration | +3.0 ± 21.1 (16296) | **+1.7 ± 20.2** (16308) | −5.6 ± 29.7 (3032) | **−5.9 ± 27.7** (3100) | – |
| QRS duration | −3.1 ± 17.7 (21008) | **−1.6 ± 16.9** (21008) | +8.4 ± 28.5 (3502) | **+7.0 ± 24.5** (3502) | −1.1 ± 19.5 (404) |
| QT | +9.2 ± 31.2 (18096) | **−2.5 ± 29.3** (18168) | −1.5 ± 45.4 (3306) | **−6.3 ± 44.2** (3337) | +2.0 ± 43.0 (402) |

**Key results.** Against the LUDB lead marks, the per-beat design removed the T-end bias of the median-beat design (+11.9 → −0.6 ms) and lowered every RMS error. On QTDB it lowered the QRS-onset SD from 14.8 to 11.3 ms, below the annotators' own disagreement (SD 14.2 ms). Its QTDB T-end SD (43.1 ms) is of the order of the annotator disagreement (39.8 ms).

Against 12SL on the 500-record PTB-XL validation set, the QT error changed from +16.5 ± 20.8 ms (D) to +4.6 ± 17.6 ms. The P-duration error changed from +1.5 ± 23.7 to −1.3 ± 18.7 ms. The QRS-duration error changed from +0.3 ± 7.0 to +0.8 ± 7.6 ms, and the PR error from +1.8 ± 12.8 to +1.6 ± 13.1 ms. The QRS duration and the PR were slightly worse.

The two changes were also checked on the fixed halves (LUDB and QTDB shuffled with seed 96 before any tuning). On the validation half, the per-beat design lowered the RMS error of the LUDB T end from 29.5 to 26.1 ms and of the QTDB T end from 39.2 to 34.7 ms. It raised the LUDB across-lead QT RMS from 30.6 to 34.4 ms and the LUDB P-onset RMS from 16.2 to 16.5 ms. The across-lead QT of D agreed better because its late QRS onset (+10.6 ms) offset its late T end. Correcting the T end removed this compensation (Section II-B).

#### 2) Method families

Table VI gives the RMS error of representative configurations from each family. The full comparison covered 51 configurations in the first round and more than 70 in all.

**Table VI. RMS error of the method families against the cardiologists** (development study, all records, ms). LUDB lead by lead except "LUDB QT, across". P found: sensitivity on BUT PDB / MIT-BIH P-wave annotations. Bold: the lowest RMS (highest P found) in each column among the rows shown.

| Code | LUDB P on | LUDB P end | LUDB QRS on | LUDB QRS end | LUDB T end | LUDB QT, across | QTDB P on | QTDB QRS on | QTDB QRS end | QTDB T end | P found (%) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D | 17.3 | 17.6 | 12.3 | 12.2 | 31.0 | 29.9 | 28.2 | 14.8 | 25.8 | 44.2 | 87.9 / 93.4 |
| T_bazett | 17.3 | 17.6 | 12.3 | 12.2 | 29.7 | 29.9 | 28.1 | 14.8 | 25.8 | 45.7 | 87.8 / 93.5 |
| T_u150 | 17.3 | 17.6 | 12.3 | 12.2 | 35.2 | 34.7 | 28.2 | 14.8 | 25.8 | 43.7 | 87.8 / 93.4 |
| T_tan | 17.4 | 17.6 | 12.3 | 12.2 | 46.8 | 56.7 | 28.1 | 14.8 | 25.8 | 48.0 | 87.9 / 93.5 |
| T_hg | 17.3 | 17.6 | 12.3 | 12.2 | 37.1 | 36.0 | 28.3 | 14.8 | 25.8 | 49.8 | 88.1 / 93.4 |
| T_tanpoly_seg | 17.3 | 17.6 | 12.3 | 12.2 | 30.1 | 42.6 | 28.1 | 14.8 | 25.8 | 46.2 | 87.2 / 93.5 |
| T_hann | 17.3 | 17.6 | 12.3 | 12.2 | 30.8 | 40.6 | 28.1 | 14.8 | 25.8 | 46.5 | 88.0 / 93.4 |
| T_sig | 17.3 | 17.6 | 12.3 | 12.2 | 32.9 | 48.4 | 28.1 | 14.8 | 25.8 | 48.7 | 87.9 / 93.5 |
| T_fuse3 | 17.3 | 17.6 | 12.3 | 12.2 | 26.9 | 34.4 | 28.1 | 14.8 | 25.8 | 45.0 | 87.9 / 93.4 |
| P_slope2 | 17.6 | 17.7 | 12.3 | 12.2 | 31.0 | 29.9 | 26.3 | 14.8 | 25.8 | 44.2 | 87.8 / 93.4 |
| P_tan | 20.1 | 20.1 | 12.3 | 12.2 | 31.0 | 29.9 | 33.3 | 14.8 | 25.8 | 44.4 | 88.4 / 93.6 |
| P_hg | 21.8 | 22.7 | 12.3 | 12.2 | 31.0 | 29.9 | 36.1 | 14.8 | 25.8 | 44.1 | 84.3 / 91.3 |
| P_hann | 18.2 | 21.1 | 12.3 | 12.2 | 31.0 | 29.9 | 28.9 | 14.8 | 25.8 | 44.3 | 85.0 / 91.4 |
| A_mean | 18.9 | 17.7 | 12.0 | 12.5 | 35.2 | 29.8 | 26.4 | 16.3 | 24.8 | 45.6 | 88.6 / 93.4 |
| A_rwmed | 16.9 | 17.1 | 12.3 | 12.3 | 32.4 | 30.5 | 25.9 | 15.9 | 23.5 | 45.1 | 88.1 / 93.8 |
| A_best | 17.1 | 17.7 | 13.4 | 13.0 | 36.0 | **29.0** | 29.5 | 17.6 | 22.4 | 47.1 | 83.4 / 89.9 |
| A_perbeat | 17.8 | 17.0 | 11.6 | 11.7 | 30.5 | 30.4 | 27.2 | **11.3** | 22.9 | 43.0 | 90.3 / 94.8 |
| B_median | **16.7** | 17.2 | 12.5 | 12.7 | 31.1 | 31.5 | 28.1 | 17.0 | 20.1 | 48.2 | 88.6 / 94.4 |
| B_lp | 17.4 | 17.8 | 12.4 | 12.3 | 34.7 | 34.3 | **23.7** | 14.4 | **16.2** | 43.2 | 89.3 / 93.8 |
| C_std8 | 20.0 | 17.0 | 11.6 | 11.7 | 26.7 | 33.7 | 39.0 | 15.3 | 24.2 | 48.5 | 88.3 / 91.7 |
| C_nsca | 17.1 | 16.4 | 11.5 | 11.6 | 26.5 | 57.8 | 30.9 | 11.9 | 23.8 | 56.0 | – |
| C_pend_knee (OSET per-beat median) | 17.1 | 16.4 | 11.6 | 11.7 | 26.5 | 33.6 | 26.9 | **11.3** | 22.9 | 43.5 | 90.4 / 94.8 |
| E_wavedet (OSET wavedet) | 32.5 | 20.5 | 12.4 | 14.1 | 28.7 | 33.7 | 38.0 | 14.8 | 20.6 | 43.4 | 89.2 / 94.9 |
| E_lsim (OSET LSIM) | 31.1 | 21.4 | 12.3 | 16.5 | 29.2 | 37.7 | 31.2 | 15.0 | 20.6 | 44.4 | 90.4 / 94.4 |
| E_fuse3 | 19.6 | **15.2** | **10.3** | **11.5** | **24.2** | 32.3 | 25.9 | 11.5 | 17.9 | **37.1** | **91.9 / 96.0** |

**Key results by family.**

- *T end.* The median of three estimators (T_fuse3) gave the lowest LUDB lead T-end RMS of any single change (26.9 against 31.0 ms for D). Its lead T end was +0.6 ± 26.9 ms. It raised the LUDB across-lead QT RMS (34.4 against 29.9 ms) and the QTDB T-end RMS (45.0 against 44.2 ms). Five estimators gave the same LUDB result and were worse on QTDB (45.9 ms).
- *Wave models.* A Gaussian has no end, and the multiplier k only chooses where on the tail to stop. The half-Gaussian end moved from −10.2 ms (k = 2) to +20.1 ms (k = 3) and +37.1 ms (k = 4) without lowering the SD (31–32 ms). The half raised cosine, whose support ends where the wave meets its level, had the smallest bias of the models (+2.9 ms; SD 30.7 ms). The partial sigmoid ended the wave early (−11.7 ± 30.7 ms).
- *Tangent methods.* The tangent from the recorded samples ended the T wave 7.6 ms early with SD 46.2 ms: the steepest sample of a noisy beat gives too steep a tangent. Tangents of fitted models lowered the SD to 27.5–30.8 ms but moved the end 9–14 ms before the mark. The baseline changed the bias by up to 12 ms. No baseline gave a tangent end with both a small bias and a small spread.
- *P wave.* Model fits and tangents raised the P-boundary errors (LUDB P onset 18.2–21.8 against 17.3 ms) and lowered P detection. Only the slope tightening and the knee rule improved the P end.
- *Representative beat.* The mean beat, the robust weighted averages and the best beat each improved some columns and degraded others. Delineating every beat and taking the median (A_perbeat) lowered the QTDB QRS-onset RMS from 14.8 to 11.3 ms and raised P detection.
- *Baseline filter.* The two-stage median filter lowered the LUDB P-onset error but raised the QTDB QRS-onset and T-end errors. The low-pass subtraction lowered the QTDB P-onset and QRS-end errors and raised the LUDB T-end error by 3.7 ms. No filter improved all columns, and the 0.5 Hz high-pass was kept.
- *Subspace second rounds.* NSCA raised the LUDB across-lead QT RMS from 33.6 to 57.8 ms and the QTDB T-end RMS from 43.5 to 56.0 ms. PiCA was within 0.6 ms of OSET per-beat median on QTDB with 2 or 3 components, and worse elsewhere. Across LUDB's leads the T-end RMS was 28.1–48.4 against 27.2 ms (validation half), and the SD of every interval against 12SL rose (QT 17.3 → 19.7–40.0 ms). The first delineation round already takes the median over beats, which removes most of the non-periodic noise. A projection onto a few components common to all waves discards part of the cross-lead shape difference from which the global points are measured.
- *SD across leads.* The SD across leads as the global curve (C_std8) matched the RMS curve for the QRS complex and the T end. It degraded the QTDB P onset (39.0 against 26.9 ms).
- *Fusion of delineators.* The per-point median of OSET per-beat median, OSET wavedet and OSET LSIM (E_fuse3) had the lowest RMS in 9 of the 12 columns of the full comparison. OSET LSIM costs 98 min of computation per hour of ECG in the OSET benchmark, so the fusion was redesigned around computationally efficient inputs (Section III-E).

![Fig. 3](figures/dev_representative_beats.png)

**Fig. 3.** Representative beats (LUDB record 2, lead II): the dominant beats (gray), the sample-wise median beat, the robust weighted average [15] and the recorded beat closest to the median, with their P onsets and T ends (triangles) and the cardiologist's marks (dotted). *Figure: development study.*

#### 3) External delineator: the bias of wavedet

On LUDB, OSET wavedet's P onset had an RMS error of 32.5 ms against 17.1 ms for OSET per-beat median. Against 12SL (500-record validation set), its QRS duration was +16.5 ± 9.2 ms and its QT +13.6 ± 21.1 ms. The bias comes from its multilead selection rule, which lets the four computed limb leads confirm a mark. Applying the rule over the 8 independent leads instead of 12 lowered the QT bias against 12SL from +11.6 ± 16.5 to +3.1 ± 14.7 ms (400-record PTB-XL training set). It also raised the LUDB across-lead QRS-end RMS from 13.7 to 16.9 ms, because the cardiologists' across-lead marks favor the wider QRS, so the 12-lead rule was kept. Its lead-by-lead QRS and T points reproduce [12]. Under the convention of [12], its QTDB T end was −5.9 ± 19.1 ms (paper: −1.6 ± 18.1 ms).

#### 4) Finalists

Table VII compares the finalists on the validation halves and against 12SL. The fusions were trained on the LUDB training half or on the 400-record PTB-XL training set, so they are judged on records outside their training sets.

**Table VII. Finalists of the development study.** Against the cardiologists: RMS error (ms) on the validation halves (LUDB lead by lead and across leads, QTDB q1c). P found: BUT PDB / MIT-BIH P-wave annotations, all records. Against 12SL: mean ± SD (ms) on the 500-record and the 1000-record PTB-XL validation sets. Statement pairs: diagnostic statement–source pairs of the downstream interpretation whose rate changed beyond its 95 % interval on the 1000 records, paired with OSET per-beat median. Bold: best per row (Section IV-E).

| Measure | OSET per-beat median | OSET wavedet | hybrid (development only) | OSET fusion (12SL) | OSET fusion (human annotations) |
|---|---|---|---|---|---|
| LUDB P onset | **16.5** | 28.7 | **16.5** | **16.5** | **16.5** |
| LUDB P end | **16.4** | 18.9 | **16.4** | **16.4** | **16.4** |
| LUDB QRS onset | **12.7** | 13.0 | **12.7** | **12.7** | **12.7** |
| LUDB QRS end | 11.9 | 14.9 | 11.9 | **11.8** | 11.9 |
| LUDB T end | 24.5 | 27.4 | 24.5 | **24.4** | 24.5 |
| LUDB QRS onset, across leads | 15.3 | 12.1 | 15.3 | 18.6 | **11.0** |
| LUDB QRS end, across leads | 16.7 | 13.9 | 15.0 | 15.5 | **10.9** |
| LUDB T end, across leads | 27.2 | 30.1 | 27.2 | 25.4 | **24.8** |
| QTDB P onset | **17.4** | 38.0 | **17.4** | 20.1 | 18.7 |
| QTDB QRS onset | **10.7** | 15.6 | **10.7** | 13.5 | 12.2 |
| QTDB QRS end | 14.7 | 15.1 | **14.0** | 15.1 | 17.2 |
| QTDB T end | 34.5 | 38.6 | 33.2 | **32.3** | 34.4 |
| P found (%) | 90.4 / 94.8 | 89.5 / 94.9 | 90.2 / 94.8 | 90.6 / **95.0** | **91.0** / 94.9 |
| 12SL PR (500) | +1.7 ± 13.8 | +2.6 ± 14.4 | +1.7 ± 13.8 | **+0.1 ± 13.3** | +1.9 ± 13.8 |
| 12SL P duration (500) | −1.1 ± 19.2 | +7.4 ± 19.7 | −1.1 ± 19.2 | **+0.5 ± 18.8** | +22.0 ± 19.2 |
| 12SL QRS duration (500) | +0.8 ± 7.6 | +16.5 ± 9.2 | +4.8 ± 7.3 | **+0.0 ± 7.1** | +22.6 ± 8.8 |
| 12SL QT (500) | +3.0 ± 17.3 | +13.6 ± 21.1 | +4.9 ± 17.6 | **+2.4 ± 14.7** | +20.6 ± 18.8 |
| 12SL PR (1000) | +1.2 ± 12.3 | +2.8 ± 13.2 | +1.2 ± 12.3 | **−0.2 ± 11.7** | +1.9 ± 12.2 |
| 12SL QRS duration (1000) | +1.4 ± 10.3 | +16.9 ± 9.3 | +5.3 ± 9.5 | **+0.5 ± 8.7** | +23.4 ± 9.4 |
| 12SL QT (1000) | +1.6 ± 19.1 | +11.1 ± 24.0 | +2.6 ± 19.8 | **+1.0 ± 17.9** | +18.9 ± 18.2 |
| Statement pairs changed (1000) | reference | 33 worse, 6 better (of 167) | 0 worse, 0 better (of 65) | 0 worse, 3 better (of 87) | 7 worse, 2 better (of 120) |
| Time per record, median (s) | 0.19 | **0.15** | 0.23 | 0.81 | 0.69 |

R-peak detection is shared by all five methods. On the MIT-BIH arrhythmia database (44 records), QRS detection reached Se 99.60 % and PPV 99.11 %, with an R-peak error of +0.3 ± 11.1 ms (98 022 beats). On the noise stress test, Se / PPV were 99.7 / 94.0 % at 12 dB, 98.8 / 78.2 % at 6 dB and 91.1 / 60.2 % at 0 dB SNR. P waves were found at Se 90.4 % (PPV 85.6 %) on BUT PDB and 94.8 % (PPV 91.9 %) on the MIT-BIH P-wave annotations.

**Table VIII. Paired change in RMS error against OSET per-beat median** (development study; median and 95 % bootstrap interval over records, 4000 resamples, ms). PTB-XL: the 500-record validation set against 12SL. QTDB (q1c) and LUDB: against the annotators. The 12SL fusion never saw QTDB or LUDB; the human-annotation fusion never saw QTDB or PTB-XL. Bold: interval entirely below 0. Bounds are rounded: a bold interval whose upper bound is printed 0.0 lies below 0 before rounding.

| Data | Interval | OSET per-beat median (RMS) | OSET wavedet | hybrid (development only) | OSET fusion (12SL) | OSET fusion (human annotations) |
|---|---|---|---|---|---|---|
| PTB-XL vs 12SL | PR | 13.9 | +0.7 [−1.7, +3.0] | 0.0 [0.0, +0.0] | **−0.6 [−1.1, −0.1]** | −0.2 [−1.8, +1.3] |
| | P duration | 19.3 | +1.9 [−0.5, +3.9] | +0.0 [+0.0, +0.0] | **−0.4 [−0.9, 0.0]** | +9.9 [+8.2, +11.7] |
| | QRS duration | 7.7 | +11.3 [+10.0, +12.4] | +1.1 [+0.1, +1.8] | **−0.6 [−1.2, −0.2]** | +16.6 [+15.3, +17.8] |
| | QT | 17.6 | +7.5 [+2.6, +13.1] | +0.5 [−2.5, +4.4] | **−2.7 [−4.0, −1.5]** | +10.2 [+7.6, +14.0] |
| QTDB vs q1c | PR | 24.0 | +11.3 [+2.3, +21.1] | +0.0 [+0.0, +0.0] | **−1.1 [−1.7, −0.6]** | +3.6 [−0.8, +10.2] |
| | P duration | 23.3 | +5.7 [−2.4, +14.1] | +0.0 [+0.0, +0.0] | **−1.0 [−1.9, −0.3]** | +3.2 [−0.5, +6.5] |
| | QRS duration | 16.1 | +1.7 [−1.1, +4.8] | **−3.9 [−9.5, −0.3]** | −1.1 [−2.5, +0.5] | +3.9 [+0.2, +7.0] |
| | QT | 39.5 | −2.6 [−14.2, +9.3] | −5.1 [−11.3, +0.9] | −1.5 [−5.3, +1.6] | −1.5 [−5.5, +2.0] |
| LUDB vs cardiologists | PR | 11.7 | +2.4 [−0.8, +7.6] | +0.0 [+0.0, +0.0] | **−1.2 [−2.0, −0.5]** | −0.4 [−1.8, +1.7] |
| | P duration | 30.4 | **−5.5 [−7.9, −2.7]** | +0.0 [+0.0, +0.0] | **−1.4 [−1.8, −1.0]** | **−15.6 [−17.2, −14.1]** |
| | QRS duration | 26.0 | **−7.0 [−8.5, −5.7]** | **−1.8 [−2.1, −1.4]** | +3.3 [+2.5, +4.2] | **−12.3 [−14.0, −10.7]** |
| | QT | 28.6 | −3.3 [−9.4, +1.5] | −0.2 [−1.0, +0.7] | +1.3 [+0.1, +2.5] | **−6.8 [−9.2, −4.5]** |

**Key results of the development study.**

- OSET fusion (12SL) was the only finalist with a lower RMS error than OSET per-beat median against 12SL on records outside its training set. It lowered the QT RMS from 17.6 to 14.9 ms (−2.7 [−4.0, −1.5]), and the SD fell as well as the bias. On the cardiologists' records it never saw, it lowered the PR and P-duration errors (QTDB and LUDB). It raised the LUDB QRS-duration (+3.3 ms) and QT (+1.3 ms) errors, and moved the across-lead QRS onset later, toward 12SL's convention (LUDB 15.3 → 18.6 ms).
- OSET fusion (human annotations) gave the lowest across-lead errors on LUDB (QRS onset 11.0, QRS end 10.9, T end 24.8 ms; validation half). It moved every interval away from 12SL (QT +20.6 ± 18.8 ms). On QTDB, which it never saw, it did not improve on OSET per-beat median.
- OSET wavedet degraded 33 and improved 6 downstream statement pairs against OSET per-beat median. OSET fusion (12SL) degraded none and improved 3.
- OSET per-beat median was selected as the published per-beat method and OSET fusion (12SL) as the default of the published pipeline.

![Fig. 4](figures/fig_dev_finalists.png)

**Fig. 4.** RMS error of the development-study finalists. Panels: LUDB lead by lead and across leads (validation half), QTDB (validation half), and intervals against 12SL on the 500-record PTB-XL validation set. Dotted line: sampling floor (Section IV-C). Black bar: RMS disagreement between the two QTDB annotators on the T end (40 ms). *Figure: redrawn for this report from the development-study tables; the drawing script is in the figures folder.*

#### 5) ST level

On the European ST-T database (368 episode peaks), the ST deviation after the 0.5 Hz high-pass agreed with the cardiologists at +13 ± 74 µV (trimmed SD of the central 90 %: 49 µV; r = 0.958), read as a line fitted on the ST segment against the mean before the QRS onset. The two-stage median filter gave −3 ± 120 µV (trimmed SD 82 µV; r = 0.893) when read at J + 80 ms. The high-pass filter was kept.

### B. Validation in the OSET benchmark

*The numbers in this subsection come from the OSET benchmark run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24). LUDB and QTDB numbers are on validation records seen during development. PTB-XL numbers are on fold 9, a validation set not used for any training, with no patient in common with any record list used in development. The external methods were not tuned on any of these records; the OSET methods were, which favors OSET on every number here. On QTDB the fusions are the calibrations distributed with OSET, fitted on 12-lead records at 500 Hz and applied out of sample to two-lead records at 250 Hz.*

#### 1) LUDB, across leads

**Table IX. LUDB, across leads (G against X)**, validation half (100 records, 907 beats). Mean ± SD of the error over beats, with the RMS error in brackets (ms). Bold RMS: paired 95 % CI of ΔRMS against OSET per-beat median entirely below 0.

| Method | QRS onset | QRS end | T end | P onset | P end | QRS duration | QT interval |
|---|---|---|---|---|---|---|---|
| OSET per-beat median (reference row) | +9.4 ± 11.2 (14.7) | −13.3 ± 10.2 (16.8) | −17.0 ± 25.9 (31.0) | +18.2 ± 17.4 (25.2) | −13.7 ± 14.5 (19.9) | −22.7 ± 16.7 (28.2) | −26.2 ± 28.0 (38.3) |
| OSET average beat | +11.6 ± 11.2 (16.1) | −13.7 ± 10.4 (17.2) | −16.7 ± 25.1 (30.2) | +17.5 ± 17.1 (**24.4**) | −13.3 ± 14.1 (**19.4**) | −25.4 ± 17.4 (30.8) | −28.0 ± 27.3 (39.1) |
| OSET wavedet | +6.4 ± 9.7 (**11.7**) | −8.8 ± 10.9 (**14.0**) | −15.3 ± 30.0 (33.7) | +8.3 ± 18.3 (**20.1**) | −16.1 ± 14.9 (22.0) | −15.2 ± 16.1 (**22.1**) | −21.0 ± 28.8 (**35.6**) |
| OSET LSIM | +11.1 ± 10.2 (15.1) | −11.0 ± 11.8 (16.1) | −22.4 ± 26.9 (35.0) | +15.9 ± 18.8 (24.6) | −16.6 ± 10.9 (19.8) | −22.2 ± 17.3 (28.1) | −32.8 ± 28.1 (43.2) |
| OSET fusion (12SL) | +14.8 ± 10.8 (18.3) | −11.7 ± 10.3 (**15.6**) | −15.0 ± 25.9 (29.9) | +22.1 ± 17.4 (28.1) | −7.8 ± 14.6 (**16.5**) | −26.5 ± 16.8 (31.4) | −29.5 ± 27.5 (40.4) |
| OSET fusion (Uni-G) | +13.7 ± 10.5 (17.3) | −10.8 ± 10.4 (**15.0**) | −15.2 ± 25.9 (30.1) | +22.9 ± 17.2 (28.6) | −4.4 ± 14.2 (**14.9**) | −24.5 ± 16.6 (29.6) | −28.6 ± 27.4 (39.6) |
| ecg-kit wavedet | +5.9 ± 10.1 (**11.7**) | −8.3 ± 11.4 (**14.2**) | −14.3 ± 31.6 (34.7) | +5.5 ± 20.0 (**20.7**) | −17.8 ± 16.5 (24.3) | −14.2 ± 16.8 (**22.0**) | −19.4 ± 31.1 (36.7) |
| NeuroKit2 DWT | −45.5 ± 38.3 (59.5) | −14.4 ± 14.7 (20.6) | −45.1 ± 31.8 (55.2) | +18.9 ± 21.0 (28.3) | −18.5 ± 20.0 (27.3) | +31.0 ± 41.9 (52.1) | −0.6 ± 50.7 (50.7) |
| NeuroKit2 CWT | +2.2 ± 18.4 (18.6) | −31.1 ± 14.9 (34.5) | −21.7 ± 34.2 (40.6) | −6.5 ± 35.6 (36.2) | −38.0 ± 28.7 (47.7) | −32.9 ± 23.9 (40.7) | −22.1 ± 38.4 (44.3) |

Without calibration to the annotations, every OSET method and ecg-kit wavedet reports a later QRS onset, an earlier QRS end and an earlier T end than the 12-lead extremes. The resulting QRS duration is 14–27 ms short and the QT 19–33 ms short. The two wavedet implementations have the lowest RMS for the QRS boundaries and the P onset. Fusions calibrated to 12SL or Uni-G move the global points toward those programs' conventions and away from the annotators'. Their QT RMS (39.6–40.4 ms) is higher than that of OSET per-beat median.

**Table X. LUDB, across leads, with 5-fold cross-fitting** (200 records, 1832 beats). Top: mean ± SD (RMS), ms. Bottom: paired ΔRMS against OSET per-beat median on the same records, with 95 % bootstrap CI (ms). Bold as in Table IX.

| Method | QRS onset | QRS end | T end | P onset | P end | QRS duration | QT interval |
|---|---|---|---|---|---|---|---|
| OSET per-beat median (reference row) | +9.0 ± 12.0 (15.0) | −12.9 ± 10.2 (16.5) | −16.2 ± 24.4 (29.4) | +16.9 ± 17.6 (24.4) | −13.1 ± 13.6 (18.8) | −22.0 ± 17.0 (27.8) | −25.1 ± 26.5 (36.4) |
| OSET wavedet | +6.4 ± 9.2 (**11.2**) | −8.7 ± 10.7 (**13.8**) | −15.1 ± 29.6 (33.2) | +6.9 ± 20.2 (**21.3**) | −15.5 ± 13.7 (20.7) | −15.0 ± 15.5 (**21.6**) | −20.9 ± 29.7 (36.3) |
| OSET fusion (12SL) | +14.3 ± 11.9 (18.6) | −11.4 ± 10.3 (**15.4**) | −14.4 ± 25.4 (29.2) | +21.0 ± 17.0 (27.0) | −7.3 ± 13.5 (**15.3**) | −25.8 ± 17.3 (31.1) | −28.5 ± 26.9 (39.1) |
| OSET fusion (human annotations, cross-fitted) | +0.6 ± 9.4 (**9.4**) | −2.7 ± 10.6 (**11.0**) | −10.3 ± 25.6 (**27.6**) | +4.9 ± 17.4 (**18.1**) | −2.7 ± 13.1 (**13.3**) | −3.3 ± 15.8 (**16.2**) | −10.8 ± 27.6 (**29.7**) |
| ecg-kit wavedet | +5.9 ± 10.5 (**12.0**) | −8.3 ± 11.2 (**14.0**) | −13.6 ± 30.3 (33.2) | +4.7 ± 20.5 (**21.0**) | −17.4 ± 15.7 (23.4) | −14.2 ± 16.6 (**21.9**) | −19.0 ± 31.3 (36.6) |
| *ΔRMS:* OSET wavedet | **−3.8 [−6.0, −2.2]** | **−2.7 [−3.1, −2.3]** | +3.3 [+0.9, +5.8] | **−3.5 [−5.8, −0.1]** | +1.7 [−0.3, +3.9] | **−6.1 [−7.4, −4.9]** | −0.1 [−2.0, +1.8] |
| *ΔRMS:* OSET fusion (12SL) | +3.6 [+2.9, +4.4] | **−1.1 [−1.3, −1.0]** | −0.3 [−1.3, +0.6] | +2.7 [+1.9, +3.2] | **−3.5 [−3.9, −3.1]** | +3.3 [+2.5, +4.1] | +2.7 [+1.7, +3.7] |
| *ΔRMS:* OSET fusion (human annotations, cross-fitted) | **−5.6 [−7.5, −4.1]** | **−5.5 [−6.1, −5.0]** | **−2.2 [−3.3, −1.0]** | **−6.5 [−7.1, −5.9]** | **−5.5 [−6.8, −4.4]** | **−11.6 [−12.9, −10.3]** | **−7.5 [−8.9, −6.1]** |
| *ΔRMS:* ecg-kit wavedet | **−3.0 [−4.9, −1.4]** | **−2.5 [−3.0, −2.0]** | +3.4 [+1.6, +5.2] | **−3.5 [−5.6, −1.2]** | +3.9 [+1.6, +6.5] | **−5.8 [−7.1, −4.6]** | +0.3 [−1.4, +2.1] |

**Key results (LUDB, across leads).** OSET fusion (human annotations, cross-fitted) lowered the RMS error at every point and interval against OSET per-beat median. The QT RMS fell from 36.4 to 29.7 ms and the QRS-duration RMS from 27.8 to 16.2 ms. Most of the gain is in the bias: the mean QT error moved from −25.1 to −10.8 ms and the mean QRS-onset error from +9.0 to +0.6 ms. The SD over beats was lower at the QRS onset by 2.5 ms (95 % CI 0.5 to 5.4 ms) and higher at the QRS end by 0.4 ms (95 % CI 0.1 to 0.7 ms); no SD difference was detected at the other points. The fusion is therefore mainly a learned correction of convention. Bias-corrected single methods (each minus its per-point bias estimated on the other folds) are the fair contrast for this gain, and the OSET benchmark reports them in its forest plot (Fig. 5).

![Fig. 5](figures/oset_forest_human.png)

**Fig. 5.** Error of each method against the LUDB annotations, per point (G against X). LUDB validation half (100 records, 907 beats); † the 200 cross-fitted records. Dot: mean error (filled, OSET; hollow, external; half-filled, OSET per-beat median on the cross-fitted records). Thick bar: ±1 SD. Caps: 95 % CI of the mean. Hollow marker on a dashed bar: a bias-corrected single method (the method minus its per-point bias estimated on the other folds). Gray band: 0 ± the SD of q2c − q1c on QTDB (none for the P wave). *Figure: OSET benchmark `benchmarks/ecg-fiducial-points`, run 20261224T162447Z_93b9d5c, reproduced with credit.*

![Fig. 6](figures/oset_agreement_ludb_qt.png)

**Fig. 6.** QT interval on LUDB, across leads: scatter against the annotations (top) and Bland–Altman plots (bottom), one dot per record (record medians), for OSET fusion (human annotations, cross-fitted) (199 scored records), ecg-kit wavedet and OSET wavedet. The lines are the bias and 95 % limits of agreement of the scored records. The QT limits of agreement are 108–122 ms wide for the three methods. Repeated-measures 95 % limits of agreement over beats [21]: OSET fusion (human annotations, cross-fitted) −67.6 to +43.9 ms; ecg-kit wavedet −80.6 to +41.7 ms; OSET wavedet −77.5 to +35.6 ms. *Figure: OSET benchmark, run 20261224T162447Z_93b9d5c, reproduced with credit.*

#### 2) LUDB, lead by lead

**Table XI. LUDB, lead by lead (L against L)**, validation half (100 records). Mean ± SD (RMS), ms. No method differs from OSET per-beat median with a CI of ΔRMS entirely below 0. OSET fusion (12SL) fuses only the global points, so its lead points equal those of OSET per-beat median except where a global bound moves a lead point.

| Method | QRS onset | QRS end | T end | P onset | P end | QRS duration | QT interval |
|---|---|---|---|---|---|---|---|
| OSET per-beat median (reference row) | +1.5 ± 12.7 (12.8) | +0.2 ± 11.6 (11.6) | −0.5 ± 22.0 (22.0) | +0.4 ± 16.2 (16.2) | +1.0 ± 16.5 (16.5) | −1.2 ± 17.9 (17.9) | −2.1 ± 25.9 (26.0) |
| OSET average beat | +2.5 ± 12.9 (13.1) | −0.3 ± 11.7 (11.7) | +0.6 ± 21.6 (21.6) | +0.2 ± 16.0 (16.0) | +1.6 ± 16.6 (16.7) | −2.9 ± 18.3 (18.5) | −1.8 ± 25.4 (25.4) |
| OSET wavedet | +4.2 ± 12.1 (12.9) | −4.1 ± 14.1 (14.7) | +2.9 ± 23.6 (23.7) | −12.8 ± 23.8 (27.1) | −6.1 ± 17.7 (18.7) | −8.3 ± 19.6 (21.3) | −1.3 ± 27.1 (27.2) |
| OSET LSIM | −0.4 ± 12.9 (12.9) | +5.4 ± 16.1 (16.9) | +7.3 ± 24.3 (25.3) | −5.8 ± 26.4 (27.0) | +3.7 ± 21.7 (22.0) | +5.7 ± 21.5 (22.3) | +7.6 ± 28.0 (29.0) |
| OSET fusion (12SL) | +1.4 ± 12.7 (12.8) | +0.2 ± 11.5 (11.6) | −0.6 ± 22.0 (22.0) | as OSET per-beat median | as OSET per-beat median | as OSET per-beat median | as OSET per-beat median |
| ecg-kit wavedet | +3.6 ± 14.9 (15.3) | −3.8 ± 15.5 (16.0) | +4.0 ± 28.8 (29.1) | −15.0 ± 30.0 (33.6) | −6.8 ± 20.8 (21.9) | −7.5 ± 22.1 (23.4) | +0.1 ± 32.4 (32.4) |

**Key result (lead by lead).** Against the same-lead marks, OSET per-beat median and OSET average beat have mean errors within 3 ms at every point and the lowest or tied-lowest RMS. Their T-end SD (21.6–22.0 ms) is below that of the wavedet implementations (23.6–28.8 ms). The wavedet implementations place the lead P onset 12.8–15.0 ms early.

#### 3) QTDB

**Table XII. QTDB (G against q1c's one mark per beat)**, validation half (53 records, about 1760 beats). Mean ± SD (RMS), ms. No method differs from OSET per-beat median with a CI of ΔRMS entirely below 0. Last row: SD of q2c − q1c (7 records, 271 pairs). The fusions are the distributed 12-lead, 500 Hz calibrations applied out of sample to these two-lead, 250 Hz records.

| Method | QRS onset | QRS end | T end | P onset | P end | QRS duration | QT interval |
|---|---|---|---|---|---|---|---|
| OSET per-beat median (reference row) | +1.7 ± 10.2 (10.3) | +4.1 ± 14.1 (14.7) | −7.8 ± 31.4 (32.4) | +7.2 ± 14.7 (16.4) | −0.9 ± 17.3 (17.4) | +2.4 ± 17.3 (17.5) | −9.7 ± 32.5 (34.0) |
| OSET average beat | +2.2 ± 10.2 (10.4) | +4.7 ± 15.2 (16.0) | −6.1 ± 32.4 (33.0) | +7.3 ± 14.8 (16.5) | −1.8 ± 15.5 (15.6) | +2.5 ± 18.4 (18.6) | −8.4 ± 33.8 (34.8) |
| OSET wavedet | +8.2 ± 14.1 (16.3) | −0.1 ± 14.9 (14.9) | −0.7 ± 35.1 (35.1) | −2.2 ± 32.6 (32.7) | −3.5 ± 16.6 (17.0) | −8.3 ± 20.6 (22.3) | −9.1 ± 37.4 (38.4) |
| OSET LSIM | +3.2 ± 11.5 (11.9) | +5.4 ± 13.8 (14.8) | +1.6 ± 33.9 (33.9) | +4.7 ± 23.9 (24.4) | +1.8 ± 19.4 (19.5) | +2.2 ± 17.0 (17.1) | −1.3 ± 36.0 (36.0) |
| OSET fusion (12SL) | +8.4 ± 10.1 (13.1) | +4.9 ± 14.3 (15.2) | −5.4 ± 29.0 (29.5) | +13.2 ± 15.1 (20.0) | +4.5 ± 17.3 (17.9) | −3.4 ± 17.8 (18.1) | −14.0 ± 30.4 (33.4) |
| OSET fusion (Uni-G) | +7.7 ± 10.2 (12.8) | +4.4 ± 14.0 (14.7) | −5.3 ± 29.0 (29.5) | +13.8 ± 15.2 (20.5) | +8.2 ± 16.9 (18.8) | −3.4 ± 17.5 (17.8) | −13.2 ± 30.7 (33.4) |
| OSET fusion (human annotations) | −1.3 ± 12.9 (13.0) | +10.5 ± 13.9 (17.5) | −3.0 ± 31.2 (31.3) | −3.5 ± 16.5 (16.8) | +7.0 ± 16.1 (17.6) | +11.8 ± 18.6 (22.0) | −1.8 ± 33.5 (33.6) |
| ecg-kit wavedet | +7.0 ± 17.4 (18.7) | −0.1 ± 15.9 (15.9) | −4.1 ± 35.7 (35.9) | −4.1 ± 37.2 (37.4) | −5.8 ± 21.4 (22.1) | −7.1 ± 23.5 (24.6) | −10.9 ± 38.7 (40.2) |
| NeuroKit2 DWT | −70.0 ± 40.0 (80.6) | +6.8 ± 24.8 (25.7) | −22.7 ± 38.2 (44.4) | +9.0 ± 25.3 (26.9) | −10.4 ± 26.6 (28.6) | +72.9 ± 41.5 (83.9) | +45.0 ± 59.3 (74.4) |
| *SD of q2c − q1c* | 14.5 | 18.6 | 31.7 | – | – | 21.0 | 38.4 |

**Key result (QTDB).** OSET per-beat median has the lowest RMS at the QRS onset (10.3 ms) and the P onset (16.4 ms). The fusions calibrated to 12SL and Uni-G have the lowest T-end and QT RMS (29.5 and 33.4 ms), but their paired differences from OSET per-beat median include 0 (OSET fusion (12SL): T end −2.7 ms [−6.5, +0.4], QT −0.3 ms [−3.7, +2.5]). They raised the QRS-onset RMS by 2.5–2.8 ms and the P-onset RMS by 3.5–4.0 ms. OSET fusion (human annotations), calibrated on LUDB, moved the mean QT error from −9.7 to −1.8 ms without a detected change in QT RMS (−0.4 ms [−4.4, +3.7]); it raised the RMS of the QRS onset by 2.6 ms (95 % CI 0.2 to 5.1 ms), the QRS end by 2.8 ms (95 % CI 1.4 to 4.1 ms) and the QRS duration by 4.6 ms (95 % CI 2.6 to 6.4 ms). Out of sample on two-lead records, no fusion improved on OSET per-beat median. Every method's T-end and QT SD is of the order of the annotators' disagreement (31.7 and 38.4 ms).

#### 4) PTB-XL against 12SL

**Table XIII. PTB-XL fold 9 against GE 12SL (G against 12SL G)**, 1420 validation records (1318 patients), not used for training. Top: mean ± SD over records (RMS; n records scored), ms. Bottom: paired ΔRMS = RMS of the method − RMS of OSET fusion (12SL), the default and the reference row of the OSET benchmark on PTB-XL, with 95 % bootstrap CI (ms) and the paired n, the records both methods report. Bold as in Table IX; no method has a ΔRMS interval entirely below 0.

| Method | QRS duration | QT interval | PR interval | P duration |
|---|---|---|---|---|
| OSET fusion (12SL) (reference row) | +0.0 ± 7.8 (7.8; 1420) | +1.3 ± 15.4 (15.5; 1413) | 0.0 ± 11.8 (11.8; 1277) | −0.8 ± 16.3 (16.3; 1274) |
| OSET per-beat median | +1.0 ± 8.9 (9.0; 1420) | +2.3 ± 17.1 (17.3; 1413) | +1.4 ± 12.1 (12.2; 1277) | −2.6 ± 16.5 (16.7; 1274) |
| OSET average beat | +0.5 ± 7.7 (7.7; 1420) | +1.8 ± 18.1 (18.2; 1411) | +2.2 ± 11.2 (11.4; 1268) | −1.6 ± 16.7 (16.8; 1265) |
| OSET wavedet | +16.1 ± 9.5 (18.7; 1420) | +11.6 ± 20.9 (23.9; 1408) | +2.9 ± 12.8 (13.1; 1280) | +6.0 ± 17.2 (18.2; 1275) |
| OSET LSIM | +1.8 ± 9.9 (10.1; 1420) | −5.5 ± 18.1 (18.9; 1414) | +4.7 ± 17.5 (18.1; 1290) | +2.1 ± 20.1 (20.2; 1285) |
| OSET fusion (12SL, refit) | −1.4 ± 7.6 (7.8; 1420) | +0.0 ± 15.4 (15.4; 1413) | +1.3 ± 11.7 (11.8; 1277) | −0.7 ± 16.2 (16.3; 1274) |
| OSET fusion (Uni-G) | +2.6 ± 7.5 (8.0; 1420) | +1.9 ± 15.4 (15.5; 1413) | −1.6 ± 11.8 (11.9; 1277) | +2.1 ± 16.3 (16.5; 1274) |
| OSET fusion (human annotations) | +22.1 ± 9.0 (23.9; 1420) | +18.3 ± 16.7 (24.8; 1412) | +2.7 ± 11.5 (11.8; 1277) | +21.1 ± 16.0 (26.5; 1273) |
| ecg-kit wavedet | +17.1 ± 9.3 (19.5; 1419) | +12.2 ± 20.8 (24.1; 1407) | +4.3 ± 10.2 (11.1; 1050) | +6.7 ± 14.9 (16.3; 1046) |
| ECGDeli | +28.0 ± 15.6 (32.1; 1420) | +25.8 ± 42.1 (49.4; 1394) | +3.3 ± 13.9 (14.3; 1297) | +29.2 ± 16.6 (33.6; 1278) |
| NeuroKit2 DWT | +67.5 ± 34.1 (75.6; 1404) | +35.5 ± 47.0 (58.9; 1406) | −69.7 ± 32.2 (76.8; 1281) | −9.9 ± 18.7 (21.2; 1292) |
| NeuroKit2 CWT | −7.8 ± 24.1 (25.4; 1420) | +8.4 ± 27.3 (28.5; 1402) | +25.1 ± 37.7 (45.3; 826) | +6.9 ± 39.1 (39.7; 1273) |
| *ΔRMS:* OSET per-beat median | +1.2 [+0.4, +2.5]; 1420 | +1.8 [+1.1, +2.6]; 1413 | +0.4 [+0.1, +0.7]; 1277 | +0.5 [+0.2, +0.7]; 1274 |
| *ΔRMS:* OSET average beat | 0.0 [−0.2, +0.2]; 1420 | +2.7 [+1.7, +3.7]; 1411 | +0.1 [−1.7, +1.5]; 1267 | +1.0 [−0.3, +2.3]; 1264 |
| *ΔRMS:* OSET wavedet | +10.9 [+10.0, +11.8]; 1420 | +9.0 [+6.9, +11.2]; 1408 | +1.6 [−0.4, +3.2]; 1272 | +2.2 [+0.9, +3.4]; 1269 |
| *ΔRMS:* OSET LSIM | +2.3 [+1.2, +3.5]; 1420 | +3.3 [+1.7, +4.8]; 1413 | +5.9 [+3.4, +8.3]; 1275 | +3.7 [+1.8, +5.4]; 1272 |
| *ΔRMS:* OSET fusion (12SL, refit) | 0.0 [−0.2, +0.2]; 1420 | −0.1 [−0.2, +0.0]; 1413 | 0.0 [−0.1, +0.1]; 1277 | 0.0 [−0.1, +0.1]; 1274 |
| *ΔRMS:* OSET fusion (Uni-G) | +0.2 [0.0, +0.4]; 1420 | +0.1 [−0.1, +0.2]; 1413 | +0.1 [0.0, +0.3]; 1277 | +0.2 [0.0, +0.4]; 1274 |
| *ΔRMS:* OSET fusion (human annotations) | +16.1 [+15.2, +17.0]; 1420 | +9.9 [+8.8, +11.0]; 1412 | 0.0 [−1.7, +1.1]; 1277 | +10.7 [+9.4, +11.9]; 1273 |
| *ΔRMS:* ecg-kit wavedet | +11.7 [+10.7, +12.7]; 1419 | +9.3 [+7.0, +11.6]; 1402 | +1.8 [+0.9, +2.7]; 1040 | +2.7 [+1.8, +3.6]; 1038 |

The record counts differ between methods where a method does not report a point, and each ΔRMS is computed on the records both methods report: for example, 1407 records scored for the QT of ecg-kit wavedet and 1402 paired with OSET fusion (12SL); 1050 and 1040 for its PR interval.

**Key results (PTB-XL).** No method had a lower RMS error than OSET fusion (12SL), the default, with a paired interval entirely below 0. Against it, OSET per-beat median had a higher RMS error on all four intervals: on the QT by 1.8 ms (95 % CI 1.1 to 2.6 ms; 1413 paired records; 17.3 against 15.5 ms) and on the QRS duration by 1.2 ms (95 % CI 0.4 to 2.5 ms; 1420 paired records; 9.0 against 7.8 ms). Refitting the fusion on 15 409 records (folds 1–8) instead of 400 did not change its error (QT ΔRMS −0.1 ms [−0.2, +0.0]). Against Uni-G, with the fusion calibrated to Uni-G as the reference row, OSET per-beat median had a QT RMS error higher by 2.3 ms (95 % CI 1.5 to 3.3 ms; 1414 paired records), and OSET fusion (12SL) did not differ (ΔRMS 0.0 ms, 95 % CI −0.2 to +0.1 ms; 1415 paired records); the mean QT errors against Uni-G were +1.0 ms for the default fusion and +1.6 ms for the fusion calibrated to Uni-G (1415 records). The two wavedet implementations report the QRS duration 16–17 ms longer and the QT 12 ms longer than 12SL. On the PR interval ecg-kit wavedet has a lower RMS error (11.1 ms over 1050 records) than OSET fusion (12SL) (11.8 ms over 1277 records); on the 1040 records both report, its RMS error is higher by 1.8 ms (95 % CI 0.9 to 2.7 ms). OSET fusion (human annotations) disagrees with 12SL by +18.3 ± 16.7 ms on the QT, the size of the convention difference seen in Table IX.

![Fig. 7](figures/oset_forest_12sl.png)

**Fig. 7.** Error of each method against GE 12SL, per interval, PTB-XL fold 9 (1420 validation records). Symbols as in Fig. 5. Gray band: Uni-G − 12SL on the same records, mean ± SD. Clipped at the edge, with their values written there: NeuroKit2 DWT (PR interval, QRS duration). *Figure: OSET benchmark, run 20261224T162447Z_93b9d5c, reproduced with credit.*

![Fig. 8](figures/oset_agreement_ptbxl_qt.png)

**Fig. 8.** QT interval on PTB-XL fold 9 against GE 12SL: scatter (top) and Bland–Altman plots (bottom), one dot per record, for OSET fusion (12SL), ecg-kit wavedet and OSET per-beat median. Bias and 95 % limits of agreement of the scored records (mean ± 1.96 SD over records): OSET fusion (12SL) +1.3 ms, −28.9 to +31.5 ms (1413 records); ecg-kit wavedet +12.2 ms, −28.6 to +52.9 ms (1407 records); OSET per-beat median +2.3 ms, −31.3 to +35.9 ms (1413 records). *Figure: OSET benchmark, run 20261224T162447Z_93b9d5c, reproduced with credit.*

#### 5) Sensitivity within the CSE tolerance

**Table XIV. Share of reference points within the CSE tolerance (Se, %, with 95 % CI) / found rate (%)**, LUDB across leads. Top: validation half (100 records). Bottom: cross-fitted (200 records); its reference row is OSET per-beat median on the same 200 records.

| Method | QRS onset (±6.5 ms) | QRS end (±11.6 ms) | T end (±30.6 ms) | P onset (±10.2 ms) | P end (±12.7 ms) |
|---|---|---|---|---|---|
| OSET per-beat median (reference row) | 26.2 [21.0, 31.9] / 100.0 | 46.3 [40.0, 52.5] / 100.0 | 79.9 [73.8, 85.6] / 99.1 | 37.5 [31.8, 43.1] / 97.8 | 59.6 [51.8, 67.5] / 98.1 |
| OSET average beat | 18.1 [13.7, 22.8] / 100.0 | 44.6 [37.9, 51.4] / 100.0 | 82.5 [76.8, 87.7] / 99.1 | 39.2 [33.6, 44.9] / 96.9 | 59.4 [51.5, 67.2] / 97.2 |
| OSET wavedet | **50.6** [43.9, 57.2] / 100.0 | **62.5** [55.8, 68.8] / 100.0 | 80.3 [74.1, 86.1] / 99.1 | **67.2** [60.6, 73.5] / 96.3 | 50.1 [42.2, 58.0] / 96.5 |
| OSET LSIM | 29.3 [23.6, 35.4] / 100.0 | 48.6 [42.1, 55.5] / 100.0 | 74.4 [67.9, 80.7] / 98.8 | **49.5** [42.9, 55.8] / 99.3 | 42.3 [35.3, 49.2] / 99.4 |
| OSET fusion (12SL) | 7.8 [5.1, 11.0] / 100.0 | **52.9** [46.1, 59.4] / 100.0 | 81.9 [76.0, 87.5] / 99.1 | 18.4 [14.1, 22.9] / 98.0 | **74.2** [67.0, 81.0] / 98.2 |
| OSET fusion (Uni-G) | 11.0 [7.6, 14.9] / 100.0 | **56.8** [50.0, 63.3] / 100.0 | 82.3 [76.8, 87.5] / 99.1 | 15.7 [11.5, 20.0] / 98.0 | **81.7** [75.6, 87.4] / 98.2 |
| ecg-kit wavedet | **49.9** [44.1, 55.6] / 100.0 | **61.5** [54.8, 67.8] / 100.0 | 77.8 [71.9, 83.5] / 98.5 | **66.9** [60.9, 72.7] / 92.8 | 45.2 [37.4, 52.4] / 94.1 |
| *Cross-fitted:* OSET per-beat median (reference row) | 29.3 [24.9, 33.6] / 100.0 | 49.4 [44.5, 54.1] / 100.0 | 79.9 [75.5, 84.0] / 98.7 | 41.7 [37.1, 46.2] / 98.1 | 61.4 [55.9, 66.6] / 98.2 |
| *Cross-fitted:* OSET fusion (human annotations, cross-fitted) | **66.0** [62.2, 69.7] / 100.0 | **77.2** [73.2, 80.8] / 100.0 | **83.3** [79.1, 87.1] / 98.8 | **71.9** [68.0, 75.6] / 98.0 | **82.3** [78.0, 86.2] / 98.1 |

Bold Se: the paired 95 % CI against the reference row lies entirely above 0, as reported by the OSET benchmark. Every OSET method finds at least 95.8 % of the annotated points on every point. On QTDB (validation half), the Se of OSET per-beat median is 52.5 % (QRS onset), 56.8 % (QRS end), 81.1 % (T end), 50.9 % (P onset) and 74.3 % (P end). The highest values among the methods of Table XII are 52.6 % (OSET average beat), 59.1 % (OSET wavedet), 81.7 % (OSET fusion (Uni-G)), 53.9 % (OSET fusion (human annotations)) and 74.3 % (OSET per-beat median). OSET fusion (12SL) has a lower Se at the QRS onset (30.3 %) and P onset (36.0 %).

#### 6) Computation time

![Fig. 9](figures/oset_time_per_hour.png)

**Fig. 9.** Run time per hour of 12-lead ECG: 360 × the median time of a 10 s record (30 PTB-XL records, one machine). OSET wavedet 61 s, OSET per-beat median 65 s, OSET average beat 45 s, OSET fusion 5 min, OSET LSIM 98 min. *Figure: OSET benchmark, run 20261224T162447Z_93b9d5c, reproduced with credit.*

#### 7) Merge of the per-beat points (sensitivity analysis)

OSET per-beat median merges the per-beat points by their median. To examine this choice, the same per-beat points were also merged by the mean and by the 20 % trimmed mean (the mean after the floor(0.2 n) lowest and floor(0.2 n) highest of n values are dropped). The three merges share the majority rule (a wave is merged when at least half of the beats have all its points; otherwise the average beat's wave is kept), the rounding to a sample and every later step. The archived run holds merged points only, so the points of every beat were recomputed for this analysis, with `cluster_exclude_incomplete=False`. Their median equals the archived output on every record (53 QTDB, 200 LUDB and 1420 PTB-XL records). A merge combined 10 beats [IQR 9, 12] on QTDB (per analyzed window), 9 [8, 11] on LUDB and 10 [9, 12] on PTB-XL. The analysis is post hoc, on validation data, and was not pre-registered.

**Table XV. Merge of the per-beat points: mean and 20 % trimmed mean against the median** (validation lists; T end and QT interval). ΔRMS = RMS of the merge − RMS of the median, paired on the beats both merges score, with 95 % bootstrap CI over records (PTB-XL: over patients), not adjusted for the number of comparisons (ms). Negative: the merge has the lower RMS error. Bold: interval entirely below 0.

| List (reference) | Measure | Records | Median: RMS (ms) | Mean: ΔRMS | 20 % trimmed mean: ΔRMS |
|---|---|---|---|---|---|
| LUDB, across leads (cardiologists) | T end | 100 | 31.0 | +0.42 [−0.45, +1.67] | +0.08 [−0.38, +0.76] |
| LUDB, across leads (cardiologists) | QT interval | 100 | 38.3 | −0.13 [−1.38, +1.35] | +0.19 [−0.69, +1.43] |
| LUDB, lead by lead (cardiologists) | T end | 100 | 22.0 | +0.17 [−0.29, +0.62] | −0.10 [−0.49, +0.29] |
| LUDB, lead by lead (cardiologists) | QT interval | 100 | 26.0 | +0.04 [−0.46, +0.55] | −0.16 [−0.51, +0.17] |
| QTDB (q1c) | T end | 52 | 32.4 | −1.04 [−2.96, +0.60] | −0.27 [−1.22, +0.59] |
| QTDB (q1c) | QT interval | 52 | 34.0 | −1.62 [−4.32, +0.32] | −0.80 [−1.95, +0.25] |
| PTB-XL fold 9 (GE 12SL) | QT interval | 1413 | 17.3 | −0.22 [−0.76, +0.29] | **−0.37 [−0.73, −0.05]** |
| PTB-XL fold 9 (Uni-G) | QT interval | 1414 | 16.6 | −0.30 [−0.94, +0.33] | **−0.48 [−0.84, −0.12]** |

**Key result (merge).** Neither alternative improved consistently on the median. Over the 41 point and interval comparisons of the five lists, the mean had a ΔRMS interval entirely above 0 in 7 and entirely below 0 in 1; its largest increase was 3.43 ms (95 % CI 0.47 to 7.36 ms), at the P onset lead by lead on LUDB. The 20 % trimmed mean had an interval entirely above 0 in none and entirely below 0 in 2, both for the QT on PTB-XL: it reduced the RMS QT error by 0.37 ms (95 % CI 0.05 to 0.73 ms) against 12SL and by 0.48 ms (95 % CI 0.12 to 0.84 ms) against Uni-G, on RMS errors of 16.6–17.3 ms. Its largest increase was 1.37 ms (95 % CI −1.10 to +5.04 ms), at the P end across leads on LUDB. With 41 unadjusted comparisons, about two intervals are expected to exclude 0 by chance when there is no difference. The mean is the least reliable of the three merges, the trimmed mean differs from the median by less than 0.5 ms where a difference is detected, and the median is kept. Full tables: the [per-beat merge report](../ecg-fiducial-points/per_beat_merge/results/LATEST/report.md) of the OSET benchmark.

## VI. Discussion

### A. What the design achieves

Delineating every beat and taking the median of each point is the central design choice. Against the same-lead LUDB marks it gives mean errors within 3 ms at every point, and a T-end SD (22.0 ms) below that of both wavedet implementations (Table XI). On QTDB its QRS-onset SD (10.2 ms) is below the annotators' disagreement (14.5 ms) (Table XII). The per-beat method delineates each dominant beat and takes the median time of each fiducial point, so an isolated timing error on one beat has limited influence on the result. The median-beat method first constructs a representative waveform and then delineates it once. Merging the same per-beat points by the mean or the 20 % trimmed mean instead of the median changed the T-end and QT RMS errors by at most 1.6 ms on every validation list and gave no consistent improvement (Table XV). The three-estimator T end and the knee rule correct two specific failure modes: the late area-indicator T end, and a P end held at the edge of its search window by a sloping PR segment.

The fusion helps against the reference it was calibrated to. Against 12SL on PTB-XL fold 9, OSET fusion (12SL) had a lower RMS error than OSET per-beat median on every interval (paired records: 1420 for the QRS duration, 1413 for the QT, 1277 for the PR interval and 1274 for the P duration; Table XIII). OSET fusion (human annotations, cross-fitted) lowered the RMS of every LUDB point against the annotators (Table X). In both cases most of the gain is in the bias. The SD gains are small (QT against 12SL: SD reduced by 1.7 ms, 95 % CI 1.0 to 2.5 ms, 1413 paired records) or absent. The inputs' errors correlate at 0.29–1.00, and the predicted fused SD is at most 16 % below the best input. A linear fusion cannot average away errors that its inputs share.

### B. How the calibration reference affects QT estimates

In these comparisons, each fusion reduced the RMS QT error against the reference used for its calibration (Tables X and XIII). On LUDB, the QT of the fusion calibrated to 12SL averaged 29.5 ms shorter than the human annotations (Table IX). On PTB-XL, the QT of the fusion calibrated to the annotations averaged 18.3 ms longer than GE 12SL (Table XIII). The two references differ by about 20 ms on the QT and 22 ms on the QRS duration, and each calibration learns one of them. Part of this difference may also reflect the populations and recordings of LUDB and PTB-XL, not only the annotation conventions. The calibration should be chosen according to the intended reference.

### C. Development numbers against OSET numbers

Table XVI places the development numbers beside the OSET benchmark numbers for the same designs.

**Table XVI. Development study against the OSET benchmark, same designs.** Mean ± SD (ms) unless stated. Development: reference implementation, all records (LUDB, QTDB) or the 500-record PTB-XL validation set. OSET: run 20261224T162447Z_93b9d5c, validation halves (LUDB, QTDB) or fold 9 (PTB-XL). Last column: OSET minus development, in bias and in SD (ms), or in the single value shown.

| Measure | Development | OSET benchmark | OSET − development |
|---|---|---|---|
| LUDB lead T end, OSET per-beat median | −0.6 ± 26.5 | −0.5 ± 22.0 | bias +0.1, SD −4.5 |
| LUDB lead QRS onset, OSET per-beat median | +1.9 ± 11.4 | +1.5 ± 12.7 | bias −0.4, SD +1.3 |
| LUDB lead P onset, OSET per-beat median | −0.3 ± 17.1 | +0.4 ± 16.2 | bias +0.7, SD −0.9 |
| LUDB across-lead QRS onset, OSET per-beat median | +8.7 ± 12.6 | +9.4 ± 11.2 | bias +0.7, SD −1.4 |
| LUDB across-lead T end, OSET per-beat median | −7.2 ± 26.6 | −17.0 ± 25.9 | bias −9.8, SD −0.7; reference convention differs (Section VI-C) |
| LUDB across-lead QT, OSET per-beat median | −16.0 ± 29.5 | −26.2 ± 28.0 | bias −10.2, SD −1.5; reference convention differs (Section VI-C) |
| QTDB QRS onset, OSET per-beat median | +0.4 ± 11.3 | +1.7 ± 10.2 | bias +1.3, SD −1.1 |
| QTDB T end, OSET per-beat median | −5.8 ± 43.1 | −7.8 ± 31.4 | bias −2.0, SD −11.7 |
| 12SL QT, OSET per-beat median | +3.0 ± 17.3 | +2.3 ± 17.1 | bias −0.7, SD −0.2 |
| 12SL QRS duration, OSET per-beat median | +0.8 ± 7.6 | +1.0 ± 8.9 | bias +0.2, SD +1.3 |
| 12SL QT, OSET fusion (12SL) | +2.4 ± 14.7 | +1.3 ± 15.4 | bias −1.1, SD +0.7 |
| 12SL QT, ΔRMS fusion − per-beat median (95 % CI) | −2.7 [−4.0, −1.5] | −1.8 [−2.6, −1.1] | +0.9 (same sign, smaller reduction) |
| 12SL QRS duration, ΔRMS fusion − per-beat median (95 % CI) | −0.6 [−1.2, −0.2] | −1.2 [−2.5, −0.4] | −0.6 (same sign) |
| LUDB across-lead QRS onset RMS, OSET fusion (human annotations) | 11.0 (validation half) | 9.4 (cross-fitted, 200 records) | −1.6 (different record sets) |
| 12SL QT, OSET fusion (human annotations) | +20.6 ± 18.8 | +18.3 ± 16.7 | bias −2.3, SD −2.1 |

Apart from the across-lead T end and QT, the biases differ by 0.1–2.3 ms and the SDs by 0.2–2.1 ms, except the T-end SD (item 1 below), on different record sets. The development study chose its configuration on records it also reported. The OSET benchmark's PTB-XL fold 9 shares no patient with any record list used in development. The smaller fusion gain on the QT (−1.8 against −2.7 ms) is consistent with some optimism in the development numbers.

Two differences are larger than the others.

1) *Lower SD of T end in OSET.* On QTDB (43.1 → 31.4 ms) and LUDB lead by lead (26.5 → 22.0 ms) the T-end SD is lower in the OSET benchmark. The OSET protocol counts a pair beyond the pairing tolerance as a miss and keeps it out of the error statistics, while the development scoring kept every matched pair in the statistics. When the OSET suite adopted this rule, its QT RMS errors fell on every database, with the QRS-boundary errors unchanged. The development study's QTDB numbers also include the training half.

2) *Earlier across-lead T end in OSET.* The across-lead T end of OSET per-beat median is 10 ms earlier in the OSET benchmark than in the development study (−17.0 against −7.2 ms), and the QT is shorter by the same amount, while the lead-by-lead T ends agree (−0.5 against −0.6 ms). The difference lies in the reference, not in the method. The development scoring kept only the lead T marks peaking within 80 ms of the earliest T peak before taking the latest end (Section IV-B); the OSET benchmark takes the latest lead T end with no outlier rule (Section II-B). On the same OSET per-beat median outputs (all 200 records, 1622 beats), the OSET convention gives a T-end error of −16.2 ms and a QT error of −25.3 ms, and the 80 ms grouping gives −8.5 and −17.6 ms, against −7.2 and −16.0 ms in the development study (1637 beats). The grouping moves the reference T end in 303 of the 1622 beats, 7.7 ms earlier on average (validation half: 129 of 812 beats, 9.3 ms). The remaining 1–2 ms come from the implementation version, the beat set, and the pooled against the per-lead selection of the T marks. The across-lead T end therefore depends on the definition of the 12-lead extreme by about as much as the methods differ from each other.

### D. Comparison with published delineators

Against the LUDB annotations without calibration, both wavedet implementations place the QRS boundaries and the P onset closer to the 12-lead extremes than OSET per-beat median (Table IX). Their T-end and QT RMS errors are similar or higher. Against the same-lead marks, OSET per-beat median has equal or lower RMS at every point (Table XI). Against 12SL, wavedet's QRS duration and QT are 12–17 ms longer, a convention difference that the 8-lead form of its multilead rules largely removes (Section V-A3). ECGDeli and the NeuroKit2 delineators have larger errors than the OSET methods and the wavedet implementations against every reference in this benchmark.

## VII. Limitations

- *No test set with human annotations.* Every LUDB and QTDB record was seen during development, and the OSET methods were tuned on them. All human-annotation numbers in this report are validation numbers and favor the OSET methods over the external ones.
- *Selection on reported records.* The development study chose among more than 70 configurations on the records on which it reports, which favors the chosen configuration. The fixed halves (Section V-A1) reduce but do not remove this bias.
- *Concordance, not accuracy, on PTB-XL.* 12SL and Uni-G are algorithms. Agreement with them measures concordance with their conventions.
- *Limited annotations.* QTDB marks about 30 beats per record and has a second annotator on 7–11 records. The P-wave databases mark peaks only, BUT PDB holds two-lead excerpts of records from several MIT-BIH databases, and the P-wave annotations cover 12 records of the MIT-BIH arrhythmia database.
- *Protocol of the development study.* Misses were not counted as errors, so each configuration was scored on its own subset of beats. The paired comparisons aligned records by their values rather than their keys, which biases them toward "no difference". Several PTB-XL patients appear in more than one of the development record lists (training/500-record set 5, training/1000-record set 7, 500/1000 sets 10). The OSET benchmark was built to remove these limitations, and its numbers supersede the development numbers where the two differ.
- *Beat types.* On all QTDB beats, the QRS end of ventricular, fusion and paced beats is 50–56 ms late in every template-based method. Normal beats are at +4.3 ± 8.3 ms.
- *Known failure modes.* Non-conducted P waves are missed by construction. No P wave is reported in atrial fibrillation or flutter. On the four paced MIT-BIH records, the R peaks of the pipeline lie +73.6 ms [+0.0, +88.9] from the reference R (robust bias).
- *Window length.* All results are for 10 s windows.

## VIII. Conclusion

Delineating every dominant beat and taking the median of each fiducial point gives a multilead delineator whose lead points agree with cardiologists' same-lead marks within 3 ms in bias. Its QRS-onset scatter on QTDB is below the annotators' disagreement. Against the same-lead marks it had a lower RMS error than both wavedet implementations at every point; across leads, the wavedet implementations had lower RMS errors at the QRS boundaries. A minimum-variance fusion of three delineators, calibrated to a reference, lowers the error against that reference on records outside its training set: against 12SL on PTB-XL fold 9 (1413 paired records for the QT), and against the LUDB annotations under cross-fitting. Most of the gain is a learned correction of convention: the fusion calibrated to 12SL moves the estimates away from the LUDB annotations, and the fusion calibrated to the annotations moves them away from 12SL. The OSET implementation and its open benchmark allow every number in Section V-B to be reproduced.

## References

[1] A. L. Goldberger *et al.*, "PhysioBank, PhysioToolkit, and PhysioNet," *Circulation*, vol. 101, pp. e215–e220, 2000, doi:10.1161/01.CIR.101.23.e215.

[2] A. I. Kalyakulina *et al.*, "LUDB: a new open-access validation tool for electrocardiogram delineation algorithms," *IEEE Access*, vol. 8, pp. 186181–186190, 2020, doi:10.1109/ACCESS.2020.3029211.

[3] P. Laguna, R. G. Mark, A. Goldberger and G. B. Moody, "A database for evaluation of algorithms for measurement of QT and other waveform intervals in the ECG," *Computers in Cardiology*, vol. 24, pp. 673–676, 1997, doi:10.1109/CIC.1997.648140.

[4] P. Wagner *et al.*, "PTB-XL, a large publicly available electrocardiography dataset," *Sci. Data*, vol. 7, p. 154, 2020, doi:10.1038/s41597-020-0495-6.

[5] N. Strodthoff *et al.*, "PTB-XL+, a comprehensive electrocardiographic feature dataset," *Sci. Data*, vol. 10, p. 279, 2023, doi:10.1038/s41597-023-02153-8.

[6] G. B. Moody and R. G. Mark, "The impact of the MIT-BIH arrhythmia database," *IEEE Eng. Med. Biol. Mag.*, vol. 20, no. 3, pp. 45–50, 2001, doi:10.1109/51.932724.

[7] G. B. Moody, W. E. Muldrow and R. G. Mark, "A noise stress test for arrhythmia detectors," *Computers in Cardiology*, vol. 11, pp. 381–384, 1984.

[8] A. Taddei *et al.*, "The European ST-T database," *Eur. Heart J.*, vol. 13, no. 9, pp. 1164–1172, 1992, doi:10.1093/oxfordjournals.eurheartj.a060332.

[9] J. H. van Bemmel, J. A. Kors and G. van Herpen, "Methodology of the modular ECG analysis system MEANS," *Methods Inf. Med.*, vol. 29, no. 4, pp. 346–353, 1990, PMID 2233382.

[10] P. Laguna, R. Jané and P. Caminal, "Automatic detection of wave boundaries in multilead ECG signals: validation with the CSE database," *Comput. Biomed. Res.*, vol. 27, pp. 45–60, 1994, doi:10.1006/cbmr.1994.1006.

[11] Q. Zhang, A. I. Manriquez, C. Médigue, Y. Papelier and M. Sorine, "An algorithm for robust and efficient location of T-wave ends in electrocardiograms," *IEEE Trans. Biomed. Eng.*, vol. 53, pp. 2544–2552, 2006, doi:10.1109/TBME.2006.884644.

[12] J. P. Martínez, R. Almeida, S. Olmos, A. P. Rocha and P. Laguna, "A wavelet-based ECG delineator: evaluation on standard databases," *IEEE Trans. Biomed. Eng.*, vol. 51, no. 4, pp. 570–581, 2004, doi:10.1109/TBME.2003.821031.

[13] R. Almeida, J. P. Martínez, A. P. Rocha and P. Laguna, "Multilead ECG delineation using spatially projected leads from wavelet transform loops," *IEEE Trans. Biomed. Eng.*, vol. 56, pp. 1996–2005, 2009, doi:10.1109/TBME.2009.2021658.

[14] A. Demski and M. Llamedo Soria, "ecg-kit: a Matlab toolbox for cardiovascular signal processing," *J. Open Res. Softw.*, vol. 4, p. e8, 2016, doi:10.5334/jors.86.

[15] J. M. Leski, "Robust weighted averaging," *IEEE Trans. Biomed. Eng.*, vol. 49, no. 8, pp. 796–804, 2002, doi:10.1109/TBME.2002.800757.

[16] Q. Li, K. Barnett, J. Xue *et al.*, "Fusion-based QT interval estimation for enhanced long QT detection on a South African population using mobile ECG," *Physiol. Meas.*, vol. 47, p. 025011, 2026, doi:10.1088/1361-6579/ae3fe4.

[17] R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace decomposition," *IEEE Trans. Signal Process.*, vol. 58, pp. 2363–2374, 2010, doi:10.1109/TSP.2009.2037353.

[18] R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition using periodic component analysis," *IEEE Trans. Biomed. Eng.*, vol. 55, no. 8, pp. 1935–1940, 2008, doi:10.1109/TBME.2008.919714.

[19] D. Fattahi and R. Sameni, "Cramér-Rao lower bounds of model-based electrocardiogram parameter estimation," *IEEE Trans. Signal Process.*, vol. 70, pp. 3181–3192, 2022, doi:10.1109/TSP.2022.3182113.

[20] P. de Chazal, M. O'Dwyer and R. B. Reilly, "Automatic classification of heartbeats using ECG morphology and heartbeat interval features," *IEEE Trans. Biomed. Eng.*, vol. 51, pp. 1196–1206, 2004, doi:10.1109/TBME.2004.827359.

[21] J. M. Bland and D. G. Altman, "Agreement between methods of measurement with multiple observations per individual," *J. Biopharm. Stat.*, vol. 17, no. 4, pp. 571–582, 2007, doi:10.1080/10543400701329422.

[22] CSE Working Party, "Recommendations for measurement standards in quantitative electrocardiography," *Eur. Heart J.*, vol. 6, no. 10, pp. 815–825, 1985, PMID 4076195.

[23] OSET, the Open-Source Electrophysiological Toolbox, version 5, https://github.com/alphanumericslab/OSET; benchmark [ECG fiducial points](../ecg-fiducial-points/README.md), run 20261224T162447Z_93b9d5c.

[24] Delineation development report (development study of the designs in this report), unpublished, 2026.

[25] P. Kligfield *et al.*, "Recommendations for the standardization and interpretation of the electrocardiogram, Part I: The electrocardiogram and its technology," *Circulation*, vol. 115, pp. 1306–1324, 2007, doi:10.1161/CIRCULATIONAHA.106.180200.

[26] P. M. Rautaharju, B. Surawicz and L. S. Gettes, "Recommendations for the standardization and interpretation of the electrocardiogram, Part IV: The ST segment, T and U waves, and the QT interval," *Circulation*, vol. 119, pp. e241–e250, 2009, doi:10.1161/CIRCULATIONAHA.108.191096.

[27] L. Maršánová, A. Němcová, R. Smíšek, M. Vítek and L. Smital, "Advanced P wave detection in ECG signals during pathology: evaluation in different arrhythmia contexts," *Sci. Rep.*, vol. 9, p. 19053, 2019, doi:10.1038/s41598-019-55323-3.

[28] Brno University of Technology ECG P-wave database (BUT PDB), version 1.0.0, PhysioNet, https://physionet.org/content/but-pdb/1.0.0/ (CC BY 4.0); described in [27].

## Appendix A. Parameters

**Table A1. Parameters of OSET per-beat median and the fusion** (names as in `ecg_delineate_12lead` where they exist).

| Parameter | Value | Unit | Role |
|---|---|---|---|
| `hp_cutoff_hz` | 0.5 | Hz | zero-phase high-pass cutoff |
| `rpeak_refractory_ms` | 200 | ms | minimum R-R distance |
| `rpeak_search_ms` | 100 | ms | R-peak refinement half-width |
| `cluster_corr` | 0.9 | – | QRS correlation for beat grouping |
| `cluster_amp_ratio` | 2.0 | – | amplitude ratio for beat grouping |
| `avg_pre_ms`, `avg_post_ms` | 500, 700 | ms | representative-beat window around the R peak |
| `avg_post_rr_margin_ms` | 60 | ms | window cap: RR minus this margin |
| P-end slope fraction | 0.2 | – | fraction of the steepest P slope for the P-end tightening |
| P-end slope window | 60 | ms | search after the P peak for the steepest slope |
| `p_gap_ms` (in `delineator_params`) | 10 | ms | P end this close to the QRS onset triggers the knee rule |
| `cluster_exclude_incomplete` | False in this report (the function's default is True) | – | beats the record does not wholly contain left unclustered |
| lead T-end guard | 40 | ms | a lead T end later than the next by more is set aside [26] |
| `bayes_gate_ms` | 40 | ms | fusion input farther from the median of the corrected estimates is left out |
| robust SD factor | 1.4826 | – | MAD to SD for a normal distribution |
| covariance trimming | 3 | robust SDs | records used for the covariance |
| covariance minimum | 10 | records per entry | full covariance, else diagonal |
| SD floor | Ts/√6 = 0.82 at 500 Hz | ms | sampling floor of a point |
| beat matching (development) | 60 (LUDB, QTDB), 150 (MIT-BIH) | ms | R peak to annotated beat |
| pairing tolerance (OSET benchmark) | 150 | ms | one-to-one beat matching |
| bootstrap | 4000 resamples, seed 0 | – | record bootstrap of every interval |

## Appendix B. Sources of the numbers

- *Section V-A, Tables IV–VIII, Figs. 2–4:* the unpublished development report [24]. Fig. 4 was redrawn from its tables by [`figures/fig_dev_finalists.py`](figures/fig_dev_finalists.py).
- *Section V-B7, Table XV:* the [per-beat merge report](../ecg-fiducial-points/per_beat_merge/results/LATEST/report.md) of the OSET benchmark (Summary, Method and Beats sections), computed from per-beat points recomputed on the records of run 20261224T162447Z_93b9d5c.
- *Section V-B, Tables IX–XIV, Figs. 1 and 5–9:* the OSET benchmark `benchmarks/ecg-fiducial-points`, run 20261224T162447Z_93b9d5c [23]: [README.md](../ecg-fiducial-points/README.md) (Sections 0, 1, 4 and 5, Table 1, the figure captions), [LEADERBOARD.md](../ecg-fiducial-points/LEADERBOARD.md) (the per-point tables of "LUDB, across leads", "LUDB, cross-fitted", "LUDB, lead by lead", "QTDB" and "PTB-XL validation", the sensitivity tables and the run time), [METHODS.md](../ecg-fiducial-points/METHODS.md) and [HOW-TO-READ.md](../HOW-TO-READ.md). The bold marks of Tables IX–XIV follow the rule of Section IV-E applied to the paired intervals printed in the leaderboard, against the leaderboard's reference rows; the leaderboard also marks other columns (for example SDs), which are not reproduced here.
- *Section VI-C, the two across-lead T-end conventions:* computed by the OSET benchmark maintainers from the archived outputs of the run; the validation-half figures and the precise convention are printed in the [LUDB across-lead report](../ecg-fiducial-points/ludb_across/results/LATEST/report.md).
- *Section II, data use:* the data-use table of [HOW-TO-READ.md](../HOW-TO-READ.md) and the development report [24].

## Appendix C. Reproduction

1) Install OSET (Python) from the repository root: `pip install ./third_party/wavedet/python "./python[wavedet]"`; the wavedet package provides OSET wavedet and the default fusion. With OSET v5.1.0, pass `cluster_exclude_incomplete=False` to reproduce the numbers of this report (Section III-B).
2) Delineate a 12-lead record in µV: `ecg_delineate_12lead(ecg_uv, fs, leads)` returns the default OSET fusion (12SL). Add `fiducial_source="per_beat_median"`, `"average"`, `"wavedet"` or `"lsim"` for the single methods, and `bayes_reference="cardiologists"` for the human-annotation calibration.
3) Rerun the benchmark: [ECG fiducial points](../ecg-fiducial-points/README.md) (`run_all.py` in `benchmarks/`). PhysioNet databases are read in place; the record lists and patient splits are stored in the benchmark's `config/`.
4) Regenerate the HTML version of this report from its Markdown with any Markdown converter that supports pipe tables (see [README.md](README.md)).
