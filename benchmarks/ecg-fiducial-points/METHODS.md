# ECG fiducial points: method profiles

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| QTDB | human annotations (q1c), 2 leads | 105 records | 52 records, to develop OSET's delineators | 53 records, seen during development | **none**: every record was seen during development |
| PTB-XL | GE 12SL and the University of Glasgow Program (Uni-G; PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |
| MIT-BIH noise stress test | beats of the clean records | 12 records (2 subjects) | none set aside | 12 records (2 subjects), every noisy record, seen during development; its two clean records are in MIT-BIH DS1 | **none**: every record was seen during development |
| BUT PDB | human P-wave annotations | 50 records | none set aside | 50 records, every record, seen during development | **none**: every record was seen during development |
| PWAVE | human P-wave annotations | 12 records | none set aside | 12 records, every record, seen during development | **none**: every record was seen during development |

- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.
- QTDB: The tuning and validation halves are record-disjoint (the database does not name its subjects).
- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).

The methods, the data they were scored on, and one profile per method: functions in both languages, inputs and outputs, training data, strengths and weaknesses tied to the run's numbers, run time, and a call in Python and MATLAB. Short names as on [the results page](README.md).

```mermaid
flowchart LR
    X["12-lead ECG (µV)"] --> R["R peaks, beat groups, average beat"]
    R --> C["components: per-beat median, wavedet,<br/>third configuration, average beat, LSIM"]
    C --> F["Bayesian fusion<br/>(human annotations, 12SL or Uni-G)"]
    R -. "same R peaks" .-> E["external: ecg-kit wavedet, NK2; ECGDeli (precomputed)"]
```

Every OSET method is one call of [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) with a different `fiducial_source`. OSET wavedet is a reimplementation for OSET inspired by the ecg-kit code and the authors' published papers; it is not a standard or reference implementation of wavedet. The reimplementation ships in the optional extra oset[wavedet] (its terms: third_party/wavedet).

| Group | Short name (used everywhere) | What it is | Trained on | Time per hour of ECG |
|---|---|---|---|---|
| OSET components | OSET wavedet | OSET's wavedet reimplementation (oset[wavedet]) | none | 61 s |
|  | OSET LSIM | latent structure influence model per lead (LSIM-Deli) | none (fitted per record) | 98 min |
|  | OSET per-beat median | every beat delineated alone, the median over beats; the reference row | none | 65 s |
|  | OSET average beat | delineation of the median beat | none | 45 s |
| OSET fusion | OSET fusion (human annotations, cross-fitted) | calibrated to the LUDB human annotations; scored by 5-fold cross-fitting (LUDB only) | LUDB tuning half, 100 records (distributed with OSET); the other folds (scored) | as OSET fusion (12SL) |
|  | OSET fusion (12SL) | calibrated to GE 12SL; the default of `ecg_delineate_12lead` | 400 PTB-XL tuning records | 5 min |
|  | OSET fusion (12SL, refit) | refitted on the PTB-XL v2 training pool (benchmark-only; PTB-XL only) | 15409 PTB-XL training records | as OSET fusion (12SL) |
|  | OSET fusion (Uni-G) | calibrated to Uni-G on the PTB-XL v2 training pool (benchmark-only) | 15409 PTB-XL training records | as OSET fusion (12SL) |
| External | ecg-kit wavedet | wavedet, ecg-kit 1.0 (original MATLAB code) | none | not timed |
|  | ECGDeli | ECGDeli's points as precomputed by PTB-XL+ (PTB-XL only, never run) | – | not run |
|  | NK2 dwt, NK2 cwt, NK2 peak | NeuroKit2 0.3.0 ecg_delineate, each method | none | not timed |

**The fusion's calibrations (distributed with OSET: human annotations sha256 04f7a9ec126e…, 12SL sha256 bd892a911f26…; fitted at OSET a87ff870).** Each input is corrected by its average offset on the calibration records and weighted by non-negative minimum-variance weights. The fused SD is **predicted** from the calibration records' covariance, not measured: it lies 0.4 to 16 % below the smallest input SD. The input errors correlate at 0.29 to 1.00 over both calibrations (0.50 to 1.00 for 12SL). A correlation printed as 1.00 (QRS end (human annotations), P onset (12SL), P end (12SL)) comes from inputs that share code: on those points two configurations return nearly the same mark, so their errors move together. The same points carry the weights of 0.00: the minimum-variance (BLUE) weights are bounded at 0, and with two nearly identical inputs the covariance is close to singular, so the solution puts the weight on one of them and 0 on the other. The fused SD is then that of the remaining inputs. Offsets, SDs, correlation matrices and weights: [the full method comparison](LEADERBOARD.md#the-fusions-calibrations).

**Data.**

| Database | fs (Hz) | Leads | Reference | Convention |
|---|---|---|---|---|
| LUDB 1.0.1 | 500 | 12 | human annotations | G against the X of the human annotations |
| QTDB 1.0.0 | 250 | 2 | one human annotator (q1c); q2c on 7 records | G against q1c's one mark per beat |
| PTB-XL 1.0.3 | 500 | 12 | GE 12SL global intervals (PTB-XL+) | G against 12SL G (12SL's global intervals on its median beat) |
| PTB-XL 1.0.3 | 500 | 12 | Uni-G global intervals (PTB-XL+) | G against Uni-G |

#### OSET per-beat median

| | |
|---|---|
| What it is | every dominant beat delineated alone; each point the median over the beats. The reference row of every paired comparison. |
| Functions | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_per_beat_median`](../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) |
| Input, output | multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end |
| Trained on | none |
| Strengths | QTDB QT -9.7 ± 32.5 ms |
| Weaknesses | LUDB QT -26.2 ± 28.0 ms against human annotations |
| Run time | 65 s per hour of 12-lead ECG (median) |

```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source="per_beat_median")  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```

```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source='per_beat_median');  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```

#### OSET fusion (human annotations, cross-fitted)

| | |
|---|---|
| What it is | Bayesian fusion of OSET per-beat median, OSET wavedet and a third configuration per wave, calibrated to the across-lead marks of the LUDB human annotations; each input is corrected by its average offset on the calibration records and the inputs are weighted by minimum-variance (BLUE) weights |
| Functions | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) with `bayes_reference='cardiologists'`; points: [`ecg_delineate_fusion_bayes`](../../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) |
| Input, output | multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end; needs OSET wavedet: the reimplementation ships in the optional extra oset[wavedet] (its terms: third_party/wavedet) |
| Trained on | the LUDB tuning half, 100 records (calibration distributed with OSET, sha256 04f7a9ec126e…, b4f986a1 2026-12-23); the benchmark scores 5-fold cross-fitted calibrations |
| Strengths | QRS onset +0.6 ± 9.4 ms, RMS lower by 5.6 ms (95 % CI 4.1 to 7.5 ms) against OSET per-beat median (200 records) |
| Weaknesses | scored on LUDB only; no unseen human-annotation test |
| Run time | as OSET fusion (12SL): the same chain, another calibration |

```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads, bayes_reference="cardiologists")  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```

```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads, bayes_reference='cardiologists');  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```

#### OSET fusion (12SL)

| | |
|---|---|
| What it is | the same fusion calibrated to GE 12SL's global points; the default of `ecg_delineate_12lead` |
| Functions | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) |
| Input, output | multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end; needs OSET wavedet: the reimplementation ships in the optional extra oset[wavedet] (its terms: third_party/wavedet) |
| Trained on | GE 12SL on 400 PTB-XL tuning records (sha256 bd892a911f26…, b4f986a1 2026-12-23) |
| Strengths | PTB-XL fold 9 QT +1.3 ± 15.4 ms, RMS lower by 1.8 ms (95 % CI 1.1 to 2.6 ms) against OSET per-beat median |
| Weaknesses | against the LUDB human annotations: QRS onset RMS higher by 3.6 ms (95 % CI 2.6 to 4.7 ms) (12SL's convention) |
| Run time | 5 min per hour of 12-lead ECG (median) |

```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads)  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```

```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads);  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```

#### OSET wavedet

| | |
|---|---|
| What it is | OSET wavedet is a reimplementation for OSET inspired by the ecg-kit code and the authors' published papers; it is not a standard or reference implementation of wavedet. Run on the R peaks of the chain; its per-beat marks are merged as medians. |
| Functions | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_wavedet`](../../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) |
| Input, output | multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end; the reimplementation ships in the optional extra oset[wavedet] (its terms: third_party/wavedet) |
| Trained on | none |
| Strengths | LUDB QRS onset +6.4 ± 9.7 ms, RMS lower by 3.0 ms (95 % CI 1.7 to 4.2 ms) |
| Weaknesses | PTB-XL QRS duration +16.1 ± 9.5 ms against +1.0 ± 8.9 ms for OSET per-beat median |
| Run time | 61 s per hour of 12-lead ECG (median) |

```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source="wavedet")  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```

```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source='wavedet');  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```

#### OSET average beat

| | |
|---|---|
| What it is | the delineation of the median beat of the dominant beats |
| Functions | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_avg_beat`](../../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) |
| Input, output | multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end |
| Trained on | none |
| Strengths | PTB-XL QT +1.8 ± 18.1 ms |
| Weaknesses | LUDB QRS onset RMS higher by 1.5 ms (95 % CI 0.6 to 2.5 ms) |
| Run time | 45 s per hour of 12-lead ECG (median) |

```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source="average")  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```

```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source='average');  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```

#### OSET LSIM

| | |
|---|---|
| What it is | LSIM-Deli: a latent structure influence model (coupled hidden Markov models) per lead; a beat's global point is the median over the leads |
| Functions | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_lsim`](../../python/src/oset/ecg/delineation/ecg_delineate_lsim.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_lsim.m)) |
| Input, output | multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end; random initialization (seed OSET's random stream for repeatable points) |
| Trained on | none (fitted per record) |
| Strengths | QTDB QRS onset +3.2 ± 11.5 ms |
| Weaknesses | LUDB QT RMS higher by 5.9 ms (95 % CI 3.4 to 8.9 ms) |
| Run time | 98 min per hour of 12-lead ECG (median) |

```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source="lsim")  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```

```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source='lsim');  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```

#### External comparators (benchmark-only, not part of OSET)

ecg-kit wavedet (wavedet, ecg-kit 1.0 (original MATLAB code)), NK2 dwt, cwt and peak (NeuroKit2 0.3.0 ecg_delineate) and ECGDeli (read from PTB-XL+, never run) are scored with OSET's R peaks and were not tuned on these databases; see [common/external/README.md](../common/external/README.md).

**Estimation theory.** Each method is a model-based estimator of the fiducial points; the Cramér–Rao lower bounds of such estimators, and how they depend on the wave width, the number of beats, the sampling rate, the priors and the leads, are derived in [Fattahi & Sameni 2022](https://doi.org/10.1109/TSP.2022.3182113) (README, Section 5).

## References

- D. Fattahi and R. Sameni, "Cramér-Rao Lower Bounds of Model-Based Electrocardiogram Parameter Estimation", IEEE Trans. Signal Process., vol. 70, pp. 3181–3192, 2022, [doi:10.1109/TSP.2022.3182113](https://doi.org/10.1109/TSP.2022.3182113).
- J. P. Martínez, R. Almeida, S. Olmos, A. P. Rocha and P. Laguna, "A wavelet-based ECG delineator: evaluation on standard databases", IEEE Trans. Biomed. Eng., vol. 51, no. 4, pp. 570–581, 2004, [doi:10.1109/TBME.2003.821031](https://doi.org/10.1109/TBME.2003.821031).
- J. M. Bland and D. G. Altman, "Agreement between methods of measurement with multiple observations per individual", J. Biopharm. Stat., vol. 17, no. 4, pp. 571–582, 2007, [doi:10.1080/10543400701329422](https://doi.org/10.1080/10543400701329422).
