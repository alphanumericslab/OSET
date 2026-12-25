# Training errors of the Bayesian fusion's calibrations

Appendix of [the report](report.md).

Per reference and point, each component method's error on its **training records** (method − reference, ms) as stored in the calibration: the bias (the median), the robust SD (1.4826 × MAD), the classical SD on the records within 3 robust SDs of the medians (the square root of the covariance's diagonal), the weight of the fusion (non-negative minimum variance), n (records where every method gives the point) with the form (covariance or diagonal), and the fused estimate's expected SD; the layout of ecg-diagnosis's Table 19 (docs/delineation-results/delineation_results.md). Training errors are in sample: they describe the fit, never the accuracy on new records. The shipped calibrations are read as shipped and never refitted here.

## Shipped: reference 12sl

`python/src/oset/data/ecg_delineate_fusion_bayes_12sl.json`; training: the 400 PTB-XL tuning records (benchmarks/config/sources/ptbxl_tune_ids.json) against 12SL's global points (PTB-XL+) aligned at the R peak (400 records). Third methods: P: C_pon_none (tuning RMS 14.91 ms); QRS: P_hann (tuning RMS 7.42 ms); T: C_std8 (tuning RMS 11.61 ms).

| Point | Method (ecg-diagnosis name) | Bias (ms) | Robust SD (ms) | SD, trimmed (ms) | Weight | n (form) | Fused SD (ms) |
|---|---|---|---|---|---|---|---|
| P onset | ours (C_pend_knee) | -4.0 | 8.9 | 7.8 | 0.67 | 346 (covariance) | 7.4 |
|  | wavedet (E_wavedet) | -14.0 | 8.9 | 8.9 | 0.33 |  |  |
|  | third:C_pon_none (C_pon_none) | -4.0 | 7.4 | 7.8 | 0.00 |  |  |
| P end | ours (C_pend_knee) | -6.0 | 5.9 | 5.7 | 0.91 | 346 (covariance) | 5.6 |
|  | wavedet (E_wavedet) | -6.0 | 8.9 | 7.6 | 0.09 |  |  |
|  | third:C_pon_none (C_pon_none) | -6.0 | 5.9 | 5.7 | 0.00 |  |  |
| QRS onset | ours (C_pend_knee) | -4.0 | 3.0 | 2.7 | 0.07 | 400 (covariance) | 2.4 |
|  | wavedet (E_wavedet) | -12.0 | 3.0 | 3.2 | 0.29 |  |  |
|  | third:P_hann (P_hann) | -2.0 | 3.0 | 2.6 | 0.64 |  |  |
| QRS end | ours (C_pend_knee) | -2.0 | 3.0 | 3.7 | 0.56 | 400 (covariance) | 3.7 |
|  | wavedet (E_wavedet) | +6.0 | 5.9 | 5.5 | 0.08 |  |  |
|  | third:P_hann (P_hann) | -2.0 | 3.0 | 3.7 | 0.35 |  |  |
| T end | ours (C_pend_knee) | -2.0 | 8.9 | 8.6 | 0.06 | 399 (covariance) | 7.1 |
|  | wavedet (E_wavedet) | -2.0 | 8.9 | 8.5 | 0.40 |  |  |
|  | third:C_std8 (C_std8) | -4.0 | 8.9 | 7.8 | 0.54 |  |  |

## Shipped: reference cardiologists

`python/src/oset/data/ecg_delineate_fusion_bayes_cardiologists.json`; training: the LUDB 1.0.1 tuning half (100 records; benchmarks/delineation/bayes_calibrate.py, split seed 96): each method's per-beat points against the cardiologists' marks taken across the 12 leads (the earliest onset and the latest end over the leads), the median over a record's beats (100 records). Third methods: P: P_hann (tuning RMS 15.7 ms); QRS: E_wd_Kron (tuning RMS 11.67 ms); T: A_mean (tuning RMS 23.16 ms).

| Point | Method (ecg-diagnosis name) | Bias (ms) | Robust SD (ms) | SD, trimmed (ms) | Weight | n (form) | Fused SD (ms) |
|---|---|---|---|---|---|---|---|
| P onset | ours (C_pend_knee) | +11.0 | 7.4 | 6.6 | 0.48 | 87 (covariance) | 5.8 |
|  | wavedet (E_wavedet) | +2.0 | 6.7 | 6.5 | 0.34 |  |  |
|  | third:P_hann (P_hann) | +8.0 | 10.4 | 8.9 | 0.18 |  |  |
| P end | ours (C_pend_knee) | -10.0 | 7.4 | 6.6 | 0.07 | 87 (covariance) | 5.0 |
|  | wavedet (E_wavedet) | -12.0 | 5.9 | 5.9 | 0.51 |  |  |
|  | third:P_hann (P_hann) | +2.0 | 5.9 | 6.2 | 0.43 |  |  |
| QRS onset | ours (C_pend_knee) | +9.0 | 5.9 | 5.6 | 0.48 | 100 (covariance) | 5.1 |
|  | wavedet (E_wavedet) | +5.0 | 5.2 | 5.5 | 0.37 |  |  |
|  | third:E_wd_Kron (E_wd_Kron) | +4.0 | 5.9 | 5.6 | 0.15 |  |  |
| QRS end | ours (C_pend_knee) | -10.0 | 5.9 | 6.3 | 0.62 | 100 (covariance) | 6.2 |
|  | wavedet (E_wavedet) | -6.0 | 5.9 | 6.6 | 0.38 |  |  |
|  | third:E_wd_Kron (E_wd_Kron) | -6.0 | 5.9 | 6.6 | 0.00 |  |  |
| T end | ours (C_pend_knee) | -7.0 | 10.4 | 10.5 | 0.31 | 99 (covariance) | 9.0 |
|  | wavedet (E_wavedet) | -5.0 | 10.4 | 10.6 | 0.36 |  |  |
|  | third:A_mean (A_mean) | +6.0 | 11.9 | 11.4 | 0.33 |  |  |

## Benchmark-only refit on the PTB-XL v2 training pool: reference 12sl

`benchmarks/ecg-fiducial-points/ptbxl_12sl/results/refit_12sl/refit_12sl.json`; training: the 400 PTB-XL tuning records (benchmarks/config/sources/ptbxl_tune_ids.json) against 12SL's global points (PTB-XL+) aligned at the R peak (15409 records). Third methods: P: C_pon_none (tuning RMS 14.91 ms); QRS: P_hann (tuning RMS 7.42 ms); T: C_std8 (tuning RMS 11.61 ms).

| Point | Method (ecg-diagnosis name) | Bias (ms) | Robust SD (ms) | SD, trimmed (ms) | Weight | n (form) | Fused SD (ms) |
|---|---|---|---|---|---|---|---|
| P onset | ours (C_pend_knee) | -4.0 | 5.9 | 6.7 | 0.05 | 13626 (covariance) | 6.4 |
|  | wavedet (E_wavedet) | -14.0 | 8.9 | 8.2 | 0.28 |  |  |
|  | third:C_pon_none (C_pon_none) | -4.0 | 5.9 | 6.7 | 0.67 |  |  |
| P end | ours (C_pend_knee) | -6.0 | 5.9 | 6.2 | 0.61 | 13626 (covariance) | 6.1 |
|  | wavedet (E_wavedet) | -8.0 | 8.9 | 7.6 | 0.16 |  |  |
|  | third:C_pon_none (C_pon_none) | -6.0 | 5.9 | 6.2 | 0.22 |  |  |
| QRS onset | ours (C_pend_knee) | -4.0 | 3.0 | 2.7 | 0.16 | 15409 (covariance) | 2.4 |
|  | wavedet (E_wavedet) | -12.0 | 3.0 | 3.2 | 0.29 |  |  |
|  | third:P_hann (P_hann) | -4.0 | 3.0 | 2.6 | 0.54 |  |  |
| QRS end | ours (C_pend_knee) | -2.0 | 5.9 | 3.9 | 0.15 | 15409 (covariance) | 3.8 |
|  | wavedet (E_wavedet) | +6.0 | 5.9 | 5.4 | 0.16 |  |  |
|  | third:P_hann (P_hann) | -2.0 | 3.0 | 3.8 | 0.70 |  |  |
| T end | ours (C_pend_knee) | -2.0 | 8.9 | 8.4 | 0.06 | 15353 (covariance) | 7.1 |
|  | wavedet (E_wavedet) | -2.0 | 8.9 | 8.3 | 0.42 |  |  |
|  | third:C_std8 (C_std8) | -4.0 | 8.9 | 7.9 | 0.51 |  |  |

LaTeX: [calibration.tex](calibration.tex).
