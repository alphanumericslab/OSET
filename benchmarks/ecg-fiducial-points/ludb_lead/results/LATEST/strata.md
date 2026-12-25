# Delineation: LUDB, lead by lead (cardiologists): strata

Appendix of [the report](report.md).

Per stratum of records and main method: the records of the stratum and those scored, the robust bias and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap interval (B = 4000). The labels (diagnoses, SCP codes) and the reference's own heart rate and QRS duration only group the records; they select or tune nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) leave out the 10 records with atrial fibrillation or flutter (no P wave), and that stratum shows the other points only. Small strata are indicative only. Never bold.

- Heart rate (from the reference beats): heart rate < 60 bpm (28 records); heart rate 60–100 bpm (71 records); heart rate > 100 bpm (1 record); heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) (92 records); heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) (8 records)
- Wide QRS and bundle branch block: diagnosis: complete LBBB or RBBB, or intraventricular conduction delay (23 records); reference QRS ≥ 120 ms (across leads) (62 records); neither (reference QRS < 120 ms, no such diagnosis) (29 records)
- Rhythm and pacing: diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) (10 records); diagnosis: pacing (paced) (7 records); all scored records (100 records)
- Size of the reference QT (equal-count bins of the records' reference QT): reference QT 318–364 ms (20 records); reference QT 364–388 ms (18 records); reference QT 388–405 ms (22 records); reference QT 405–418 ms (20 records); reference QT 418–483 ms (20 records)

## P onset

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 27 | +0.0 [+0.0, +4.0] | 5.9 [3.0, 7.4] | 18.8 [14.8, 23.3] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 27 | +0.0 [+0.0, +4.0] | 5.9 [3.0, 7.4] | 18.8 [14.8, 23.3] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 27 | -10.0 [-10.0, -7.0] | 5.9 [3.0, 8.9] | 30.9 [26.0, 36.1] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 27 | -8.0 [-10.0, -6.0] | 3.0 [3.0, 7.4] | 33.8 [28.8, 38.9] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 27 | -4.0 [-4.0, -2.0] | 3.0 [1.5, 3.0] | 34.1 [30.7, 37.3] |
| Heart rate | heart rate 60–100 bpm | 62 | Per-beat median (OSET) | 58 | +0.5 [+0.0, +2.0] | 3.7 [3.0, 5.9] | 15.1 [13.4, 17.1] |
| Heart rate | heart rate 60–100 bpm | 62 | Bayesian fusion, 12SL-trained (OSET) | 58 | +0.5 [+0.0, +2.0] | 3.7 [3.0, 5.9] | 15.1 [13.4, 17.1] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet reimplementation (OSET) | 58 | -6.0 [-8.0, -6.0] | 3.0 [3.0, 5.9] | 25.5 [22.0, 29.2] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 59 | -6.0 [-8.0, -5.0] | 3.0 [3.0, 5.9] | 33.5 [30.5, 36.7] |
| Heart rate | heart rate 60–100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 59 | +2.0 [+1.0, +2.0] | 3.0 [3.0, 4.4] | 32.1 [29.2, 35.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Per-beat median (OSET) | 80 | +0.5 [+0.0, +2.0] | 3.7 [3.0, 5.9] | 15.9 [14.3, 17.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Bayesian fusion, 12SL-trained (OSET) | 80 | +0.5 [+0.0, +2.0] | 3.7 [3.0, 5.9] | 15.9 [14.3, 17.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet reimplementation (OSET) | 80 | -8.0 [-8.0, -6.0] | 3.0 [3.0, 5.9] | 27.2 [24.1, 30.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 81 | -8.0 [-8.0, -6.0] | 3.0 [3.0, 5.9] | 33.6 [30.9, 36.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 81 | +0.0 [-2.0, +1.0] | 3.0 [3.0, 5.9] | 32.6 [30.4, 35.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Per-beat median (OSET) | 5 | +0.0 [-2.0, +4.0] | 3.0 [0.0, 3.0] | 18.5 [9.1, 27.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Bayesian fusion, 12SL-trained (OSET) | 5 | +0.0 [-2.0, +4.0] | 3.0 [0.0, 3.0] | 18.5 [9.1, 27.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet reimplementation (OSET) | 5 | -6.0 [-8.0, +2.0] | 3.0 [0.0, 5.9] | 26.0 [16.7, 36.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet, ecg-kit 1.0 (original MATLAB code) | 5 | -6.0 [-8.0, +4.0] | 3.0 [0.0, 8.9] | 33.3 [23.7, 41.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | NeuroKit2 0.3.0 ecg_delineate, dwt | 5 | +4.0 [+0.0, +6.0] | 3.0 [0.0, 3.0] | 32.4 [17.1, 43.5] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | Per-beat median (OSET) | 20 | +2.0 [+0.0, +4.0] | 3.0 [1.5, 5.9] | 18.8 [14.3, 23.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +2.0 [+0.0, +4.0] | 3.0 [1.5, 5.9] | 18.8 [14.3, 23.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | wavedet reimplementation (OSET) | 20 | -8.0 [-10.0, -4.0] | 5.2 [3.0, 8.9] | 30.4 [24.1, 36.8] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -8.0 [-8.0, -6.0] | 3.0 [0.0, 5.9] | 35.0 [30.0, 39.8] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -1.0 [-3.0, +2.0] | 4.4 [1.5, 5.9] | 34.3 [29.5, 39.2] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Per-beat median (OSET) | 49 | +1.0 [+0.0, +4.0] | 4.4 [3.0, 5.9] | 18.1 [15.6, 20.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Bayesian fusion, 12SL-trained (OSET) | 49 | +1.0 [+0.0, +4.0] | 4.4 [3.0, 5.9] | 18.1 [15.6, 20.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet reimplementation (OSET) | 49 | -6.0 [-8.0, -5.0] | 4.4 [3.0, 5.9] | 28.5 [24.2, 32.7] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet, ecg-kit 1.0 (original MATLAB code) | 50 | -6.0 [-8.0, -4.0] | 3.0 [3.0, 5.9] | 34.3 [30.5, 38.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | NeuroKit2 0.3.0 ecg_delineate, dwt | 50 | +0.0 [-2.0, +2.0] | 3.0 [3.0, 5.9] | 35.6 [32.3, 38.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | Per-beat median (OSET) | 28 | +1.0 [-2.0, +2.0] | 4.4 [3.0, 5.9] | 12.8 [11.1, 14.5] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +1.0 [-2.0, +2.0] | 4.4 [3.0, 5.9] | 12.8 [11.1, 14.5] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | wavedet reimplementation (OSET) | 28 | -7.5 [-10.0, -6.0] | 3.0 [1.5, 5.9] | 22.9 [19.6, 26.1] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -8.0 [-10.0, -6.0] | 3.0 [1.5, 5.9] | 31.6 [27.9, 35.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | +0.0 [-2.0, +2.0] | 5.2 [3.0, 5.9] | 27.5 [25.1, 30.0] |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Per-beat median (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Bayesian fusion, 12SL-trained (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet reimplementation (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet, ecg-kit 1.0 (original MATLAB code) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | NeuroKit2 0.3.0 ecg_delineate, dwt | 0 | – | – | – |
| Rhythm and pacing | all scored records | 90 | Per-beat median (OSET) | 85 | +0.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 16.2 [14.4, 18.1] |
| Rhythm and pacing | all scored records | 90 | Bayesian fusion, 12SL-trained (OSET) | 85 | +0.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 16.2 [14.4, 18.1] |
| Rhythm and pacing | all scored records | 90 | wavedet reimplementation (OSET) | 85 | -7.0 [-8.0, -6.0] | 4.4 [3.0, 5.9] | 27.1 [24.2, 30.1] |
| Rhythm and pacing | all scored records | 90 | wavedet, ecg-kit 1.0 (original MATLAB code) | 86 | -7.5 [-8.0, -6.0] | 3.7 [3.0, 5.9] | 33.6 [30.9, 36.2] |
| Rhythm and pacing | all scored records | 90 | NeuroKit2 0.3.0 ecg_delineate, dwt | 86 | +0.0 [-2.0, +2.0] | 3.7 [3.0, 5.9] | 32.6 [30.3, 35.0] |
| Size of the reference QT | reference QT 318–364 ms | 17 | Per-beat median (OSET) | 17 | +0.0 [-2.0, +0.0] | 3.0 [0.0, 5.9] | 12.6 [10.8, 14.5] |
| Size of the reference QT | reference QT 318–364 ms | 17 | Bayesian fusion, 12SL-trained (OSET) | 17 | +0.0 [-2.0, +0.0] | 3.0 [0.0, 5.9] | 12.6 [10.8, 14.5] |
| Size of the reference QT | reference QT 318–364 ms | 17 | wavedet reimplementation (OSET) | 16 | -6.0 [-10.0, -4.0] | 4.4 [0.0, 5.9] | 21.8 [16.3, 28.4] |
| Size of the reference QT | reference QT 318–364 ms | 17 | wavedet, ecg-kit 1.0 (original MATLAB code) | 17 | -8.0 [-8.0, -4.0] | 3.0 [0.0, 5.9] | 33.5 [26.6, 41.0] |
| Size of the reference QT | reference QT 318–364 ms | 17 | NeuroKit2 0.3.0 ecg_delineate, dwt | 17 | +1.0 [-2.0, +4.0] | 4.4 [0.0, 5.9] | 28.7 [23.4, 33.6] |
| Size of the reference QT | reference QT 364–388 ms | 16 | Per-beat median (OSET) | 16 | +0.5 [-2.0, +4.0] | 4.4 [0.0, 5.9] | 17.4 [12.8, 21.9] |
| Size of the reference QT | reference QT 364–388 ms | 16 | Bayesian fusion, 12SL-trained (OSET) | 16 | +0.5 [-2.0, +4.0] | 4.4 [0.0, 5.9] | 17.4 [12.8, 21.9] |
| Size of the reference QT | reference QT 364–388 ms | 16 | wavedet reimplementation (OSET) | 16 | -8.0 [-10.0, -6.0] | 3.0 [0.0, 8.9] | 27.4 [21.4, 32.7] |
| Size of the reference QT | reference QT 364–388 ms | 16 | wavedet, ecg-kit 1.0 (original MATLAB code) | 16 | -8.0 [-10.0, -6.0] | 3.0 [0.0, 5.9] | 30.0 [25.8, 33.9] |
| Size of the reference QT | reference QT 364–388 ms | 16 | NeuroKit2 0.3.0 ecg_delineate, dwt | 16 | +1.0 [-4.0, +2.0] | 4.4 [0.0, 5.9] | 31.2 [26.7, 36.3] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Per-beat median (OSET) | 21 | +2.0 [+0.0, +4.0] | 3.0 [3.0, 5.9] | 14.8 [12.8, 16.8] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Bayesian fusion, 12SL-trained (OSET) | 21 | +2.0 [+0.0, +4.0] | 3.0 [3.0, 5.9] | 14.8 [12.8, 16.8] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet reimplementation (OSET) | 22 | -8.0 [-9.0, -6.0] | 3.0 [0.0, 4.4] | 31.2 [25.1, 37.5] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | -8.0 [-10.0, -6.0] | 3.0 [3.0, 8.9] | 37.7 [32.5, 43.0] |
| Size of the reference QT | reference QT 388–405 ms | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | -1.0 [-2.0, +2.0] | 4.4 [0.0, 5.9] | 33.4 [28.7, 38.3] |
| Size of the reference QT | reference QT 405–418 ms | 18 | Per-beat median (OSET) | 18 | +2.0 [+0.0, +4.0] | 3.0 [1.5, 5.9] | 16.2 [13.2, 19.4] |
| Size of the reference QT | reference QT 405–418 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +2.0 [+0.0, +4.0] | 3.0 [1.5, 5.9] | 16.2 [13.2, 19.4] |
| Size of the reference QT | reference QT 405–418 ms | 18 | wavedet reimplementation (OSET) | 18 | -7.5 [-10.0, -6.0] | 3.7 [1.5, 5.9] | 23.2 [19.8, 26.2] |
| Size of the reference QT | reference QT 405–418 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | -6.0 [-8.0, -4.0] | 3.0 [1.5, 4.4] | 31.2 [25.9, 36.0] |
| Size of the reference QT | reference QT 405–418 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | +0.0 [-4.0, +2.0] | 3.0 [1.5, 5.9] | 33.8 [29.5, 37.8] |
| Size of the reference QT | reference QT 418–483 ms | 17 | Per-beat median (OSET) | 13 | +2.0 [-1.0, +4.0] | 3.0 [1.5, 8.9] | 21.4 [15.8, 27.6] |
| Size of the reference QT | reference QT 418–483 ms | 17 | Bayesian fusion, 12SL-trained (OSET) | 13 | +2.0 [-1.0, +4.0] | 3.0 [1.5, 8.9] | 21.4 [15.8, 27.6] |
| Size of the reference QT | reference QT 418–483 ms | 17 | wavedet reimplementation (OSET) | 13 | -6.0 [-15.0, -4.0] | 5.9 [1.5, 14.8] | 30.6 [22.3, 38.7] |
| Size of the reference QT | reference QT 418–483 ms | 17 | wavedet, ecg-kit 1.0 (original MATLAB code) | 13 | -6.0 [-10.0, -4.0] | 5.9 [3.0, 10.4] | 33.8 [28.2, 39.8] |
| Size of the reference QT | reference QT 418–483 ms | 17 | NeuroKit2 0.3.0 ecg_delineate, dwt | 13 | +0.0 [-4.0, +2.0] | 5.9 [1.5, 8.9] | 37.9 [31.6, 44.1] |

## P end

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 27 | +2.0 [+0.0, +4.0] | 3.0 [3.0, 5.9] | 17.3 [14.4, 21.0] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 27 | +2.0 [+0.0, +4.0] | 3.0 [3.0, 5.9] | 17.3 [14.4, 21.0] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 27 | -6.0 [-8.0, -2.0] | 5.9 [3.0, 5.9] | 19.6 [16.8, 22.5] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 27 | -6.0 [-6.0, -4.0] | 3.0 [0.0, 5.9] | 21.2 [18.4, 24.2] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 27 | +6.0 [+4.0, +6.0] | 3.0 [1.5, 4.4] | 35.3 [32.2, 38.5] |
| Heart rate | heart rate 60–100 bpm | 62 | Per-beat median (OSET) | 58 | +0.0 [-2.0, +0.0] | 3.7 [3.0, 5.9] | 16.2 [14.7, 17.8] |
| Heart rate | heart rate 60–100 bpm | 62 | Bayesian fusion, 12SL-trained (OSET) | 58 | +0.0 [-2.0, +0.0] | 3.7 [3.0, 5.9] | 16.2 [14.7, 17.8] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet reimplementation (OSET) | 58 | -6.0 [-6.0, -4.0] | 3.0 [3.0, 5.9] | 18.4 [15.9, 20.9] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 59 | -6.0 [-6.0, -4.0] | 3.0 [3.0, 5.9] | 22.1 [19.3, 24.9] |
| Heart rate | heart rate 60–100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 59 | +2.0 [+2.0, +4.0] | 3.0 [1.5, 3.0] | 31.1 [29.2, 33.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Per-beat median (OSET) | 80 | +0.0 [+0.0, +0.0] | 5.9 [3.0, 5.9] | 16.6 [15.2, 18.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Bayesian fusion, 12SL-trained (OSET) | 80 | +0.0 [+0.0, +0.0] | 5.9 [3.0, 5.9] | 16.6 [15.2, 18.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet reimplementation (OSET) | 80 | -6.0 [-6.0, -4.0] | 3.7 [3.0, 5.9] | 18.3 [16.6, 20.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 81 | -6.0 [-6.0, -4.0] | 3.0 [3.0, 4.4] | 21.8 [19.5, 24.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 81 | +4.0 [+2.0, +4.0] | 3.0 [3.0, 4.4] | 32.5 [30.7, 34.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Per-beat median (OSET) | 5 | +2.0 [-3.0, +4.0] | 3.0 [0.0, 3.0] | 15.2 [8.8, 21.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Bayesian fusion, 12SL-trained (OSET) | 5 | +2.0 [-3.0, +4.0] | 3.0 [0.0, 3.0] | 15.2 [8.8, 21.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet reimplementation (OSET) | 5 | -4.0 [-6.0, +0.0] | 3.0 [0.0, 4.4] | 22.1 [12.4, 31.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet, ecg-kit 1.0 (original MATLAB code) | 5 | -5.0 [-6.0, +0.0] | 1.5 [0.0, 3.0] | 22.4 [14.8, 29.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | NeuroKit2 0.3.0 ecg_delineate, dwt | 5 | +4.0 [+2.0, +7.0] | 3.0 [0.0, 3.0] | 28.6 [23.5, 32.8] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | Per-beat median (OSET) | 20 | +0.0 [-2.0, +2.0] | 3.7 [1.5, 8.9] | 20.7 [16.6, 25.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +0.0 [-2.0, +2.0] | 3.7 [1.5, 8.9] | 20.7 [16.6, 25.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | wavedet reimplementation (OSET) | 20 | -6.5 [-9.0, -4.0] | 4.4 [1.5, 7.4] | 23.6 [19.8, 27.4] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -5.0 [-6.0, -4.0] | 3.0 [2.9, 5.9] | 23.8 [20.0, 27.7] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +4.0 [+2.0, +4.0] | 3.0 [1.5, 5.9] | 34.3 [29.7, 39.0] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Per-beat median (OSET) | 49 | +0.0 [-3.0, +0.0] | 4.4 [3.0, 5.9] | 17.5 [15.4, 19.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Bayesian fusion, 12SL-trained (OSET) | 49 | +0.0 [-3.0, +0.0] | 4.4 [3.0, 5.9] | 17.5 [15.4, 19.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet reimplementation (OSET) | 49 | -6.0 [-8.0, -6.0] | 3.0 [3.0, 5.9] | 20.6 [17.7, 23.5] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet, ecg-kit 1.0 (original MATLAB code) | 50 | -6.0 [-8.0, -5.0] | 3.0 [3.0, 5.9] | 24.0 [20.8, 27.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | NeuroKit2 0.3.0 ecg_delineate, dwt | 50 | +2.5 [+2.0, +4.0] | 2.2 [1.5, 3.0] | 33.9 [31.6, 36.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | Per-beat median (OSET) | 28 | +2.0 [+0.0, +4.0] | 4.4 [3.0, 5.9] | 14.1 [12.7, 15.5] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +2.0 [+0.0, +4.0] | 4.4 [3.0, 5.9] | 14.1 [12.7, 15.5] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | wavedet reimplementation (OSET) | 28 | -4.0 [-6.0, -2.0] | 4.4 [3.0, 5.9] | 14.7 [13.1, 16.6] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -6.0 [-6.0, -4.0] | 3.0 [0.0, 5.9] | 18.0 [16.2, 19.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | +4.0 [+2.0, +6.0] | 3.7 [3.0, 5.9] | 29.7 [27.3, 32.3] |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Per-beat median (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Bayesian fusion, 12SL-trained (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet reimplementation (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet, ecg-kit 1.0 (original MATLAB code) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | NeuroKit2 0.3.0 ecg_delineate, dwt | 0 | – | – | – |
| Rhythm and pacing | all scored records | 90 | Per-beat median (OSET) | 85 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 16.5 [15.1, 18.0] |
| Rhythm and pacing | all scored records | 90 | Bayesian fusion, 12SL-trained (OSET) | 85 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 16.5 [15.1, 18.0] |
| Rhythm and pacing | all scored records | 90 | wavedet reimplementation (OSET) | 85 | -6.0 [-6.0, -4.0] | 3.0 [3.0, 5.9] | 18.7 [16.8, 20.7] |
| Rhythm and pacing | all scored records | 90 | wavedet, ecg-kit 1.0 (original MATLAB code) | 86 | -6.0 [-6.0, -4.0] | 3.0 [3.0, 4.4] | 21.9 [19.7, 24.1] |
| Rhythm and pacing | all scored records | 90 | NeuroKit2 0.3.0 ecg_delineate, dwt | 86 | +4.0 [+2.0, +4.0] | 3.0 [3.0, 4.4] | 32.2 [30.5, 34.0] |
| Size of the reference QT | reference QT 318–364 ms | 17 | Per-beat median (OSET) | 17 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 5.9] | 14.6 [12.4, 16.5] |
| Size of the reference QT | reference QT 318–364 ms | 17 | Bayesian fusion, 12SL-trained (OSET) | 17 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 5.9] | 14.6 [12.4, 16.5] |
| Size of the reference QT | reference QT 318–364 ms | 17 | wavedet reimplementation (OSET) | 16 | -3.0 [-6.0, +0.0] | 4.4 [0.0, 4.4] | 14.2 [12.8, 15.4] |
| Size of the reference QT | reference QT 318–364 ms | 17 | wavedet, ecg-kit 1.0 (original MATLAB code) | 17 | -4.0 [-6.0, -2.0] | 3.0 [0.0, 5.9] | 19.6 [14.9, 25.8] |
| Size of the reference QT | reference QT 318–364 ms | 17 | NeuroKit2 0.3.0 ecg_delineate, dwt | 17 | +4.0 [+4.0, +6.0] | 3.0 [0.0, 3.0] | 29.0 [26.2, 31.9] |
| Size of the reference QT | reference QT 364–388 ms | 16 | Per-beat median (OSET) | 16 | -1.0 [-4.0, +2.0] | 4.4 [0.0, 5.9] | 15.8 [12.7, 18.7] |
| Size of the reference QT | reference QT 364–388 ms | 16 | Bayesian fusion, 12SL-trained (OSET) | 16 | -1.0 [-4.0, +2.0] | 4.4 [0.0, 5.9] | 15.8 [12.7, 18.7] |
| Size of the reference QT | reference QT 364–388 ms | 16 | wavedet reimplementation (OSET) | 16 | -6.0 [-8.0, -4.0] | 3.0 [0.0, 5.9] | 20.1 [14.6, 25.7] |
| Size of the reference QT | reference QT 364–388 ms | 16 | wavedet, ecg-kit 1.0 (original MATLAB code) | 16 | -6.0 [-8.0, -4.0] | 3.0 [0.0, 5.9] | 21.0 [17.0, 24.9] |
| Size of the reference QT | reference QT 364–388 ms | 16 | NeuroKit2 0.3.0 ecg_delineate, dwt | 16 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 5.9] | 30.0 [27.3, 32.5] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Per-beat median (OSET) | 21 | +0.0 [+0.0, +4.0] | 4.4 [0.0, 7.4] | 16.4 [14.3, 18.6] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Bayesian fusion, 12SL-trained (OSET) | 21 | +0.0 [+0.0, +4.0] | 4.4 [0.0, 7.4] | 16.4 [14.3, 18.6] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet reimplementation (OSET) | 22 | -5.0 [-8.0, -2.0] | 4.4 [3.0, 5.9] | 19.8 [16.1, 23.5] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | -5.0 [-8.0, -4.0] | 4.4 [3.0, 5.9] | 25.0 [20.2, 29.6] |
| Size of the reference QT | reference QT 388–405 ms | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | +4.0 [+2.0, +4.0] | 3.0 [3.0, 5.9] | 32.1 [28.8, 35.3] |
| Size of the reference QT | reference QT 405–418 ms | 18 | Per-beat median (OSET) | 18 | +0.0 [-4.0, +2.0] | 4.4 [0.0, 5.9] | 16.9 [13.6, 21.0] |
| Size of the reference QT | reference QT 405–418 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +0.0 [-4.0, +2.0] | 4.4 [0.0, 5.9] | 16.9 [13.6, 21.0] |
| Size of the reference QT | reference QT 405–418 ms | 18 | wavedet reimplementation (OSET) | 18 | -6.0 [-8.0, -4.0] | 3.0 [1.5, 8.9] | 18.3 [14.4, 22.6] |
| Size of the reference QT | reference QT 405–418 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | -6.0 [-8.0, -4.0] | 3.0 [0.0, 7.4] | 20.2 [16.2, 24.1] |
| Size of the reference QT | reference QT 405–418 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | +4.0 [+2.0, +6.0] | 3.0 [0.0, 4.4] | 32.7 [28.9, 36.5] |
| Size of the reference QT | reference QT 418–483 ms | 17 | Per-beat median (OSET) | 13 | -4.0 [-6.0, +0.0] | 5.9 [3.0, 10.4] | 19.7 [15.2, 25.1] |
| Size of the reference QT | reference QT 418–483 ms | 17 | Bayesian fusion, 12SL-trained (OSET) | 13 | -4.0 [-6.0, +0.0] | 5.9 [3.0, 10.4] | 19.7 [15.2, 25.1] |
| Size of the reference QT | reference QT 418–483 ms | 17 | wavedet reimplementation (OSET) | 13 | -8.0 [-10.0, -7.0] | 3.0 [0.0, 8.9] | 21.4 [17.7, 25.4] |
| Size of the reference QT | reference QT 418–483 ms | 17 | wavedet, ecg-kit 1.0 (original MATLAB code) | 13 | -6.0 [-10.0, -6.0] | 3.0 [0.0, 5.9] | 22.8 [19.4, 26.2] |
| Size of the reference QT | reference QT 418–483 ms | 17 | NeuroKit2 0.3.0 ecg_delineate, dwt | 13 | -2.0 [-5.0, +4.0] | 8.9 [0.0, 13.3] | 39.6 [34.3, 44.5] |

## QRS onset

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | +0.0 [+0.0, +2.0] | 3.0 [0.0, 3.0] | 12.5 [7.7, 18.6] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +0.0 [+0.0, +2.0] | 3.0 [0.0, 3.0] | 12.5 [7.7, 18.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | +3.5 [+2.0, +4.0] | 3.7 [1.5, 5.9] | 11.8 [9.0, 15.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | +4.0 [+2.0, +4.0] | 3.0 [3.0, 5.9] | 13.2 [10.4, 16.9] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | -71.0 [-82.0, -56.0] | 22.2 [10.4, 41.5] | 80.9 [76.0, 85.9] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | +2.0 [+0.0, +3.0] | 5.9 [3.0, 5.9] | 12.8 [10.5, 15.3] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | +2.0 [+0.0, +3.0] | 5.9 [3.0, 5.9] | 12.9 [10.5, 15.3] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | +4.0 [+3.0, +6.0] | 5.9 [3.0, 7.4] | 13.2 [11.8, 14.6] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | +4.0 [+2.0, +6.0] | 5.9 [3.0, 5.9] | 15.8 [13.9, 17.9] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | -48.0 [-54.0, -36.0] | 38.5 [25.2, 44.5] | 73.0 [70.0, 75.7] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +6.0 | – | 11.6 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | +6.0 | – | 11.6 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | +6.0 | – | 12.1 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | +6.0 | – | 17.4 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -78.0 | – | 83.5 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 13.2 [10.5, 15.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 13.2 [10.6, 15.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | +4.0 [+3.0, +5.0] | 4.4 [3.0, 5.9] | 12.9 [11.4, 14.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | +4.0 [+2.0, +6.0] | 5.9 [3.0, 5.9] | 15.0 [13.3, 16.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | -52.5 [-64.0, -44.0] | 34.8 [26.7, 46.0] | 75.3 [72.6, 78.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | +2.5 [-2.0, +6.0] | 4.4 [0.0, 5.9] | 9.2 [7.5, 11.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | +2.5 [-2.0, +6.0] | 4.4 [0.0, 5.9] | 9.2 [7.5, 11.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | +7.0 [+0.0, +10.0] | 7.4 [0.0, 8.9] | 12.4 [9.9, 14.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | +6.0 [+0.0, +8.0] | 5.9 [0.0, 5.9] | 17.5 [11.9, 23.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | -49.5 [-76.0, -48.0] | 36.3 [0.0, 44.5] | 72.8 [64.3, 79.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Per-beat median (OSET) | 23 | +2.0 [+0.0, +4.0] | 5.9 [3.0, 5.9] | 9.8 [8.5, 11.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Bayesian fusion, 12SL-trained (OSET) | 23 | +2.0 [+0.0, +4.0] | 5.9 [3.0, 5.9] | 9.8 [8.5, 11.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet reimplementation (OSET) | 23 | +2.0 [+0.0, +6.0] | 3.0 [1.5, 7.4] | 10.6 [9.2, 12.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet, ecg-kit 1.0 (original MATLAB code) | 23 | +2.0 [+0.0, +6.0] | 3.0 [3.0, 7.4] | 14.8 [11.4, 18.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | NeuroKit2 0.3.0 ecg_delineate, dwt | 23 | -66.0 [-74.0, -43.7] | 31.1 [11.9, 69.7] | 76.3 [70.4, 82.5] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | +2.0 [+2.0, +4.0] | 4.4 [3.0, 5.9] | 15.1 [12.1, 18.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | +2.0 [+2.0, +4.0] | 4.4 [3.0, 5.9] | 15.1 [12.1, 18.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | +5.0 [+4.0, +6.0] | 4.4 [3.0, 5.9] | 14.4 [12.7, 16.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | +5.0 [+4.0, +8.0] | 4.4 [3.0, 5.9] | 16.6 [14.6, 18.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | -48.0 [-59.0, -36.0] | 43.0 [26.7, 48.9] | 73.9 [70.2, 77.6] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Per-beat median (OSET) | 29 | +0.0 [+0.0, +2.0] | 3.0 [1.5, 4.4] | 8.0 [7.2, 8.7] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Bayesian fusion, 12SL-trained (OSET) | 29 | +0.0 [+0.0, +2.0] | 3.0 [1.5, 4.4] | 8.0 [7.2, 8.7] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet reimplementation (OSET) | 29 | +4.0 [+2.0, +6.0] | 4.4 [3.0, 5.9] | 10.3 [9.2, 11.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet, ecg-kit 1.0 (original MATLAB code) | 29 | +4.0 [+2.0, +6.0] | 3.0 [3.0, 5.9] | 11.2 [10.3, 12.1] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | NeuroKit2 0.3.0 ecg_delineate, dwt | 29 | -62.0 [-70.0, -45.0] | 23.7 [11.9, 41.5] | 76.4 [72.2, 80.4] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | +4.0 [-18.0, +6.0] | 4.4 [0.0, 14.8] | 17.1 [10.3, 24.2] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | +4.0 [-20.0, +6.0] | 4.4 [0.0, 14.8] | 17.1 [10.3, 24.4] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | +7.0 [-2.0, +12.0] | 7.4 [0.0, 14.8] | 16.6 [12.9, 20.6] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | +6.0 [-2.0, +10.0] | 7.4 [0.0, 14.8] | 23.4 [17.7, 28.9] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -45.0 [-74.0, -18.0] | 40.0 [3.0, 62.3] | 72.2 [61.0, 79.1] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | -26.0 [-43.0, -18.0] | 13.3 [0.0, 38.5] | 37.8 [29.7, 44.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | -26.0 [-43.0, -20.0] | 13.3 [0.0, 38.5] | 37.9 [29.9, 44.3] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | -12.0 [-30.0, +6.0] | 26.7 [0.0, 28.2] | 28.6 [22.5, 33.7] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | -12.0 [-28.0, +0.0] | 17.8 [0.0, 28.2] | 33.2 [28.3, 37.6] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | -48.0 [-51.0, -30.0] | 11.9 [0.0, 17.8] | 63.6 [58.5, 69.0] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 12.8 [10.5, 15.2] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 12.8 [10.5, 15.2] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | +4.0 [+3.0, +6.0] | 5.9 [3.0, 5.9] | 12.9 [11.6, 14.3] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | +4.0 [+2.0, +6.0] | 5.9 [3.0, 5.9] | 15.3 [13.6, 17.1] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -51.0 [-64.0, -45.0] | 37.1 [25.2, 46.0] | 75.0 [72.5, 77.6] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Per-beat median (OSET) | 20 | +2.0 [+0.0, +3.0] | 3.0 [1.5, 5.9] | 9.3 [8.1, 10.4] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +2.0 [+0.0, +3.0] | 3.0 [1.5, 5.9] | 9.3 [8.1, 10.4] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet reimplementation (OSET) | 20 | +4.5 [+2.0, +6.0] | 4.4 [1.5, 5.9] | 10.5 [9.3, 11.7] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +4.0 [+2.0, +6.0] | 5.9 [3.0, 5.9] | 14.9 [11.7, 18.6] |
| Size of the reference QT | reference QT 318–364 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -52.5 [-72.0, -36.0] | 30.4 [11.9, 41.5] | 72.7 [68.4, 77.0] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Per-beat median (OSET) | 18 | +0.0 [-1.0, +4.0] | 3.0 [0.0, 5.9] | 10.3 [8.2, 13.0] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +0.0 [-1.0, +4.0] | 3.0 [0.0, 5.9] | 10.4 [8.2, 13.1] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet reimplementation (OSET) | 18 | +3.0 [+2.0, +6.0] | 4.4 [1.5, 7.4] | 12.3 [10.3, 14.2] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | +4.0 [+2.0, +6.0] | 4.4 [1.5, 5.9] | 13.5 [11.3, 15.9] |
| Size of the reference QT | reference QT 364–388 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | -67.5 [-76.0, -48.0] | 25.9 [5.9, 38.6] | 77.1 [71.8, 81.8] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Per-beat median (OSET) | 22 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 5.9] | 9.8 [8.3, 11.2] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Bayesian fusion, 12SL-trained (OSET) | 22 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 5.9] | 9.8 [8.3, 11.2] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet reimplementation (OSET) | 22 | +4.0 [+2.0, +6.0] | 5.2 [2.9, 5.9] | 11.7 [9.9, 13.4] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | +4.0 [+2.0, +6.0] | 4.4 [3.0, 5.9] | 13.5 [11.6, 15.2] |
| Size of the reference QT | reference QT 388–405 ms | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | -49.0 [-68.0, -22.0] | 43.7 [14.8, 60.8] | 74.1 [68.4, 79.9] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Per-beat median (OSET) | 20 | +1.0 [+0.0, +2.0] | 1.5 [0.0, 5.9] | 9.8 [8.7, 10.9] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +1.0 [+0.0, +2.0] | 1.5 [0.0, 5.9] | 9.8 [8.7, 10.9] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet reimplementation (OSET) | 20 | +6.0 [+2.0, +8.0] | 3.0 [0.0, 5.9] | 12.2 [11.0, 13.5] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +7.0 [+3.0, +8.0] | 2.2 [0.0, 5.9] | 13.1 [11.9, 14.4] |
| Size of the reference QT | reference QT 405–418 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -43.0 [-78.0, -18.0] | 46.7 [17.8, 63.8] | 76.0 [69.3, 82.5] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Per-beat median (OSET) | 20 | +1.0 [-4.0, +4.0] | 7.4 [3.0, 23.7] | 22.1 [14.4, 28.6] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +1.0 [-4.0, +4.0] | 7.4 [3.0, 23.7] | 22.1 [14.4, 28.7] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet reimplementation (OSET) | 20 | +3.0 [+1.0, +4.0] | 4.4 [1.5, 11.9] | 17.6 [12.6, 22.3] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +2.0 [+0.0, +4.0] | 3.0 [3.0, 14.8] | 21.0 [15.2, 26.2] |
| Size of the reference QT | reference QT 418–483 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -50.5 [-66.0, -40.0] | 26.7 [8.9, 47.4] | 77.0 [69.3, 84.2] |

## QRS end

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 10.8 [9.5, 12.2] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 10.8 [9.5, 12.2] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | -1.0 [-4.0, +2.0] | 4.4 [3.0, 8.9] | 13.7 [11.9, 15.4] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -1.5 [-4.0, +2.0] | 5.2 [3.0, 8.9] | 15.1 [13.0, 17.2] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | +6.0 [+2.0, +9.0] | 5.9 [3.0, 8.9] | 28.6 [25.1, 32.0] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | +0.0 [+0.0, +0.0] | 3.0 [3.0, 3.0] | 11.9 [10.3, 13.6] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | +0.0 [+0.0, +0.0] | 3.0 [3.0, 3.0] | 11.8 [10.2, 13.5] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | -2.0 [-4.0, +0.0] | 5.9 [3.0, 5.9] | 15.0 [13.5, 16.8] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | +0.0 [-2.0, +0.0] | 5.9 [3.0, 5.9] | 16.3 [14.9, 17.7] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | +2.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 20.9 [19.3, 22.6] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +2.0 | – | 12.5 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | +2.0 | – | 12.5 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | +0.0 | – | 12.0 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | +0.0 | – | 13.1 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -6.0 | – | 20.5 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | +0.0 [+0.0, +1.0] | 3.0 [3.0, 3.0] | 11.5 [10.2, 12.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | +0.0 [+0.0, +1.0] | 3.0 [3.0, 3.0] | 11.4 [10.2, 12.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | -2.0 [-4.0, +0.0] | 5.9 [3.0, 5.9] | 14.8 [13.4, 16.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | -1.5 [-2.0, +0.0] | 5.2 [3.0, 5.9] | 16.0 [14.8, 17.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | +2.0 [+2.0, +4.0] | 5.9 [3.0, 7.4] | 23.2 [21.4, 25.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 3.0] | 12.9 [8.9, 16.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | +2.0 [+0.0, +4.0] | 3.0 [0.0, 3.0] | 12.9 [8.9, 16.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | +1.0 [-8.0, +4.0] | 3.0 [0.0, 8.9] | 14.0 [10.4, 17.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | +0.0 [-8.0, +4.0] | 4.4 [0.0, 5.9] | 16.0 [12.3, 19.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | +1.0 [-4.0, +8.0] | 8.9 [0.0, 8.9] | 19.1 [16.8, 21.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Per-beat median (OSET) | 23 | +2.0 [+0.0, +2.0] | 3.0 [1.5, 4.4] | 11.6 [9.1, 13.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Bayesian fusion, 12SL-trained (OSET) | 23 | +2.0 [+0.0, +2.0] | 3.0 [1.5, 4.4] | 11.6 [9.1, 13.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet reimplementation (OSET) | 23 | +0.0 [-4.0, +2.0] | 3.0 [1.5, 5.9] | 16.3 [13.8, 19.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet, ecg-kit 1.0 (original MATLAB code) | 23 | +0.0 [-2.0, +2.0] | 3.0 [0.0, 5.9] | 17.3 [14.5, 20.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | NeuroKit2 0.3.0 ecg_delineate, dwt | 23 | +2.0 [-4.0, +2.0] | 5.9 [3.0, 8.9] | 24.6 [20.5, 28.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | +0.0 [-2.0, +0.0] | 3.0 [1.5, 3.0] | 12.8 [11.3, 14.7] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | +0.0 [-2.0, +0.0] | 3.0 [1.5, 3.0] | 12.7 [11.2, 14.5] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | -3.0 [-4.0, -2.0] | 5.2 [3.0, 7.4] | 16.4 [14.8, 18.2] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | -2.0 [-5.0, +0.0] | 5.9 [3.0, 7.4] | 17.6 [16.3, 19.1] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | +0.0 [-2.0, +2.0] | 5.9 [3.0, 5.9] | 24.1 [22.4, 25.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Per-beat median (OSET) | 29 | +0.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 9.1 [8.3, 9.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Bayesian fusion, 12SL-trained (OSET) | 29 | +0.0 [+0.0, +2.0] | 3.0 [3.0, 5.9] | 9.1 [8.3, 9.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet reimplementation (OSET) | 29 | +0.0 [-4.0, +2.0] | 5.9 [3.0, 8.9] | 10.9 [9.9, 11.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet, ecg-kit 1.0 (original MATLAB code) | 29 | +0.0 [-4.0, +2.0] | 5.9 [3.0, 8.9] | 12.1 [11.1, 13.1] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | NeuroKit2 0.3.0 ecg_delineate, dwt | 29 | +6.0 [+4.0, +8.0] | 3.0 [3.0, 5.9] | 20.6 [16.9, 24.6] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | +2.0 [-2.0, +6.0] | 5.9 [0.0, 8.9] | 13.9 [10.4, 17.0] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | +2.0 [-2.0, +6.0] | 5.9 [0.0, 8.9] | 13.6 [10.0, 16.7] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | -1.0 [-6.0, +2.0] | 5.2 [0.0, 7.4] | 17.1 [12.6, 21.9] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | +0.0 [-4.0, +2.0] | 4.4 [0.0, 5.9] | 18.9 [14.4, 23.4] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | +0.0 [-15.0, +4.0] | 5.9 [0.0, 13.4] | 24.3 [21.0, 27.8] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | +6.0 [+4.0, +10.0] | 3.0 [0.0, 8.9] | 21.8 [13.6, 29.7] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | +6.0 [+4.0, +10.0] | 3.0 [0.0, 8.9] | 20.8 [12.4, 29.1] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | +4.0 [-2.0, +4.0] | 3.0 [0.0, 5.9] | 20.9 [12.9, 29.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | +2.0 [-4.0, +4.0] | 3.0 [0.0, 5.9] | 17.5 [13.3, 21.5] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | -4.0 [-14.0, +2.0] | 8.9 [0.0, 13.3] | 25.9 [21.2, 30.9] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | +0.0 [+0.0, +2.0] | 3.0 [3.0, 3.0] | 11.6 [10.5, 13.0] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | +0.0 [+0.0, +2.0] | 3.0 [3.0, 3.0] | 11.6 [10.4, 12.9] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | -2.0 [-4.0, +0.0] | 5.9 [3.0, 5.9] | 14.7 [13.5, 16.1] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | -0.5 [-2.0, +0.0] | 5.2 [3.0, 5.9] | 16.0 [14.8, 17.2] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | +2.0 [+2.0, +4.0] | 5.9 [3.0, 7.4] | 22.8 [21.1, 24.4] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Per-beat median (OSET) | 20 | +0.0 [+0.0, +2.0] | 3.0 [0.0, 3.0] | 11.3 [9.1, 13.5] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +0.0 [+0.0, +2.0] | 3.0 [0.0, 3.0] | 11.3 [9.1, 13.5] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet reimplementation (OSET) | 20 | -1.5 [-4.0, +0.0] | 5.2 [1.5, 8.9] | 14.0 [12.2, 15.8] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +0.0 [-6.0, +0.0] | 5.9 [0.0, 8.9] | 16.2 [13.7, 18.9] |
| Size of the reference QT | reference QT 318–364 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +2.0 [+0.0, +4.0] | 3.0 [1.5, 5.9] | 17.4 [15.0, 19.6] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Per-beat median (OSET) | 18 | +0.0 [-2.0, +2.0] | 4.4 [0.0, 7.4] | 10.1 [8.5, 11.8] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +0.0 [-2.0, +2.0] | 4.4 [0.0, 7.4] | 9.9 [8.5, 11.2] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet reimplementation (OSET) | 18 | +0.0 [-4.0, +2.0] | 5.2 [1.5, 7.4] | 12.1 [10.1, 14.0] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | +0.5 [-6.0, +2.0] | 5.2 [1.5, 8.9] | 13.1 [11.4, 14.8] |
| Size of the reference QT | reference QT 364–388 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | +4.0 [-2.0, +4.0] | 5.9 [0.0, 8.9] | 18.6 [16.4, 20.9] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Per-beat median (OSET) | 22 | +0.0 [-2.0, +1.0] | 3.0 [0.0, 3.0] | 10.5 [9.1, 11.8] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Bayesian fusion, 12SL-trained (OSET) | 22 | +0.0 [-2.0, +1.0] | 3.0 [0.0, 3.0] | 10.5 [9.1, 11.8] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet reimplementation (OSET) | 22 | -4.0 [-4.0, -1.0] | 4.4 [0.0, 5.9] | 15.1 [12.9, 17.9] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | -2.0 [-5.0, +0.0] | 3.0 [1.5, 5.9] | 17.1 [14.8, 19.6] |
| Size of the reference QT | reference QT 388–405 ms | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | +3.0 [+2.0, +4.0] | 4.4 [3.0, 8.9] | 23.0 [20.3, 25.7] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Per-beat median (OSET) | 20 | +0.0 [-2.0, +0.0] | 3.0 [1.5, 4.4] | 11.0 [9.6, 12.6] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +0.0 [-2.0, +0.0] | 3.0 [1.5, 4.4] | 11.0 [9.6, 12.6] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet reimplementation (OSET) | 20 | -4.0 [-10.0, +0.0] | 8.9 [3.0, 10.4] | 15.2 [12.0, 18.7] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -4.0 [-10.0, +0.0] | 8.9 [3.0, 11.9] | 16.6 [13.4, 19.8] |
| Size of the reference QT | reference QT 405–418 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +2.0 [-2.0, +6.0] | 8.2 [3.0, 11.9] | 26.9 [23.0, 30.9] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Per-beat median (OSET) | 20 | +2.0 [-2.0, +4.0] | 5.9 [0.0, 5.9] | 15.2 [11.1, 19.9] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +2.0 [-2.0, +4.0] | 5.9 [0.0, 5.9] | 15.0 [10.9, 19.6] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet reimplementation (OSET) | 20 | +0.0 [-4.0, +2.0] | 5.9 [3.0, 8.9] | 16.9 [13.2, 21.0] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +1.0 [-4.0, +2.0] | 3.7 [0.0, 8.9] | 16.4 [14.2, 18.5] |
| Size of the reference QT | reference QT 418–483 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +0.0 [-4.0, +2.0] | 5.9 [3.0, 8.9] | 28.3 [24.3, 32.6] |

## T end

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | +0.5 [-2.0, +2.0] | 3.7 [1.5, 5.9] | 19.6 [17.1, 22.0] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +0.5 [-2.0, +2.0] | 3.7 [1.5, 5.9] | 19.6 [17.1, 22.0] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | +2.0 [-2.0, +4.0] | 5.9 [3.0, 5.9] | 21.2 [17.8, 24.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | +1.5 [+0.0, +4.0] | 5.2 [3.0, 5.9] | 24.6 [21.0, 28.0] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | -8.0 [-10.0, -5.0] | 5.9 [3.0, 8.9] | 38.9 [34.0, 44.0] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | +0.0 [-2.0, +2.0] | 5.9 [3.0, 5.9] | 22.5 [19.0, 26.0] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | +0.0 [-2.0, +2.0] | 5.9 [3.0, 5.9] | 22.5 [18.9, 25.9] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | +0.0 [-2.0, +2.0] | 4.4 [3.0, 5.9] | 24.3 [20.2, 28.5] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | +0.0 [-2.0, +4.0] | 5.9 [3.0, 5.9] | 30.2 [26.4, 34.0] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | -10.0 [-12.0, -10.0] | 5.9 [3.0, 8.9] | 40.4 [36.2, 44.9] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +12.0 | – | 32.3 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | +12.0 | – | 32.3 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | +10.0 | – | 30.0 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | +4.0 | – | 35.4 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -74.0 | – | 88.5 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | +0.0 [-1.0, +2.0] | 4.4 [3.0, 5.9] | 21.5 [18.4, 24.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | +0.0 [-1.0, +2.0] | 4.4 [3.0, 5.9] | 21.4 [18.4, 24.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | +1.0 [-1.0, +2.0] | 4.4 [3.0, 5.9] | 23.1 [19.5, 26.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 28.9 [25.4, 32.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | -10.0 [-10.0, -8.0] | 6.7 [5.9, 8.9] | 40.0 [36.2, 43.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | -1.0 [-2.0, +12.0] | 3.0 [0.0, 8.9] | 26.0 [16.6, 33.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | -1.0 [-2.0, +12.0] | 3.0 [0.0, 8.9] | 26.0 [16.6, 33.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | +1.0 [-2.0, +10.0] | 5.9 [0.0, 11.9] | 28.5 [21.4, 34.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | +5.0 [+0.0, +8.0] | 4.4 [0.0, 5.9] | 30.5 [23.0, 37.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | -12.0 [-16.0, -11.0] | 3.7 [0.0, 14.8] | 47.3 [33.0, 62.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Per-beat median (OSET) | 23 | +0.0 [-2.0, +2.0] | 3.0 [3.0, 8.9] | 25.1 [18.9, 30.5] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Bayesian fusion, 12SL-trained (OSET) | 23 | +0.0 [-2.0, +2.0] | 3.0 [3.0, 8.9] | 25.1 [18.9, 30.5] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet reimplementation (OSET) | 23 | +0.0 [-2.0, +2.0] | 3.0 [1.5, 5.9] | 23.5 [18.8, 27.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet, ecg-kit 1.0 (original MATLAB code) | 23 | +0.0 [-2.0, +4.0] | 5.9 [3.0, 8.9] | 29.6 [24.2, 34.8] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | NeuroKit2 0.3.0 ecg_delineate, dwt | 23 | -10.0 [-12.0, -5.0] | 8.9 [3.0, 10.4] | 35.8 [31.9, 40.6] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | +1.0 [+0.0, +2.0] | 4.4 [3.0, 7.4] | 23.6 [20.3, 26.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | +1.0 [+0.0, +2.0] | 4.4 [3.0, 7.4] | 23.5 [20.2, 26.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | +2.0 [+0.0, +4.0] | 5.9 [3.0, 5.9] | 24.5 [21.0, 28.2] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | +0.5 [+0.0, +4.0] | 5.2 [3.0, 7.4] | 30.8 [27.4, 34.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | -9.0 [-10.0, -6.0] | 8.9 [5.9, 11.9] | 43.5 [39.0, 48.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Per-beat median (OSET) | 29 | -1.0 [-2.0, +1.0] | 3.0 [1.5, 5.9] | 19.2 [13.3, 25.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Bayesian fusion, 12SL-trained (OSET) | 29 | -1.0 [-2.0, +1.0] | 3.0 [1.5, 5.9] | 19.2 [13.3, 25.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet reimplementation (OSET) | 29 | -1.0 [-2.0, +4.0] | 3.0 [1.5, 7.4] | 23.1 [15.9, 30.7] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet, ecg-kit 1.0 (original MATLAB code) | 29 | +0.0 [-2.0, +4.0] | 5.9 [3.0, 5.9] | 25.3 [18.6, 31.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | NeuroKit2 0.3.0 ecg_delineate, dwt | 29 | -12.0 [-12.0, -9.0] | 3.0 [0.0, 5.9] | 36.5 [29.9, 43.8] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | +2.0 [-10.0, +4.0] | 9.6 [0.0, 14.8] | 33.4 [27.1, 38.5] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | +2.0 [-10.0, +4.0] | 9.6 [0.0, 14.8] | 33.3 [26.6, 38.4] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | +1.0 [-4.0, +8.0] | 5.9 [0.0, 11.9] | 32.5 [26.9, 37.8] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | +2.0 [-2.0, +8.0] | 5.9 [0.0, 8.9] | 42.5 [34.4, 51.9] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -11.0 [-74.0, -1.0] | 15.6 [0.0, 31.1] | 58.0 [45.4, 72.4] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | +4.0 [-3.0, +8.0] | 5.9 [0.0, 8.9] | 22.8 [16.7, 28.5] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | +4.0 [-3.0, +8.0] | 5.9 [0.0, 8.9] | 21.8 [15.5, 27.9] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | +4.0 [+0.0, +6.0] | 3.0 [0.0, 5.9] | 24.2 [18.4, 29.7] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | +0.0 [-3.0, +6.0] | 5.9 [0.0, 14.8] | 35.8 [26.9, 46.7] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | +0.0 [-10.0, +3.0] | 4.4 [0.0, 8.9] | 49.7 [39.1, 64.1] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | +0.0 [-2.0, +2.0] | 4.4 [3.0, 5.9] | 22.0 [19.2, 24.8] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | +0.0 [-2.0, +2.0] | 4.4 [3.0, 5.9] | 22.0 [19.2, 24.7] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | +1.0 [-1.0, +2.0] | 4.4 [3.0, 5.9] | 23.7 [20.6, 26.9] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | +0.0 [+0.0, +4.0] | 5.9 [3.0, 5.9] | 29.1 [26.1, 32.2] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -10.0 [-12.0, -8.0] | 6.7 [5.9, 8.9] | 40.9 [37.2, 44.7] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Per-beat median (OSET) | 20 | +0.0 [-4.0, +6.0] | 5.9 [0.0, 8.9] | 18.3 [13.8, 23.1] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +0.0 [-4.0, +6.0] | 5.9 [0.0, 8.9] | 18.3 [13.8, 23.1] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet reimplementation (OSET) | 20 | +0.0 [-2.0, +4.0] | 4.4 [1.5, 7.4] | 21.0 [17.1, 25.2] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +0.0 [-2.0, +4.0] | 3.0 [0.0, 5.9] | 23.5 [19.5, 27.2] |
| Size of the reference QT | reference QT 318–364 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -11.5 [-12.0, -8.0] | 4.4 [1.5, 11.9] | 36.0 [29.4, 44.5] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Per-beat median (OSET) | 18 | +1.5 [-1.0, +4.0] | 3.7 [1.5, 5.9] | 17.6 [12.5, 23.3] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +1.5 [-1.0, +4.0] | 3.7 [1.5, 5.9] | 17.5 [12.3, 23.2] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet reimplementation (OSET) | 18 | +2.0 [-1.0, +4.0] | 4.4 [1.5, 7.4] | 18.0 [11.6, 23.7] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | +3.0 [-2.0, +6.0] | 7.4 [3.0, 8.9] | 23.9 [18.4, 29.3] |
| Size of the reference QT | reference QT 364–388 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | -10.0 [-12.0, -6.0] | 5.9 [0.0, 5.9] | 38.6 [31.0, 45.9] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Per-beat median (OSET) | 22 | -2.0 [-4.0, +2.0] | 5.2 [3.0, 7.4] | 21.0 [14.4, 28.1] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Bayesian fusion, 12SL-trained (OSET) | 22 | -2.0 [-4.0, +2.0] | 5.2 [3.0, 7.4] | 21.0 [14.4, 28.1] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet reimplementation (OSET) | 22 | +0.0 [-2.0, +4.0] | 5.9 [3.0, 8.9] | 24.1 [15.5, 33.3] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | +0.0 [-2.0, +4.0] | 5.9 [3.0, 5.9] | 29.4 [22.1, 36.5] |
| Size of the reference QT | reference QT 388–405 ms | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | -9.5 [-15.0, -8.0] | 8.2 [4.4, 11.9] | 41.3 [32.0, 50.0] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Per-beat median (OSET) | 20 | +0.0 [-2.0, +1.0] | 3.0 [1.5, 4.4] | 24.2 [19.4, 29.6] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +0.0 [-2.0, +1.0] | 3.0 [1.5, 4.4] | 24.2 [19.4, 29.6] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet reimplementation (OSET) | 20 | +1.0 [-2.0, +2.0] | 4.4 [0.0, 5.9] | 28.4 [20.7, 36.4] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +0.0 [-2.0, +2.0] | 3.0 [1.5, 6.0] | 31.2 [24.6, 38.0] |
| Size of the reference QT | reference QT 405–418 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -10.0 [-12.0, -6.0] | 6.7 [1.5, 8.9] | 39.2 [34.2, 44.4] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Per-beat median (OSET) | 20 | +1.0 [-3.0, +2.0] | 4.4 [3.0, 10.4] | 29.5 [22.2, 35.9] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +1.0 [-3.0, +2.0] | 4.4 [3.0, 10.4] | 29.4 [22.1, 35.8] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet reimplementation (OSET) | 20 | +2.0 [-2.0, +4.0] | 5.9 [1.5, 5.9] | 27.2 [22.3, 32.1] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +4.0 [-2.0, +4.0] | 5.9 [1.5, 8.9] | 37.8 [30.1, 45.3] |
| Size of the reference QT | reference QT 418–483 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -8.0 [-12.0, -2.0] | 8.9 [3.0, 17.8] | 51.3 [41.9, 60.6] |

## QT interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | +0.0 [-5.0, +2.0] | 6.7 [3.0, 8.9] | 23.9 [20.3, 28.2] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +0.0 [-5.0, +2.0] | 6.7 [3.0, 8.9] | 23.9 [20.3, 28.2] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | -3.0 [-6.0, +0.0] | 4.4 [3.0, 7.4] | 25.1 [21.6, 28.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -2.0 [-4.0, +0.0] | 3.0 [1.5, 8.9] | 28.7 [25.0, 32.2] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | +57.5 [+36.0, +64.0] | 31.1 [11.9, 47.4] | 71.4 [65.9, 77.1] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | -4.0 [-4.0, +0.0] | 5.9 [5.9, 8.9] | 26.5 [22.6, 30.1] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | -4.0 [-4.0, +0.0] | 5.9 [5.9, 8.9] | 26.5 [22.6, 30.1] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | -4.0 [-5.0, -2.0] | 5.9 [4.4, 8.9] | 27.7 [23.7, 31.9] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | -2.0 [-4.0, -1.0] | 5.9 [4.4, 8.9] | 33.3 [29.7, 37.0] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | +24.0 [+16.0, +32.0] | 29.7 [19.3, 35.6] | 68.5 [64.9, 72.0] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +4.0 | – | 33.1 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | +4.0 | – | 33.1 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | +3.0 | – | 31.1 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | -3.0 | – | 39.3 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -26.0 | – | 60.3 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | -2.0 [-4.0, +0.0] | 5.9 [5.9, 8.9] | 25.7 [22.4, 29.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | -2.0 [-4.0, +0.0] | 5.9 [5.9, 8.9] | 25.7 [22.4, 29.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | -4.0 [-4.0, -2.0] | 5.9 [4.4, 7.4] | 27.0 [23.4, 30.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | -2.0 [-4.0, -1.0] | 5.9 [3.0, 8.9] | 32.2 [29.0, 35.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | +31.0 [+22.0, +40.0] | 34.1 [23.7, 38.5] | 69.2 [66.0, 72.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | +0.0 [-6.0, +4.0] | 5.9 [0.0, 11.9] | 28.0 [18.5, 35.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | +0.0 [-6.0, +4.0] | 5.9 [0.0, 11.9] | 28.0 [18.5, 35.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | -4.0 [-7.0, +3.0] | 4.4 [0.0, 8.9] | 28.4 [22.9, 32.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | -2.0 [-3.0, +4.0] | 3.7 [0.0, 8.9] | 33.8 [25.9, 40.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | +19.0 [-26.0, +44.0] | 32.6 [0.0, 53.4] | 68.4 [58.5, 76.4] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Per-beat median (OSET) | 23 | -4.0 [-6.0, +2.0] | 8.9 [3.0, 8.9] | 26.4 [20.6, 31.7] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | Bayesian fusion, 12SL-trained (OSET) | 23 | -4.0 [-6.0, +2.0] | 8.9 [3.0, 8.9] | 26.4 [20.6, 31.7] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet reimplementation (OSET) | 23 | -4.0 [-4.0, -1.0] | 4.4 [3.0, 5.9] | 26.3 [21.4, 30.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | wavedet, ecg-kit 1.0 (original MATLAB code) | 23 | -2.0 [-4.0, -2.0] | 3.0 [3.0, 7.4] | 32.9 [27.5, 37.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 23 | NeuroKit2 0.3.0 ecg_delineate, dwt | 23 | +40.0 [+6.0, +58.0] | 32.6 [20.8, 60.8] | 71.8 [65.7, 78.2] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | -4.0 [-6.0, +0.0] | 8.9 [5.9, 8.9] | 28.5 [24.9, 32.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | -4.0 [-6.0, +0.0] | 8.9 [5.9, 8.9] | 28.5 [24.9, 32.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | -4.0 [-6.0, -2.0] | 5.9 [3.0, 8.9] | 28.8 [25.3, 32.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | -2.0 [-4.0, -1.0] | 5.9 [4.4, 8.9] | 34.5 [31.2, 37.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | +24.0 [+16.0, +39.0] | 31.9 [19.3, 41.5] | 71.3 [67.1, 75.6] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Per-beat median (OSET) | 29 | -2.0 [-4.0, +0.0] | 3.0 [3.0, 8.9] | 21.6 [15.6, 27.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | Bayesian fusion, 12SL-trained (OSET) | 29 | -2.0 [-4.0, +0.0] | 3.0 [3.0, 8.9] | 21.6 [15.6, 27.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet reimplementation (OSET) | 29 | -2.0 [-5.0, +0.0] | 5.9 [3.0, 10.4] | 25.2 [18.6, 33.0] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | wavedet, ecg-kit 1.0 (original MATLAB code) | 29 | -2.0 [-4.0, +0.0] | 5.9 [1.5, 8.9] | 27.8 [21.3, 34.6] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 29 | NeuroKit2 0.3.0 ecg_delineate, dwt | 29 | +33.0 [+16.0, +57.0] | 35.6 [14.8, 41.5] | 64.8 [59.9, 69.7] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | -5.0 [-14.0, +14.0] | 13.3 [0.0, 29.7] | 37.2 [31.2, 42.5] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | -5.0 [-14.0, +14.0] | 13.3 [0.0, 29.7] | 37.2 [31.2, 42.5] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | -8.0 [-13.0, +3.0] | 6.7 [0.0, 13.3] | 34.6 [30.3, 40.7] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | -0.5 [-12.0, +8.0] | 11.9 [0.0, 14.8] | 46.7 [40.7, 53.9] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -1.0 [-36.0, +24.0] | 43.0 [0.0, 43.0] | 76.7 [69.3, 81.8] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | +32.0 [+20.0, +36.0] | 11.9 [0.0, 26.7] | 45.4 [37.5, 51.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | +32.0 [+20.0, +36.0] | 11.9 [0.0, 26.7] | 45.4 [37.5, 51.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | +12.0 [-9.0, +31.0] | 28.2 [0.0, 31.1] | 38.1 [32.1, 43.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | +13.0 [+8.0, +25.0] | 7.4 [0.0, 25.2] | 46.7 [39.4, 54.6] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | +24.0 [+4.0, +59.0] | 29.7 [0.0, 80.1] | 74.2 [62.8, 87.2] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | -2.0 [-4.0, +0.0] | 5.9 [5.9, 8.9] | 26.0 [23.1, 28.9] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | -2.0 [-4.0, +0.0] | 5.9 [5.9, 8.9] | 26.0 [23.1, 28.9] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | -4.0 [-4.0, -2.0] | 5.9 [4.4, 7.4] | 27.2 [24.1, 30.3] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | -2.0 [-4.0, -1.0] | 5.9 [3.0, 8.9] | 32.4 [29.6, 35.3] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | +29.0 [+20.0, +39.0] | 34.1 [23.7, 38.5] | 69.1 [66.1, 72.2] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Per-beat median (OSET) | 20 | -2.0 [-6.0, +1.0] | 5.9 [3.0, 5.9] | 20.3 [16.3, 24.8] |
| Size of the reference QT | reference QT 318–364 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -2.0 [-6.0, +1.0] | 5.9 [3.0, 5.9] | 20.3 [16.3, 24.8] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet reimplementation (OSET) | 20 | -4.0 [-6.0, -2.0] | 3.7 [1.5, 5.9] | 22.3 [19.1, 25.7] |
| Size of the reference QT | reference QT 318–364 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -2.0 [-6.0, -2.0] | 3.0 [0.0, 5.9] | 26.5 [21.7, 31.2] |
| Size of the reference QT | reference QT 318–364 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +27.0 [+6.0, +44.0] | 31.9 [10.4, 38.5] | 63.4 [57.6, 69.0] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Per-beat median (OSET) | 18 | +0.5 [-4.0, +4.0] | 6.7 [0.0, 8.9] | 20.7 [15.5, 26.5] |
| Size of the reference QT | reference QT 364–388 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +0.5 [-4.0, +4.0] | 6.7 [0.0, 8.9] | 20.7 [15.5, 26.5] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet reimplementation (OSET) | 18 | -2.0 [-6.0, +0.0] | 6.7 [3.0, 8.9] | 20.6 [16.0, 24.9] |
| Size of the reference QT | reference QT 364–388 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | +0.0 [-4.0, +2.0] | 5.9 [1.5, 7.4] | 26.7 [21.6, 31.3] |
| Size of the reference QT | reference QT 364–388 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | +39.0 [+20.0, +57.0] | 31.1 [10.4, 44.5] | 71.2 [65.9, 76.1] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Per-beat median (OSET) | 22 | -5.0 [-8.0, -2.0] | 7.4 [3.0, 8.9] | 24.1 [17.7, 31.0] |
| Size of the reference QT | reference QT 388–405 ms | 22 | Bayesian fusion, 12SL-trained (OSET) | 22 | -5.0 [-8.0, -2.0] | 7.4 [3.0, 8.9] | 24.1 [17.7, 31.0] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet reimplementation (OSET) | 22 | -4.0 [-6.0, -2.0] | 5.9 [3.0, 8.9] | 27.3 [19.1, 36.5] |
| Size of the reference QT | reference QT 388–405 ms | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | -4.0 [-6.0, -2.0] | 5.2 [3.0, 7.4] | 32.7 [26.0, 40.0] |
| Size of the reference QT | reference QT 388–405 ms | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | +19.5 [+14.0, +26.0] | 18.5 [7.4, 34.1] | 65.8 [58.3, 73.7] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Per-beat median (OSET) | 20 | -3.0 [-6.0, +0.0] | 4.4 [0.0, 8.9] | 27.0 [22.0, 33.0] |
| Size of the reference QT | reference QT 405–418 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -3.0 [-6.0, +0.0] | 4.4 [0.0, 8.9] | 27.0 [22.0, 33.0] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet reimplementation (OSET) | 20 | -4.5 [-8.0, +0.0] | 8.2 [3.0, 10.4] | 31.8 [24.3, 39.7] |
| Size of the reference QT | reference QT 405–418 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -3.0 [-8.0, +0.0] | 7.4 [3.0, 11.9] | 34.2 [28.3, 40.3] |
| Size of the reference QT | reference QT 405–418 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +51.5 [+13.0, +60.0] | 37.1 [8.9, 59.3] | 71.7 [66.0, 77.9] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Per-beat median (OSET) | 20 | +0.0 [-8.0, +6.0] | 13.3 [5.9, 35.6] | 37.7 [30.3, 44.3] |
| Size of the reference QT | reference QT 418–483 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +0.0 [-8.0, +6.0] | 13.3 [5.9, 35.6] | 37.7 [30.3, 44.3] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet reimplementation (OSET) | 20 | -4.0 [-8.0, +0.0] | 8.2 [3.0, 14.8] | 34.1 [28.5, 39.4] |
| Size of the reference QT | reference QT 418–483 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -1.5 [-6.0, +4.0] | 8.9 [4.4, 14.8] | 42.3 [35.7, 48.6] |
| Size of the reference QT | reference QT 418–483 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +27.0 [+14.0, +50.0] | 34.1 [11.9, 62.3] | 79.5 [74.1, 85.5] |

**Figure.** The QT error against the size of the reference QT: the records in 5 equal-count bins of their reference QT (x: the bin's median), per main method the robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT](figures/strata_qt.png)

LaTeX: [strata.tex](strata.tex).
