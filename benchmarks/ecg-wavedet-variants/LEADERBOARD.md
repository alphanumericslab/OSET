# Leaderboard: Wavedet variants

OSET's wavedet reimplementation against the original ecg-kit 1.0 wavedet on the same beats and references (paired, from a run of the fiducial-point benchmarks): accuracy and agreement.

Rankings are given per reference and never merged into one score. References in order: the cardiologists' annotations, then GE 12SL and Uni-G (each apart); no other algorithm is used as a reference. Each entry links to the benchmark's newest report and states the data use of its numbers (tuning, validation on records seen during development, validation on records not seen, or test). Per item: the value with its 95 % record-bootstrap interval, the robust bias with its interval, the robust SD, the Se within the CSE tolerance and the records / reference beats; never the RMS alone. A value is bold only when its paired 95 % interval against the reference row excludes 0 after Holm adjustment within its table (no minimal relevant difference; the floors are descriptive); ties and overlaps are not bold, and tuning data never is. The statistics are defined in benchmarks/PROTOCOL.md.

## Models

Every model is an OSET tool (marked "(OSET)") or an external comparison method (marked "external, not OSET", benchmark-only, never a reference); its function (an OSET one linked to its Python source and MATLAB twin) and keyword arguments are those of config/methods.json, as the benchmark code calls them (benchmarks/README.md, "Models and the functions they call").

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| wavedet reimplementation (OSET) | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_wavedet`](../../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `fiducial_source='wavedet'` | implementations |
| wavedet, ecg-kit 1.0 (original MATLAB code) | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](../common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: none (the signal as recorded); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | implementations |
| wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](../common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: median baseline removed (baseline_sliding_window, 200 then 600 ms); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | implementations |

## [OSET wavedet against the original ecg-kit wavedet](implementations/results/LATEST/report.md)

OSET 37980e6+dirty, 2026-12-25.

Data use: validation (LUDB and QTDB seen during development; PTB-XL fold 9 not seen); test (PTB-XL fold 10).

- Against the original ecg-kit wavedet (as recorded), on validation, OSET's RMS is lower on 8, higher on 0 and tied on 18 of 26 measures; on the unseen test set, OSET's RMS is lower on 0, higher on 0 and tied on 8 of 8 measures.
