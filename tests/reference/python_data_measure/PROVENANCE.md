# Provenance of the step-3a reference cases

Each file `<function>/<case>.mat` holds the call of an OSET case (args and kwargs) and the output of that call.

**Inputs.**
- The synthetic beats are stored in `synthetic_beats.mat`.
- The ecg_0006 rows are record references.
- Some args, the reference lines (`ref`) of 10 cases, come from `ecg_reference_level` inside the case.

**Calls and outputs.** `make_measure_calls.py` (OSET development tools) recorded the calls and outputs in one run, in the
reference environment: NumPy 2.2.6, SciPy 1.15.3, Python 3.10.13 on macOS 26.6.1 arm64, the interpreter of the OSET
gate. In that environment every stored call reproduces its output bitwise.

**Anchor to ecg-diagnosis.** Before an output is stored, it is checked against the output of the original
`ecg_diagnosis.measure` helpers of ecg-diagnosis 5198dbc. The originals were computed by the generator kept with the
patch series, under NumPy 2.5.5, SciPy 1.18.1 and Python 3.15.2. 464 of the 470 outputs are bitwise equal. The
other 6 agree within 1e-11 of max|expected|:
- `ecg_frontal_axis` I_aVF_800_300, I_aVF_-200_900 and I_aVF_5_-3 differ by up to 1.4e-14 deg. OSET computes the
  I/aVF axis as `atan2((2/sqrt(3)) aVF, I)`, while the original solves the general two-lead system. The two are
  equal in exact arithmetic but round differently.
- `ecg_reference_level` normal_mean_pr and qs_mean_pr differ by up to 3.6e-15 uV, and
  `ecg_qrs_wave_labels/normal_qrs_terminal` (through its `ref`) by 7.1e-15 uV. Before Python 3.12, `sum()` of floats
  is not compensated.

**Other environments.** Under NumPy 2.5.5 / SciPy 1.18.1 / Python 3.15.2, 468 of the 470 stored calls are bitwise
equal. The other 2 are the two `ecg_reference_level` means (sum()), with differences up to 3.6e-15 uV, or 1.7e-16 of
max|expected|. Under that interpreter the cases themselves record `ref` args up to 3.6e-15 uV away in 10 cases.
`python/tests/unit/test_ecg_measure_references.py` therefore compares within 1e-11 of the largest |expected| of each
array.

**Changes by design.** `rr_interval_series` rr_ratio_preceding_previous_None and rr_ratio_following_previous_None
(2026-12-22, tracker item 176): with `reference = "previous"` the previous RR interval is a reference only when both
of its beats are kept, as documented for `keep`; the original took it whatever `keep`. The two files were rewritten
with the OSET call and output and no longer agree with ecg-diagnosis (beats whose previous interval has an unkept
beat are left out).
