# ECG electrode swap detection (under development)

Detection and correction of swapped ECG electrodes by covariance matching (Python; author: Reza
Sameni):

- `ecg_lead_lagged_cov`: normalized, symmetrized lagged covariance matrices of the leads of an ECG;
- `ecg_lead_swap_correct`: maps the lagged covariances of a record and of a template of correctly
  recorded ECGs to the electrodes (with the toolbox function `ecg_electrode_to_lead_matrix`), scores
  every electrode permutation (3! for the limb leads, 9! with the precordial leads) by the correlation
  of the permuted covariances with the template, and recomputes the leads from the best permutation.

The algorithm is exact on synthetic leads (the smoke test: every simulated swap is found and
corrected when the template comes from records with the same lead statistics). It is not part of the
toolbox because it needs a **population template**, which OSET does not have:

- `datasets/sample-data` holds six 12-lead records (`ecg_0006`: PTB-XL; `ecg_0007` to `ecg_0011`: PTB,
  two pairs of them from the same recording). With a template averaged over the other subjects'
  records (0.5-40 Hz band-pass; lags 0, 10, 20 and 40 ms), the identity was the best permutation of
  only three of the six correctly recorded 12-lead ECGs (`ecg_0006` and `ecg_0007` were "corrected"
  wrongly; with the limb leads alone, three of six again). The result does not depend on the simulated
  swap: the search returns the same electrode assignment for a record and for any swapped copy of it,
  so a record is handled correctly for every swap or for none;
- the detection rate, the false-correction rate on correctly recorded ECGs (abnormal axes,
  dextrocardia) and a threshold on the score margin between the best permutation and the identity
  have to be measured on a large database of 12-lead ECGs.

To move it to the toolbox: build the template from a large 12-lead database (by-patient split), report
the detection and false-correction rates on held-out records for the common swaps (RA/LA, RA/LL, LA/LL,
adjacent precordial electrodes), add the decision rule on the score margin, distribute the template
with its sampling frequency, filter and lags, port the functions to MATLAB, and add the unit tests,
the parity cases and an example on the 12-lead sample records.

Smoke test: `python -m pytest test_ecg_lead_swap_unit.py` from this folder.
