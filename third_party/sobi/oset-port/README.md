# SOBI: the OSET implementation (sobi)

Second-order blind identification (SOBI) of A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and
E. Moulines (IEEE Transactions on Signal Processing, 45(2), 434-444, 1997,
doi:10.1109/78.554307): whitening, then joint diagonalization of the covariances at several lags by
Jacobi rotations (J.-F. Cardoso and A. Souloumiac, 1996, doi:10.1137/S0895479893259546). An
independent implementation of the published method in MATLAB and Python, included in OSET as `sobi`;
it is not derived from `../sobi.m` (the EEGLAB file kept in the parent folder) or from another SOBI
program. The components are ranked by decreasing mean autocorrelation over the lags, with a fixed
sign convention, so that the two languages return the same components.

**Licence:** BSD 3-Clause ([LICENSE](LICENSE)), kept apart from OSET's licence.

| Language | Implementation | OSET entry point |
|---|---|---|
| MATLAB | `matlab/+oset_sobi/sobi.m` (package `oset_sobi`; `setup_oset` adds `matlab/` to the path) | `matlab/tools/bss/periodic/sobi.m` (error `OSET:missingDependency` without the package) |
| Python | `python/src/oset/_third_party/sobi/sobi.py` of the `oset` package, with a copy of [LICENSE](LICENSE): the licence is permissive, so the implementation ships with the package (no extra) | `oset.bss.periodic.sobi` (also `oset.bss.sobi`) |

The EEGLAB file `sobi.m` in the parent folder is not on the MATLAB path and no OSET function calls
it.
