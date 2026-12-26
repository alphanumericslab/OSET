# Separation of coupled sources (under development)

`esdas` (Python; author: Reza Sameni): separation of sources that drive each other. The sources follow
`s[k+1] = A s[k] + w[k]` with a presumed state matrix `A` whose off-diagonal entries are the couplings,
and are observed through an unknown mixing matrix in white noise of unknown spatial covariance. Coupled
sources are correlated, so independent component analysis and second-order methods such as `sobi` do
not apply. The separating matrix and the innovation variances are fitted to the lagged covariances of
the observations (lags of one sample and more, which the white noise does not affect) by nonlinear
least squares from several random initial points.

It is not part of the toolbox because:

- the criterion is nonconvex: the result depends on the random initial points (`n_init`, `seed`), and
  an isolated two-source feedback loop has a second solution with the same fit;
- the method has no published reference against which the implementation can be checked, and it is
  tested on simulated sources only (no sample record of `datasets/sample-data` has known coupled
  sources);
- it needs the state matrix of the sources, couplings included, which is rarely known; how the result
  degrades when the presumed matrix is wrong has not been studied;
- there is no MATLAB version (it would need `lsqnonlin` of the Optimization Toolbox and a discrete
  Lyapunov solver).

To move it to the toolbox: study the identifiability and the sensitivity to the presumed dynamics,
compare it with `sobi` and with `state_space_identify_em` (which learns the mixing matrix of the same
model by expectation-maximization) on simulated and recorded data, make the initial points
deterministic or justify the default number of them, port it to MATLAB, and add the unit tests, the
parity case and an example.

Smoke test: `python -m pytest test_esdas_unit.py` from this folder (two simulated coupled sources on
four noisy channels).
