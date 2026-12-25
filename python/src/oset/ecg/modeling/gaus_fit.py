"""
gaus_fit - Fit a sum of Gaussian kernels to data (maximum likelihood or Bayesian).

Revision History:
    2021: First release (MATLAB GausFit).
    2026: Renamed to gaus_fit; Python port (scipy.optimize.least_squares replaces lsqnonlin).
        The prior inputs must be given together; options and the full lsqnonlin-like outputs.
    2026: A 3 x K pr_mu is read column-wise, as p0 and MATLAB PrMu(:) (it was read row-wise).

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port

Reference:
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022,
    doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import sqrtm
from scipy.optimize import least_squares

from oset.ecg.modeling.gaus_grad import gaus_grad
from oset.ecg.modeling.gaus_val import gaus_val


def gaus_fit(t, x, p0, lb=None, ub=None, pr_mu=None, pr_cov=None, pst_var=None, options=None,
             full_output=False):
    """Fit a sum of Gaussian kernels to data (maximum likelihood or Bayesian).

    Fits the model g(t) = sum_k a_k * exp(-(t - c_k)**2 / (2 * b_k**2)) of gaus_val to the
    samples x(t), for example a single ECG beat or the segment of a wave (P, QRS, T) used for
    QT-interval estimation.

    Maximum likelihood: with additive white Gaussian noise, the ML estimate is the bounded
    nonlinear least-squares solution

        min_p  sum_n (g(t_n; p) - x_n)**2,   lb <= p <= ub.

    Bayesian (maximum a posteriori): with a Gaussian prior N(pr_mu, pr_cov) on the parameters
    and noise variance pst_var, the MAP estimate minimizes

        sum_n (g(t_n; p) - x_n)**2 / pst_var + (p - pr_mu)' inv(pr_cov) (p - pr_mu),

    written as one least-squares problem by appending the whitened prior residual
    sqrtm(pr_cov) \\ (p - pr_mu) to the data residual. Both are solved by
    ``scipy.optimize.least_squares`` (trust-region-reflective, the method of MATLAB's
    lsqnonlin) with the analytic Jacobian of gaus_grad. The kernels are returned sorted by
    center.

    Parameters
    ----------
    t : array_like
        Time samples (vector; same unit as the widths and centers).
    x : array_like
        Data samples (same length as t; any amplitude unit).
    p0 : array_like
        Initial parameters, a 3 x K matrix (rows amplitude (units of x), width and center (units
        of t)) or the flat vector
        ``[a1, b1, c1, a2, b2, c2, ...]``.
    lb, ub : array_like, optional
        Lower and upper bounds of the parameters (same layout as p0). Default: unbounded.
    pr_mu : array_like, optional
        Mean of the Gaussian prior of the parameters (Bayesian fit), same layout and units as p0: a 3 x K
        matrix or the flat vector ``[a1, b1, c1, ...]`` of length 3K.
    pr_cov : array_like, optional
        Covariance matrix of the prior (3K x 3K, positive definite; products of the units of p0).
    pst_var : float, optional
        Variance of the additive observation noise ((units of x)^2). pr_mu, pr_cov and pst_var are given
        together (Bayesian fit) or not at all.
    options : dict, optional
        Keyword arguments of ``scipy.optimize.least_squares`` that replace the defaults used
        here (e.g. ``{"ftol": 1e-8, "max_nfev": 100}``); the counterpart of the MATLAB
        ``options`` input (``optimoptions`` of ``lsqnonlin``).
    full_output : bool, optional
        If True, also return the six additional outputs of the MATLAB function (the outputs
        of ``lsqnonlin``). Default False.

    Returns
    -------
    p : ndarray
        Estimated parameters (units of p0) as a flat vector ``[a1, b1, c1, ...]`` sorted by center.
    resnorm : float
        Squared 2-norm of the residual at the solution (only if ``full_output``, as the next ones).
    residual : ndarray
        Residual vector at the solution (model minus data; with the prior terms appended in
        the Bayesian fit).
    exitflag : int
        Reason the solver stopped, in the ``lsqnonlin`` convention: 1 first-order optimality
        below the tolerance, 2 change of the parameters below the tolerance, 3 change of the
        residual below the tolerance, 0 evaluation limit reached, -1 stopped on an error.
    output : dict
        ``firstorderopt``, ``iterations`` (Jacobian evaluations), ``funcCount``, ``algorithm``,
        ``message`` and ``status`` (the SciPy status code).
    lam : dict
        ``lower`` and ``upper``: Lagrange multipliers of the active bounds (gradient of the
        squared residual norm, ``2 J' f``, at the lower bounds, its negative at the upper
        bounds; zero elsewhere).
    jacobian : ndarray
        Jacobian of the residual at the solution (dense; sparse in MATLAB).

    The residual, multipliers and Jacobian follow the parameter order of ``p0`` (before the
    kernels are sorted by center), as in MATLAB.

    Notes
    -----
    MATLAB's ``lsqnonlin`` (trust-region-reflective) is replaced by
    ``scipy.optimize.least_squares`` (``'trf'``); both converge to the same least-squares
    solution within the solver tolerances on well-conditioned problems. The default tolerances
    here (``ftol = xtol = gtol = 1e-12``, at most 400 evaluations per parameter) are tighter
    than the lsqnonlin defaults, so that the solution does not depend on the stopping rule. An
    initial point outside the bounds is moved into them (as lsqnonlin does).

    References
    ----------
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022.

    Examples
    --------
    Fit one Gaussian to a noisy T wave (t in s):

    >>> import numpy as np
    >>> t = np.arange(200) / 500
    >>> x = 0.3 * np.exp(-(t - 0.2) ** 2 / (2 * 0.04 ** 2)) + 0.01 * np.random.randn(t.size)
    >>> p = gaus_fit(t, x, [0.2, 0.03, 0.18], [0, 0.005, 0], [1, 0.2, 0.4])
    """
    t = np.asarray(t, dtype=float).ravel()
    x = np.asarray(x, dtype=float).ravel()
    # A 3 x K matrix is read column-wise (one kernel per column), as MATLAB p0(:)
    p0 = np.asarray(p0, dtype=float).T.ravel() if np.ndim(p0) == 2 else np.asarray(p0, dtype=float).ravel()
    if len(p0) % 3:
        raise ValueError("Wrong number of parameters in p0!")

    def flat(v, fill):
        # Bounds in the layout of p0; missing bounds are infinite
        if v is None or np.size(v) == 0:
            return np.full(len(p0), fill)
        v = np.asarray(v, dtype=float)
        return v.T.ravel() if v.ndim == 2 else v.ravel()

    lo, hi = flat(lb, -np.inf), flat(ub, np.inf)
    p0 = np.clip(p0, lo, hi)  # lsqnonlin also moves an infeasible initial point into the bounds
    if (pr_mu is None) != (pr_cov is None) or (pr_mu is None) != (pst_var is None):
        raise ValueError("gaus_fit: give pr_mu, pr_cov and pst_var (Bayesian fit) or none of them.")
    # Residual (and Jacobian) of the chosen criterion
    if pr_mu is None:
        # Maximum likelihood: model minus data
        def fun(p):
            return gaus_val(t, p) - x

        def jac(p):
            return gaus_grad(t, p).T
    else:
        # MAP: data residual scaled by the noise standard deviation, stacked on the prior
        # residual whitened by sqrtm(pr_cov); its squared norm is twice the negative
        # log-posterior (up to constants)
        mu = flat(pr_mu, 0.0)  # same layout as p0 (a 3 x K matrix is read column-wise)
        S = np.real(sqrtm(np.atleast_2d(pr_cov)))
        S_inv = np.linalg.inv(S)
        sd = np.sqrt(pst_var)

        def fun(p):
            return np.concatenate([(gaus_val(t, p) - x) / sd, np.linalg.solve(S, p - mu)])

        def jac(p):
            return np.vstack([gaus_grad(t, p).T / sd, S_inv])
    # Defaults, replaced key by key by the user options
    settings = {"jac": jac, "bounds": (lo, hi), "method": "trf", "ftol": 1e-12, "xtol": 1e-12,
                "gtol": 1e-12, "max_nfev": 400 * len(p0)}
    settings.update(options or {})
    sol = least_squares(fun, p0, **settings)
    # Report the kernels in temporal order (ascending centers)
    p = sol.x.reshape(-1, 3).T
    p = p[:, np.argsort(p[2], kind="stable")].T.ravel()
    if not full_output:
        return p
    # lsqnonlin-like outputs: multipliers of the active bounds, exit codes and counters
    grad = 2 * sol.grad  # gradient of the squared residual norm
    lam = {"lower": np.where(sol.active_mask == -1, grad, 0.0),
           "upper": np.where(sol.active_mask == 1, -grad, 0.0)}
    exitflag = {1: 1, 2: 3, 3: 2, 4: 3, 0: 0}.get(sol.status, -1)  # SciPy status -> lsqnonlin code
    output = {"firstorderopt": sol.optimality, "iterations": sol.njev, "funcCount": sol.nfev,
              "algorithm": "trust-region-reflective", "message": sol.message, "status": sol.status}
    return p, 2 * sol.cost, sol.fun, exitflag, output, lam, np.asarray(sol.jac)
