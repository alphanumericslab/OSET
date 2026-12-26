"""
ecg_beat_fitter_gmm - Fit a sum of Gaussian kernels in the cardiac phase domain to an ECG beat.

Revision History:
    2026: First release (replaces the nlinfit and lsqnonlin fits of the legacy ECGBeatFitter,
        ECGBeatFitterAuto and ECGOptimizeModel; same algorithm in MATLAB and Python); info
        reports the singular value ratio of the Jacobian at the fitted parameters
        (jacobian_sv_ratio).
    2026: Phase distance fully wrapped (mod), as in ecg_gen_from_phase, which re-synthesises the
        fitted parameters; the legacy rem cut the kernels near +-pi at the phase wrap
    2026 (v5.1.0): The bounds lb and ub are accepted in any orientation (an n x 1 array failed
        with a broadcasting error); a length other than 1 or that of init_params raises a clear
        ValueError.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import wrap
from oset.ecg.modeling.ecg_gen_from_phase import ecg_gen_from_phase


def _residual_jacobian(p, x, phase, jacobian=True):
    """Residual (model - data) and its analytic Jacobian with respect to [alpha, b, theta].

    The Jacobian is len(phase) x 3L, columns ordered as p = [alpha, b, theta]. With
    g_j = exp(-dtheta_j**2 / (2 b_j**2)): dx/dalpha_j = g_j, dx/db_j = alpha_j g_j dtheta_j**2 / b_j**3
    and dx/dtheta_j = alpha_j g_j dtheta_j / b_j**2 (dtheta_j decreases with theta_j). With
    ``jacobian=False`` only the residual is computed (J is None).
    """
    L = len(p) // 3
    alpha, b, theta = p[:L], p[L:2 * L], p[2 * L:]
    model = np.zeros_like(phase)
    J = np.zeros((len(phase), 3 * L)) if jacobian else None
    for j in range(L):
        d = wrap(phase - theta[j])  # phase distance wrapped to [-pi, pi) (MATLAB mod)
        g = np.exp(-d ** 2 / (2 * b[j] ** 2))
        model = model + alpha[j] * g
        if jacobian:
            J[:, j] = g
            J[:, L + j] = alpha[j] * g * d ** 2 / b[j] ** 3
            J[:, 2 * L + j] = alpha[j] * g * d / b[j] ** 2
    return model - x, J


def ecg_beat_fitter_gmm(ecg_beat, phase, init_params, options=None):
    """Fit a sum of Gaussian kernels in the cardiac phase domain to an ECG beat.

    Least-squares fit of the phase-domain Gaussian mixture model of the ECG (the model of
    ecg_gen_from_phase and of the dynamical ECG model of McSharry et al., 2003),

        x(phase) = sum_i alpha_i * exp(-dtheta_i**2 / (2 b_i**2)),
        dtheta_i = mod(phase - theta_i + pi, 2 pi) - pi,

    where alpha_i, b_i and theta_i are the amplitude, angular width and center phase of kernel
    i. Each ECG wave (P, Q, R, S, T) is described by one or more kernels; fitting them to an
    average beat gives the parameters of synthetic ECG generators and of model-based ECG filters
    (Sameni et al., 2007).

    The fit is a Levenberg-Marquardt algorithm (Levenberg, 1944; Marquardt, 1963) with the analytic
    Jacobian of the model. At each iteration the damped normal equations (J'J + lambda D) dp = -J'r,
    with D = diag(J'J) (Marquardt's scaling), give a step that is projected onto the box [lb, ub]. A
    step is accepted only if it lowers the sum of squared errors; otherwise lambda is multiplied by
    10 (toward a short gradient step). After an accepted step lambda is divided by 10 (toward a
    Gauss-Newton step). The iterations stop on a small relative step, a small relative cost
    decrease, the iteration limit, or when no step lowers the cost (lambda >= 1e12). The MATLAB
    version is the same algorithm and gives the same parameters.

    Parameters
    ----------
    ecg_beat : array_like
        ECG beat (vector; any amplitude unit), e.g. the mean beat of avg_beat_calculator_phase_domain.
    phase : array_like
        Cardiac phase (rad, in [-pi, pi]) of each sample of the beat (same length).
    init_params : array_like
        Initial parameters [alpha_1..L, b_1..L, theta_1..L]: kernel amplitudes (units of
        ecg_beat), widths (rad) and centers (rad); length 3*L.
    options : dict, optional
        'lb', 'ub': bounds (vectors of the length of init_params, any orientation, or scalars;
        units of init_params; another length raises ValueError; default -inf, inf); 'max_iter' (200); 'tol_x' (relative step tolerance, 1e-8); 'tol_fun' (relative
        cost decrease tolerance, 1e-10). A missing key or None gives the default.

    Returns
    -------
    params : ndarray
        Fitted parameters [alpha_1..L, b_1..L, theta_1..L]: amplitudes (units of ecg_beat), widths
        (rad) and centers (rad).
    model : ndarray
        The fitted model, ecg_gen_from_phase(params, phase) (1-D; units of ecg_beat).
    error_pct : float
        Model error percentage (%), 100*mean((ecg_beat - model)**2)/mean(ecg_beat**2).
    info : dict
        'iterations', 'cost' (final sum of squared errors, (units of ecg_beat)^2), 'lambda' (final damping) and
        'jacobian_sv_ratio' (smallest over largest singular value of the Jacobian at the fitted
        parameters; 0 when the Jacobian is not finite or has more columns than rows). A ratio
        near the machine precision means the parameters are not unique (e.g. a kernel so wide
        that it is a constant).

    Notes
    -----
    - The initial parameters are first projected onto [lb, ub].
    - Only b_i**2 enters the model, so without a lower bound on the widths a kernel may end
      with a negative width (same kernel as abs(b_i)); a zero width gives a non-finite Jacobian.
    - The phase distance is fully wrapped to [-pi, pi) (MATLAB ``mod``), as in
      ecg_gen_from_phase, so the fitted model is the one ecg_gen_from_phase re-synthesises: the
      model is 2 pi-periodic in the phase, a kernel centered near +pi also covers the start of the
      beat (phase near -pi), and a center theta_i outside [-pi, pi) is the same kernel as
      theta_i + 2 pi k (k integer).

    References
    ----------
    P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
    generating synthetic electrocardiogram signals," IEEE Transactions on Biomedical
    Engineering, vol. 50, no. 3, pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.

    R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
    framework for ECG denoising," IEEE Transactions on Biomedical Engineering, vol. 54, no. 12,
    pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.

    K. Levenberg, "A method for the solution of certain non-linear problems in least squares,"
    Quarterly of Applied Mathematics, vol. 2, no. 2, pp. 164-168, 1944, doi:10.1090/qam/10666.

    D. W. Marquardt, "An algorithm for least-squares estimation of nonlinear parameters,"
    Journal of the Society for Industrial and Applied Mathematics, vol. 11, no. 2,
    pp. 431-441, 1963, doi:10.1137/0111030.

    Examples
    --------
    Fit five kernels (P, Q, R, S, T) to a synthetic beat:

    >>> import numpy as np
    >>> from oset.ecg.modeling.ecg_gen_from_phase import ecg_gen_from_phase
    >>> phase = np.linspace(-np.pi, np.pi, 500)
    >>> p_true = [0.1, -0.1, 1, -0.15, 0.3, 0.2, 0.08, 0.1, 0.08, 0.4, -1.2, -0.2, 0, 0.2, 1.6]
    >>> x = ecg_gen_from_phase(p_true, phase) + 0.01 * np.random.randn(phase.size)
    >>> p0 = [0.1, -0.1, 0.9, -0.1, 0.2, 0.25, 0.1, 0.12, 0.1, 0.35, -1.1, -0.25, 0, 0.25, 1.5]
    >>> params, model, error_pct, info = ecg_beat_fitter_gmm(x, phase, p0)
    """
    # Options and default settings
    opts = options or {}
    x = np.asarray(ecg_beat, dtype=float).ravel()
    phase = np.asarray(phase, dtype=float).ravel()
    p = np.asarray(init_params, dtype=float).ravel().copy()
    n_params = len(p)
    if n_params % 3:
        raise ValueError("init_params must have 3*L elements [alpha, b, theta].")

    def opt(name, default):
        # Option value, or the default when the key is missing or empty
        v = opts.get(name)
        return default if v is None or np.size(v) == 0 else v

    def bound(name, default):
        # Bound as n_params values: a scalar is repeated, a vector (any orientation) used as given
        v = np.asarray(opt(name, default), dtype=float).ravel()
        if v.size not in (1, n_params):
            raise ValueError(f"options['{name}'] must be a scalar or have the length of init_params ({n_params}).")
        return v * np.ones(n_params)

    lb = bound("lb", -np.inf)
    ub = bound("ub", np.inf)
    max_iter = int(opt("max_iter", 200))
    tol_x = float(opt("tol_x", 1e-8))
    tol_fun = float(opt("tol_fun", 1e-10))
    eps = np.finfo(float).eps

    # Start from the initial point projected onto the box constraints
    p = np.minimum(np.maximum(p, lb), ub)
    r, J = _residual_jacobian(p, x, phase)
    cost = float(np.sum(r ** 2))
    lam = 1e-3  # initial damping: close to a Gauss-Newton step
    it = 0
    while it < max_iter:
        it += 1
        # Normal equations; Marquardt's scaling D makes the damping invariant to the parameter
        # units (eps keeps D invertible for an inactive parameter)
        A = J.T @ J
        g = J.T @ r
        D = np.diag(np.diag(A) + eps)
        # Increase the damping until the projected step lowers the cost
        accepted = False
        while not accepted and lam < 1e12:
            dp = -np.linalg.solve(A + lam * D, g)
            p_new = np.minimum(np.maximum(p + dp, lb), ub)
            r_new, _ = _residual_jacobian(p_new, x, phase, jacobian=False)
            cost_new = float(np.sum(r_new ** 2))
            if cost_new < cost:
                accepted = True
            else:
                lam *= 10
        if not accepted:
            break  # no descent step left: local minimum within the bounds
        step = p_new - p
        decrease = cost - cost_new
        p = p_new
        r, J = _residual_jacobian(p, x, phase)
        cost = cost_new
        lam = max(lam / 10, 1e-12)  # success: move toward Gauss-Newton
        # Stop on a small relative step or a small relative cost decrease
        if np.all(np.abs(step) <= tol_x * (np.abs(p) + tol_x)) or decrease <= tol_fun * cost:
            break
    model = ecg_gen_from_phase(p, phase)
    error_pct = 100 * np.mean((x - model) ** 2) / np.mean(x ** 2)
    # Conditioning of the fit: J is the Jacobian at the fitted parameters.
    # A non-finite Jacobian (zero width) or more parameters than samples is singular.
    sv_ratio = 0.0
    if np.all(np.isfinite(J)) and J.shape[0] >= J.shape[1]:
        sv = np.linalg.svd(J, compute_uv=False)
        sv_ratio = float(sv[-1] / sv[0]) if sv[0] > 0 else 0.0
    return p, model, error_pct, {"iterations": it, "cost": cost, "lambda": lam,
                                 "jacobian_sv_ratio": sv_ratio}
