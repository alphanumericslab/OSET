"""
ecg_beat_fitter_gmm_gui - Interactive fit of a sum of Gaussian kernels (Gaussian mixture model) to an
ECG beat in the cardiac phase domain.

Revision History:
    2006: First release (MATLAB ECGBeatFitter, GUIDE figure)
    2023: Renamed from deprecated version ECGBeatFitter
    2026: Rewritten (MATLAB and Python): phase axis with the SD band, individual kernels and
        residual; kernels can be dragged, resized, deleted and placed automatically; undo; live
        report; non-interactive mode; fit by ecg_beat_fitter_gmm

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import islocalmax_prom, islocalmin_prom
from oset.ecg.modeling._beat_fitter_gui import EcgBeatFitterGui


def _extrema_phases(beat, ph):
    """Phases of the prominent extrema of the beat.

    Local maxima and minima with a prominence of at least 10% of the beat range; at most the 8
    most prominent, returned in sample order (the beat is sorted by phase, so in phase order).
    """
    min_prom = 0.1 * (np.max(beat) - np.min(beat))
    tf1, p1 = islocalmax_prom(beat, "MinProminence", min_prom)
    tf2, p2 = islocalmin_prom(beat, "MinProminence", min_prom)
    idx = np.concatenate([np.flatnonzero(tf1), np.flatnonzero(tf2)])
    prom = np.concatenate([np.asarray(p1)[tf1], np.asarray(p2)[tf2]])
    idx = np.sort(idx[np.argsort(-prom, kind="stable")[:8]])
    return ph[idx]


def ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, phase, export_name=None, title=None, options=None):
    """Interactive fit of a sum of Gaussian kernels to an ECG beat in the cardiac phase domain.

    The phase-domain model of ecg_gen_from_phase describes an ECG beat as a sum of Gaussian
    kernels, x(phase) = sum_i alpha_i * exp(-dtheta_i**2 / (2 b_i**2)), with amplitude alpha_i,
    angular width b_i and center theta_i (McSharry et al., 2003); one or more kernels per wave
    (P, Q, R, S, T). The parameters obtained here drive synthetic ECG generators and model-based
    ECG filters (Sameni et al., 2007). The user places initial kernels on the mean beat, and a
    least-squares fit (ecg_beat_fitter_gmm, Levenberg-Marquardt) refines all of them; a good
    initialization avoids the local minima of this non-convex fit.

    The window shows the beat (and its +/-SD band) against the cardiac phase, the kernels, the
    model and the residual:

    - left click on the beat: add a kernel at that phase
    - drag a kernel marker: move its center (horizontal) and amplitude (vertical)
    - scroll over a kernel marker: make it wider (scroll down) or narrower (scroll up)
    - right click on a kernel marker: delete it
    - Auto: automatic placement and fit (ecg_beat_fitter_gmm_auto_segments)
    - Optimize (key O): least-squares fit of all kernels (ecg_beat_fitter_gmm)
    - Undo (U or Backspace), Reset (R), Export (Enter), Cancel (Esc or closing the window)

    Parameters
    ----------
    ecg_mean : array_like
        Mean ECG beat (vector; any amplitude unit), e.g. from avg_beat_calculator_phase_domain.
    ecg_sd : array_like or None
        Standard deviation of the beat (same length and units as ecg_mean), or None.
    phase : array_like
        Cardiac phase (rad, in [-pi, pi]) of each sample of the beat.
    export_name : str, optional
        Unused (the MATLAB version also assigns the result to this workspace variable).
    title : str, optional
        Title of the plot. Default 'Mean ECG beat'.
    options : dict, optional
        'init_phases': initial kernel centers (rad; amplitude = the beat, width 0.04 rad), or
        'extrema': the prominent extrema of the beat (prominence >= 10% of its range; at most the
        8 most prominent);
        'init_params': initial parameters [alpha, b, theta]: amplitudes (units of ecg_mean), widths
        (rad) and centers (rad) (overrides init_phases);
        'interactive': open the window and wait for Export or Cancel (default True; the
        window needs an interactive matplotlib backend, otherwise the function runs
        non-interactively); 'optimize': fit the initial kernels in non-interactive mode
        (default True); 'show': draw the final result in non-interactive mode (default False);
        'return_gui': return the EcgBeatFitterGui object instead of waiting (for notebooks
        with an interactive backend such as ipympl: read gui.result() after clicking Export).

    Returns
    -------
    params : ndarray or None
        Parameters [alpha_1..L, b_1..L, theta_1..L]: kernel amplitudes (units of ecg_mean), widths
        (rad) and centers (rad); None if cancelled.
    model : ndarray or None
        Model of the beat, ecg_gen_from_phase(params, phase), in the sample order and units of
        ecg_mean (1-D); None if cancelled.
    error_pct : float or None
        Model error percentage (%), 100*mean((ecg_mean - model)**2)/mean(ecg_mean**2); None if
        cancelled.

    With ``options['return_gui']``, the EcgBeatFitterGui object is returned instead.

    Notes
    -----
    - The samples are sorted by phase for display and fitting; the model is returned in the
      original sample order.
    - The fit (Optimize) bounds the widths to [1e-3, pi] rad and the centers to [-pi, pi]; the
      amplitudes are free. Scrolling keeps a width of at least 1e-3 rad. Auto replaces all
      kernels by the result of ecg_beat_fitter_gmm_auto_segments (default settings).
    - A new kernel starts with a width of 0.04 rad and the beat amplitude at its phase (linear
      interpolation, extrapolated outside the phase range).
    - Unlike MATLAB, nothing is assigned to a workspace variable (export_name is ignored).

    References
    ----------
    P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
    generating synthetic electrocardiogram signals," IEEE Transactions on Biomedical
    Engineering, vol. 50, no. 3, pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.

    R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
    framework for ECG denoising," IEEE Transactions on Biomedical Engineering, vol. 54, no. 12,
    pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.

    Examples
    --------
    Non-interactive fit of a mean beat ``mn`` with phase ``ph`` (e.g. from
    avg_beat_calculator_phase_domain), starting from its prominent extrema:

    >>> params, model, error_pct = ecg_beat_fitter_gmm_gui(  # doctest: +SKIP
    ...     mn, sd, ph, options={"init_phases": "extrema", "interactive": False})
    """
    # Kernel state from init_params or init_phases (not undoable)
    opts = options or {}
    gui = EcgBeatFitterGui(ecg_mean, ecg_sd, phase, title)
    if opts.get("init_params") is not None and np.size(opts["init_params"]):
        gui._set_params(opts["init_params"])
    elif opts.get("init_phases") is not None and np.size(opts["init_phases"]):
        phases = opts["init_phases"]
        if isinstance(phases, str):
            if phases.lower() != "extrema":
                raise ValueError(f"Unknown init_phases '{phases}' (use phases or 'extrema').")
            phases = _extrema_phases(gui.beat, gui.ph)
        for th in np.ravel(phases):
            gui.add_kernel(float(th))
        gui.history = []
    interactive = opts.get("interactive", True)
    # The window needs an interactive matplotlib backend; otherwise fall back to the
    # non-interactive mode with a warning
    backend = matplotlib.get_backend().lower()
    backend_interactive = backend not in ("agg", "pdf", "svg", "ps", "cairo", "template") and "inline" not in backend
    if opts.get("return_gui"):
        gui.show(interactive=True)
        return gui
    if interactive and not backend_interactive:
        warnings.warn("The matplotlib backend is not interactive: fitting the initial kernels without the "
                      "window (options['interactive'] = False).", stacklevel=2)
        interactive = False
    # Non-interactive mode: fit the initial kernels and return
    if not interactive:
        if opts.get("optimize", True) and len(gui.K):
            gui.optimize()
        if opts.get("show", False):
            gui.show(interactive=False)
        return gui.result()
    # Interactive mode: block until the window is closed by Export, Cancel or the user
    gui.show(interactive=True)
    plt.show(block=True)
    if not gui.exported:
        return None, None, None
    return gui.result()
