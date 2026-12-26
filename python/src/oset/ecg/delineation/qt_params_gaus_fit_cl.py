"""
qt_params_gaus_fit_cl - Q/T-wave Gaussian parameters and QT interval of every beat, with level-corrected
segments.

Revision History:
    2021: First release (MATLAB qtParamsGausFit_cl)
    2026: Renamed to qt_params_gaus_fit_cl; Python port (scipy.optimize.least_squares replaces lsqnonlin). The ECG
        is channels x samples; with several channels, p0, lb and ub are taken column by column, and a single column
        is shared by all channels. Shares its implementation with qt_params_gaus_fit (_qt_params).
    2026: Help: the unbounded automatic Gaussian fits are documented (negative widths swap the
        wave boundaries; the QTs are not range-checked); kept unbounded
    2026 (v5.1.0): Help: a single value of rpeaks is always the heart rate (a single R-peak is given as a binary
        vector); the pointers to a file outside the toolbox are removed

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port and update

Reference:
    Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram parameter estimation. IEEE
    Transactions on Signal Processing 2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.ecg.delineation._qt_params import PARAMETERS_DOC, qt_params_engine


def qt_params_gaus_fit_cl(ecg, fs, rpeaks=None, p0=None, soi=None, lb=None, ub=None, beta=None, pr_mu=None, pr_cov=None,
                          var_noise=None):
    """Q/T-wave Gaussian parameters and QT interval of every beat, with level-corrected segments.

    Model-based QT measurement (Fattahi and Sameni 2022): in every beat and channel, a sum of G
    Gaussian kernels g(t) = sum_i a_i exp(-(t - c_i)^2 / (2 b_i^2)) (t in s from the R-peak) is
    fitted by least squares (gaus_fit) to a segment of interest before the R-peak (Q wave) and
    one after it (T wave). Since a Gaussian has no natural end, the wave boundaries are placed
    beta widths from the center: onset = c - beta b and offset = c + beta b of the first kernel
    (beta = 3 covers 99.7% of the kernel's area). The QT interval is the T-wave offset minus
    the Q-wave onset. With a prior on the kernel parameters, the fit is maximum a posteriori
    instead.

    'Corrected levels' version of qt_params_gaus_fit: since the kernels have no constant term,
    each segment is first referred to its local baseline: the Q segment to the isoelectric
    level (mean of the 40 ms before it, up to its first sample) and the T segment to the ST
    level (mean from 40 to 100 ms after the R-peak). With the automatic initialization, one
    kernel is started at the segment extremum (Q: minimum; T: the larger of the maximum and
    minimum in absolute value). Used by qt_estimator_sum_of_gaussians, qt_int_gaus_fit
    and qt_analysis_gaussian_fit.

    The fits use scipy.optimize.least_squares (trust-region reflective) where MATLAB uses
    lsqnonlin: bounded, Bayesian and level-corrected fits of beats that one kernel describes
    agree within the solver tolerances; unbounded fits of segments that one kernel does not
    describe (biphasic or flat waves, a Q segment that includes the R upstroke) are ill-posed
    and can converge to different solutions.
    """
    # The shared engine with corrected_levels = True (level-corrected segments, first kernel's boundaries).
    return qt_params_engine(True, ecg, fs, rpeaks, p0, soi, lb, ub, beta, pr_mu, pr_cov, var_noise)


qt_params_gaus_fit_cl.__doc__ += PARAMETERS_DOC
