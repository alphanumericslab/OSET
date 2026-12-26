"""
qt_params_gaus_fit - Q- and T-wave parameters and QT interval of every beat by fitting sums of Gaussian
kernels to the Q and T segments.

Revision History:
    2021: First release (MATLAB qtParamsGausFit)
    2026: Renamed to qt_params_gaus_fit; Python implementation (scipy.optimize.least_squares replaces lsqnonlin;
        the lsqnonlin options input of the MATLAB version is not available)
    2026: Help: the unbounded automatic Gaussian fits are documented (negative widths swap the
        wave boundaries; the QTs are not range-checked); kept unbounded
    2026 (v5.1.0): Help: a single value of rpeaks is always the heart rate (a single R-peak is given as a binary
        vector); the pointers to a file outside the toolbox are removed

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port

Reference:
    Fattahi, Davood, and Reza Sameni. "Cramer-Rao Lower Bounds of Model-Based
    Electrocardiogram Parameter Estimation." IEEE Transactions on Signal Processing 70
    (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.ecg.delineation._qt_params import PARAMETERS_DOC, qt_params_engine


def qt_params_gaus_fit(ecg, fs, rpeaks=None, p0=None, soi=None, lb=None, ub=None, beta=None, pr_mu=None, pr_cov=None,
                       var_noise=None):
    """Fit Gaussian kernels to the Q and T segments of every beat.

    Each beat is modeled, around its R-peak, by a sum of Gaussian kernels
    a * exp(-(t - c)^2 / (2 b^2)) on two segments of interest: one before the R-peak that
    contains the Q wave and one after it that contains the T wave. The kernel parameters
    (amplitude a, width b, center c, with times in seconds relative to the R-peak) are
    estimated by nonlinear least squares (gaus_fit, scipy.optimize.least_squares), or by
    maximum a posteriori estimation when a Gaussian prior of the parameters is given, for
    every beat and channel. A Gaussian kernel holds about 99.7% of its mass within three
    widths of its center, so the wave onset is the center - beta * width of the first kernel
    and the wave offset the center + beta * width of the last kernel (default beta = 3). The
    QT interval is the T-wave offset minus the Q-wave onset. Without initial values, one
    kernel per segment is started at the segment extremum.

    The kernels are fitted to the raw Q and T segments, so the ECG should be
    baseline-corrected; qt_params_gaus_fit_cl first removes the isoelectric (Q) and ST (T)
    levels of each beat. The model and the Cramer-Rao bounds of its parameters are studied in
    Fattahi and Sameni (2022).

    """
    # The raw-segment variant (corrected_levels = False) of the shared engine
    return qt_params_engine(False, ecg, fs, rpeaks, p0, soi, lb, ub, beta, pr_mu, pr_cov, var_noise)


qt_params_gaus_fit.__doc__ += PARAMETERS_DOC
