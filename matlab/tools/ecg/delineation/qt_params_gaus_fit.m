function [gauss_params, varargout] = qt_params_gaus_fit(ecg, fs, varargin)
% qt_params_gaus_fit - Q- and T-wave parameters and QT interval of every beat by fitting sums of
%   Gaussian kernels to the Q and T segments.
%
%   Each beat is modeled, around its R-peak, by a sum of Gaussian kernels
%   a * exp(-(t - c)^2 / (2 b^2)) on two segments of interest: one before
%   the R-peak that contains the Q wave and one after it that contains the
%   T wave. The kernel parameters (amplitude a, width b, center c, with
%   times in seconds relative to the R-peak) are estimated by nonlinear
%   least squares (gaus_fit, lsqnonlin), or by maximum a posteriori
%   estimation when a Gaussian prior of the parameters is given, for every
%   beat and channel. A Gaussian kernel holds about 99.7% of its mass within
%   three widths of its center, so the wave onset is the center - beta *
%   width of the first kernel and the wave offset the center + beta * width
%   of the last kernel (default beta = 3). The QT interval is the T-wave
%   offset minus the Q-wave onset. Without initial values, one kernel per
%   segment is started at the segment extremum.
%
%   The kernels are fitted to the raw Q and T segments, so the ECG should
%   be baseline-corrected; qt_params_gaus_fit_cl first removes the
%   isoelectric (Q) and ST (T) levels of each beat. The model and the
%   Cramer-Rao bounds of its parameters are studied in the reference below.
%
% Syntax:
%   gauss_params = qt_params_gaus_fit(ecg, fs)
%   gauss_params = qt_params_gaus_fit(ecg, fs, rpeaks)
%   gauss_params = qt_params_gaus_fit(ecg, fs, rpeaks, p0, soi)
%   gauss_params = qt_params_gaus_fit(ecg, fs, rpeaks, p0, soi, lb, ub, beta)
%   gauss_params = qt_params_gaus_fit(ecg, fs, rpeaks, p0, soi, lb, ub, beta, options)
%   gauss_params = qt_params_gaus_fit(ecg, fs, rpeaks, p0, soi, lb, ub, beta, PrMu, PrCov, var_noise)
%   gauss_params = qt_params_gaus_fit(ecg, fs, rpeaks, p0, soi, lb, ub, beta, PrMu, PrCov, var_noise, options)
%   [gauss_params, rpeaks, soi, wave_params, qt_int] = qt_params_gaus_fit(ecg, fs, ...)
%
% Inputs:
%   ecg: ECG, channels x samples (a vector is a single channel; any amplitude
%       unit).
%   fs: Sampling frequency (Hz).
%   rpeaks (optional): R-peak sample indexes, or a binary vector of the
%       record length with ones at the R-peaks, or a scalar: the average
%       heart rate (Hz) of the internal R-peak detector
%       (peak_det_amp_threshold on the channel average). Default: R-peaks
%       detected with a heart rate of 70/60 Hz. A single value is always the
%       heart rate: give a single R-peak as a binary vector.
%   p0 (optional): Initial kernel parameters, a structure with fields q and t
%       (Q and T segments). Each is a 3G x C matrix (G kernels, C channels;
%       a single column is used for every channel) with columns
%       [a1; b1; c1; a2; b2; c2; ...]: amplitudes (units of ecg), widths (s)
%       and centers (s, relative to the R-peak). Default (empty): one kernel per segment,
%       initialized at the segment extremum (Q: minimum; T: the larger of the
%       maximum and minimum in absolute value) with width 0.02 s (Q) or
%       0.05 s (T).
%   soi (optional): Segments of interest (s, relative to the R-peak), a
%       structure with fields q = [q_start, q_end] and t = [t_start, t_end],
%       or N x 2 matrices with one row per beat (N R-peaks). NaN rows skip
%       the beat. Default: q = [-0.05, -0.015], t = [0.1, 0.5].
%   lb, ub (optional): Lower and upper bounds of the kernel parameters, same
%       layout and units as p0. Default: amplitude unbounded, width >= 0.001 s, center
%       inside the segments of interest of all beats. With the automatic
%       initialization (empty p0) the default bounds are empty: the fits are
%       unbounded.
%   beta (optional): Wave boundary factor: wave onset/offset = kernel center
%       -/+ beta * kernel width (the wave width is 2 * beta * kernel width).
%       A scalar, or a structure with fields q and t. Default: 3.
%   PrMu, PrCov, var_noise (optional): Bayesian (maximum a posteriori) fit:
%       prior mean of the kernel parameters (structure with fields q and t,
%       3G x C; units of p0), prior covariance matrices (fields q and t, 3G x
%       3G x C; squared units of p0) and the variance of the additive noise
%       (scalar, (units of ecg)^2). Default: maximum
%       likelihood (least-squares) fit.
%   options (optional): Options of lsqnonlin, as a plain structure with the
%       optimoptions field names (not an optimoptions object). Default:
%       struct('SpecifyObjectiveGradient', true).
%
%   Any of rpeaks, p0, soi, lb, ub and beta can be empty ([]) to use its
%   default.
%
% Outputs:
%   gauss_params: Structure with fields q and t: the fitted kernel parameters
%       (units of p0), 3G x N x C (G kernels, N beats, C channels; NaN for the beats whose
%       segment falls outside the record).
%   rpeaks: R-peak sample indexes (row vector).
%   soi: Segments of interest, N x 2 matrices (fields q and t).
%   wave_params: Structure with fields q and t: wave onsets (row 1) and
%       offsets (row 2), s relative to the R-peak, 2 x N x C.
%   qt_int: QT interval (s), T-wave offset - Q-wave onset, 1 x N x C.
%
% Requirements:
%   Optimization Toolbox (via gaus_fit)
%
% Notes:
%   Unbounded automatic fits (kept as in the original): with the automatic initialization (empty p0) and no lb,
%   ub, the fits are unbounded. Give p0 (the default bounds then apply:
%   width >= 0.001 s, centers inside the segments of interest) or lb and ub
%   to bound them. Consequences:
%   - Negative widths: the model depends on a width b only through b^2, so a
%     fitted width can be negative; the onset and offset of that wave (c -/+
%     beta*b) are then swapped (Q onset = c - beta*b, T offset = c + beta*b)
%     and the QT is shortened. About one beat-lead in three is affected
%     (32.6% of the QTDB fits; 33.5% of LUDB: 29.3% of the Q and 5.7% of the
%     T kernels), and nothing flags them. Taking |b| afterward was measured
%     to make the QT worse (LUDB QT error 53.8 -> 60.2 ms, bias +38 -> +51
%     ms), so the sign is left as fitted.
%   - The QTs are not range-checked: they can be negative or longer than 0.7
%     s (Python, maximum likelihood: 479 negative and 720 over 0.7 s of 6230
%     QTDB QTs; 1831 and 2019 of 19069 on LUDB). Callers should screen them;
%     only qt_estimator_sum_of_gaussians does (shortest_qt, widest_qt).
%   - Bounds do not make the fits better on real data: with the bounds
%     above, the median signed QT error grows from +19.6 to +31.4 ms on QTDB
%     and from +38.0 to +54.5 ms on LUDB, and the median absolute error on
%     the same LUDB beats from 52.9 to 60.3 ms (Python, maximum likelihood,
%     QTs outside 0.2-0.6 s excluded).
%   - MATLAB (lsqnonlin) and Python (scipy.optimize.least_squares) can
%     converge to different solutions of an unbounded fit (about 40% of the
%     QTs within 0.5 ms of each other, against about 50% with the bounds).
%
% Example:
%   % QT intervals of a baseline-corrected single-lead ECG (fs in Hz, R-peak
%   % indexes rpk), with the default segments and one kernel per wave
%   [gp, rpk, soi, wp, qt] = qt_params_gaus_fit(ecg, fs, rpk);
%   plot(rpk / fs, 1000 * qt(:), '.'); xlabel('time (s)'); ylabel('QT (ms)');
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions
%   on Signal Processing 70 (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from qtParamsGausFit (qtParamsGausFit remains as a
%       deprecated wrapper). The ECG is channels x samples (it was samples x
%       channels; the deprecated wrapper transposes). Default segments of
%       interest and the expansion of a single segment to every beat added,
%       as in qt_params_gaus_fit_cl (without soi, or with a vector soi, the
%       function failed). With several channels, p0, lb, ub and PrMu are
%       taken column by column (the whole matrices were passed to every
%       fit). Shares its implementation with qt_params_gaus_fit_cl
%       (private/qt_params_gaus_fit_engine.m).
%   2026: Help: the unbounded automatic Gaussian fits are documented
%       (negative widths swap the wave boundaries; the QTs are not
%       range-checked); kept unbounded
%   2026 (v5.1.0): Help: a single value of rpeaks is always the heart rate (a
%       single R-peak is given as a binary vector); the pointers to a file
%       outside the toolbox are removed
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The raw-segment variant (corrected_levels = false) of the shared engine
[gauss_params, varargout{1}, varargout{2}, varargout{3}, varargout{4}] = ...
    qt_params_gaus_fit_engine(false, ecg, fs, varargin);
end
