function [gauss_params, varargout] = qt_params_gaus_fit_cl(ecg, fs, varargin)
% qt_params_gaus_fit_cl - Q/T-wave Gaussian parameters and QT interval of every beat, with level-corrected segments.
%
%   Model-based QT measurement (Fattahi and Sameni 2022): in every beat and
%   channel, a sum of G Gaussian kernels
%       g(t) = sum_i a_i exp(-(t - c_i)^2 / (2 b_i^2))
%   (t in s from the R-peak) is fitted by least squares (gaus_fit, lsqnonlin)
%   to a segment of interest before the R-peak (Q wave) and one after it
%   (T wave). Since a Gaussian has no natural end, the wave boundaries are
%   placed beta widths from the center: onset = c - beta b and offset =
%   c + beta b of the first kernel (beta = 3 covers 99.7% of the kernel's
%   area). The QT interval is the T-wave offset minus the Q-wave onset. With
%   a prior on the kernel parameters, the fit is maximum a posteriori instead.
%
%   'Corrected levels' version of qt_params_gaus_fit: since the kernels have
%   no constant term, each segment is first referred to its local baseline:
%   the Q segment to the isoelectric level (mean of the 40 ms before it, up
%   to its first sample) and the T segment to the ST level (mean from 40 to
%   100 ms after the R-peak). With the automatic initialization, one kernel
%   is started at the segment extremum (Q: minimum; T: the larger of the
%   maximum and minimum in absolute value). Used by
%   qt_estimator_sum_of_gaussians, qt_int_gaus_fit and
%   qt_analysis_gaussian_fit.
%
% Syntax:
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs)
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs, rpeaks)
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs, rpeaks, p0, soi)
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs, rpeaks, p0, soi, lb, ub, beta)
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs, rpeaks, p0, soi, lb, ub, beta, options)
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs, rpeaks, p0, soi, lb, ub, beta, PrMu, PrCov, var_noise)
%   gauss_params = qt_params_gaus_fit_cl(ecg, fs, rpeaks, p0, soi, lb, ub, beta, PrMu, PrCov, var_noise, options)
%   [gauss_params, rpeaks, soi, wave_params, qt_int] = qt_params_gaus_fit_cl(ecg, fs, ...)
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
%   The Python version fits with scipy.optimize.least_squares (trust-region
%   reflective) instead of lsqnonlin and has no options input. Bounded,
%   Bayesian and level-corrected fits of beats that one kernel describes
%   agree within the solver tolerances; unbounded fits of segments that one
%   kernel does not describe (biphasic or flat waves, a Q segment that
%   includes the R upstroke) are ill-posed and can converge to different
%   solutions.
%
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
%   % QT interval of every beat of a lead II ECG (fs in Hz, 1-based R-peaks
%   % from a QRS detector), with the default segments and one kernel per wave:
%   [gp, rp, soi, wp, qt] = qt_params_gaus_fit_cl(ecg, fs, rpeaks);
%   qt_ms = 1000 * squeeze(qt); % QT of each beat (ms)
%
% References:
%   Fattahi D, Sameni R. Cramér-Rao lower bounds of model-based
%   electrocardiogram parameter estimation. IEEE Transactions on Signal
%   Processing 2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from qtParamsGausFit_cl (snake_case); qtParamsGausFit_cl
%       remains as a deprecated wrapper. The ECG is channels x samples (it
%       was samples x channels; the deprecated wrapper transposes). With
%       several channels, p0, lb and ub are taken column by column (the
%       whole matrix was passed to every fit); a single column of p0, lb, ub
%       or PrMu is shared by all channels. Shares its implementation with
%       qt_params_gaus_fit (private/qt_params_gaus_fit_engine).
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

% The shared engine with corrected_levels = true (level-corrected segments, first kernel's boundaries).
[gauss_params, varargout{1}, varargout{2}, varargout{3}, varargout{4}] = ...
    qt_params_gaus_fit_engine(true, ecg, fs, varargin);
end
