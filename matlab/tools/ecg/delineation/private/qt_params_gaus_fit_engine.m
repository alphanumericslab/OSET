function [gauss_params, rpeaks, soi, wave_params, qt_int] = qt_params_gaus_fit_engine(corrected_levels, ecg, fs, args, rpeaks_are_indexes)
% qt_params_gaus_fit_engine - Shared implementation of qt_params_gaus_fit and qt_params_gaus_fit_cl.
%
%   In every beat and channel, a sum of Gaussian kernels
%   a * exp(-(t - c)^2 / (2 b^2)) (t in s from the R-peak) is fitted by
%   gaus_fit (least squares, or maximum a posteriori with a Gaussian prior)
%   to a segment of interest before the R-peak (Q wave) and one after it
%   (T wave). The wave boundaries are the kernel center -/+ beta widths and
%   the QT interval is the T-wave offset minus the Q-wave onset (Fattahi and
%   Sameni 2022). The two public functions differ only in corrected_levels:
%   the kernels have no constant term, so qt_params_gaus_fit_cl first refers
%   each segment to its local baseline (the Q segment to the mean of the
%   40 ms before it, the T segment to the ST level, the mean from 40 to
%   100 ms after the R-peak) and takes both boundaries of a wave from its
%   first kernel, as the original qtParamsGausFit_cl did; qt_params_gaus_fit
%   fits the raw segments and takes the offset from the last kernel, as the
%   original qtParamsGausFit did.
%
% Syntax:
%   [gauss_params, rpeaks, soi, wave_params, qt_int] = qt_params_gaus_fit_engine(corrected_levels, ecg, fs, args)
%   [...] = qt_params_gaus_fit_engine(corrected_levels, ecg, fs, args, rpeaks_are_indexes)
%
% Inputs:
%   corrected_levels: true for qt_params_gaus_fit_cl (the Q and T segments are
%       referred to the isoelectric and ST levels before fitting, the Q-wave
%       initial point is searched within the record, and the wave boundaries
%       use the first kernel); false for qt_params_gaus_fit (raw segments,
%       wave offsets from the last kernel).
%   ecg, fs: ECG (channels x samples) and sampling frequency (Hz).
%   args: The optional inputs of the calling function (its varargin).
%   rpeaks_are_indexes (optional): true when the caller detected the R-peaks
%       itself, so that args{1} holds R-peak indexes (or a binary vector)
%       whatever its size: one value is one R-peak, not a heart rate, and an
%       empty set is a record without beats (empty outputs; the detector is
%       not run again). Default false: the rpeaks input of the public
%       functions (a scalar is the heart rate, empty starts the detector).
%
% Outputs:
%   gauss_params, rpeaks, soi, wave_params, qt_int: As in qt_params_gaus_fit.
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions
%   on Signal Processing 70 (2022): 3181-3192. doi:10.1109/TSP.2022.3182113
%
% Revision History:
%   2021: First release (qtParamsGausFit and qtParamsGausFit_cl)
%   2026: Common engine of the two implementations; ECG as channels x
%       samples; default segments of interest for both; per-channel
%       columns of p0, lb, ub and the prior (see qt_params_gaus_fit)
%   2026 (v5.1.0): rpeaks_are_indexes, for the functions that detect the
%       R-peaks themselves: a single detected R-peak is an R-peak (it was read
%       as a heart rate and the detector was run again), and no detected
%       R-peak gives empty outputs without a second detection
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5, rpeaks_are_indexes = false; end
n_in = numel(args) + 2; % nargin of the calling function
if isvector(ecg)
    ecg = ecg(:)';
end
[num_ch, len] = size(ecg);

% R-peaks: given (indexes or a binary vector of the record length), or detected on the channel average at the
% given (or default) heart rate.
rpeaks = [];
hr = 70/60; % Hz
if rpeaks_are_indexes % the caller's own detection: indexes whatever their number (none: no beat)
    rpeaks = args{1};
elseif n_in >= 3 && ~isscalar(args{1})
    rpeaks = args{1};
elseif n_in >= 3 && isscalar(args{1})
    hr = args{1};
end
if length(rpeaks) == len
    rpeaks = find(rpeaks);
end
if isempty(rpeaks) && ~rpeaks_are_indexes
    [~, rpeaks] = peak_det_amp_threshold(mean(ecg, 1), hr/fs, .6, 2, 'MEDIAN');
end
rpeaks = rpeaks(:)';
num_beats = length(rpeaks);

% Initial values (empty: automatic, one kernel started at the extremum of each segment)
p0 = struct('q', [], 't', []);
if n_in >= 4 && ~isempty(args{2})
    p0 = args{2};
end
p0 = as_columns(p0);
auto_init.q = ~isfield(p0, 'q') || isempty(p0.q);
auto_init.t = ~isfield(p0, 't') || isempty(p0.t);
if auto_init.q, p0.q = zeros(3, 0); end
if auto_init.t, p0.t = zeros(3, 0); end

% Segments of interest (s, relative to the R-peaks), one row per beat
soi = struct('q', [], 't', []);
if n_in >= 5 && ~isempty(args{3})
    soi = args{3};
end
if ~isfield(soi, 'q') || isempty(soi.q), soi.q = [-.05 -.015]; end
if ~isfield(soi, 't') || isempty(soi.t), soi.t = [.1 .5]; end
if isvector(soi.q), soi.q = ones(num_beats, 1) .* soi.q(:)'; end
if isvector(soi.t), soi.t = ones(num_beats, 1) .* soi.t(:)'; end

% Default bounds: amplitude free, width >= 1 ms, center inside the segments of all beats (empty with the automatic
% initialization, whose p0 has no columns: the fits are then unbounded)
lb = struct('q', [], 't', []);
if n_in >= 6 && ~isempty(args{4})
    lb = as_columns(args{4});
end
if ~isfield(lb, 'q') || isempty(lb.q), lb.q = default_bound(p0.q, -inf, .001, min(soi.q(:, 1))); end
if ~isfield(lb, 't') || isempty(lb.t), lb.t = default_bound(p0.t, -inf, .001, min(soi.t(:, 1))); end
ub = struct('q', [], 't', []);
if n_in >= 7 && ~isempty(args{5})
    ub = as_columns(args{5});
end
if ~isfield(ub, 'q') || isempty(ub.q), ub.q = default_bound(p0.q, inf, inf, max(soi.q(:, 2))); end
if ~isfield(ub, 't') || isempty(ub.t), ub.t = default_bound(p0.t, inf, inf, max(soi.t(:, 2))); end

% Wave boundary factor beta (Q and T): onset/offset = center -/+ beta * width
beta = struct('q', [], 't', []);
if n_in >= 8 && ~isempty(args{6})
    beta = args{6};
end
if ~isstruct(beta)
    beta = struct('q', beta, 't', beta);
end
if ~isfield(beta, 'q') || isempty(beta.q), beta.q = 3; end
if ~isfield(beta, 't') || isempty(beta.t), beta.t = 3; end

% Prior (Bayesian fit, with 10 or more inputs) and optimization options (the last input with 9 or 12 inputs)
bayesian = n_in >= 10;
if bayesian
    pr_mu = as_columns(args{7});
    pr_cov = args{8};
    var_noise = args{9};
end
if n_in == 9 || n_in == 12
    options = args{end};
else
    options = struct('SpecifyObjectiveGradient', true);
end

% Gaussian fitting, beat by beat and channel by channel; a beat whose segment starts before (Q) or ends after (T)
% the record keeps NaN
gauss_params.q = nan(size(p0.q, 1), num_beats, num_ch);
gauss_params.t = nan(size(p0.t, 1), num_beats, num_ch);
for i = 1 : num_beats
    r = rpeaks(i);
    q_on = floor(soi.q(i, 1) * fs);
    q_off = ceil(soi.q(i, 2) * fs);
    t_on = floor(soi.t(i, 1) * fs);
    t_off = ceil(soi.t(i, 2) * fs);
    if r + q_on >= 1
        k = q_on : q_off;
        for j = 1 : num_ch
            x = ecg(j, :);
            if auto_init.q
                if corrected_levels
                    [qp, qpi] = min(x(limit_indexes(r + k, len)));
                else
                    [qp, qpi] = min(x(r + k));
                end
                p0q = [qp; .02; soi.q(i, 1) + qpi/fs];
            else
                p0q = column(p0.q, j);
            end
            level = 0;
            if corrected_levels % isoelectric level before the Q segment
                level = mean(x(limit_indexes(r + (q_on - floor(.04*fs) : q_on), len)));
            end
            if bayesian
                gauss_params.q(:, i, j) = gaus_fit(k/fs, x(r + k) - level, p0q, column(lb.q, j), column(ub.q, j), ...
                    column(pr_mu.q, j), pr_cov.q(:, :, min(j, size(pr_cov.q, 3))), var_noise, options);
            else
                gauss_params.q(:, i, j) = gaus_fit(k/fs, x(r + k) - level, p0q, column(lb.q, j), column(ub.q, j), options);
            end
        end
    end
    if r + t_off <= len
        k = t_on : t_off;
        for j = 1 : num_ch
            x = ecg(j, :);
            if auto_init.t
                w = x(r + k);
                if abs(max(w)) > abs(min(w)) % upward T-wave
                    [tp, tpi] = max(w);
                else % downward T-wave
                    [tp, tpi] = min(w);
                end
                p0t = [tp; .05; soi.t(i, 1) + tpi/fs];
            else
                p0t = column(p0.t, j);
            end
            level = 0;
            if corrected_levels % ST level
                level = mean(x(r + (floor(.04*fs) : floor(.1*fs))));
            end
            if bayesian
                gauss_params.t(:, i, j) = gaus_fit(k/fs, x(r + k) - level, p0t, column(lb.t, j), column(ub.t, j), ...
                    column(pr_mu.t, j), pr_cov.t(:, :, min(j, size(pr_cov.t, 3))), var_noise, options);
            else
                gauss_params.t(:, i, j) = gaus_fit(k/fs, x(r + k) - level, p0t, column(lb.t, j), column(ub.t, j), options);
            end
        end
    end
end

% Wave boundaries: kernel center -/+ beta * kernel width (first kernel for the onsets; first (corrected levels) or
% last kernel for the offsets)
if corrected_levels
    last_q = 3; last_t = 3;
else
    last_q = size(gauss_params.q, 1); last_t = size(gauss_params.t, 1);
end
q_onset = gauss_params.q(3, :, :) - beta.q * gauss_params.q(2, :, :);
t_offset = gauss_params.t(last_t, :, :) + beta.t * gauss_params.t(last_t - 1, :, :);
wave_params.q = [q_onset; gauss_params.q(last_q, :, :) + beta.q * gauss_params.q(last_q - 1, :, :)];
wave_params.t = [gauss_params.t(3, :, :) - beta.t * gauss_params.t(2, :, :); t_offset];
qt_int = t_offset - q_onset;
end

function b = default_bound(p0, amplitude, width, center)
% Bounds of the kernels of p0 (one column per channel): rows 1:3:end the amplitudes, 2:3:end the widths and
% 3:3:end the centers
b = zeros(size(p0));
b(1:3:end, :) = amplitude;
b(2:3:end, :) = width;
b(3:3:end, :) = center;
end

function s = as_columns(s)
% A row vector of kernel parameters is one column (a single parameter set)
for f = intersect(fieldnames(s)', {'q', 't'})
    if isrow(s.(f{1}))
        s.(f{1}) = s.(f{1})(:);
    end
end
end

function c = column(m, j)
% Column j of a per-channel parameter matrix (a single column is shared by all channels)
if isempty(m)
    c = [];
else
    c = m(:, min(j, size(m, 2)));
end
end

function refined_indexes = limit_indexes(indexes, len)
% From the first index > 0 to the last index <= len
first_index = find(indexes > 0, 1, 'first');
last_index = find(indexes <= len, 1, 'last');
refined_indexes = indexes(first_index : last_index);
end
