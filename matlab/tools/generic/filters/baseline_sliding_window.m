function b = baseline_sliding_window(x, L, approach)
% baseline_sliding_window - Baseline wander extraction with a single sliding median or moving-average window.
%
%   Estimates the slowly varying baseline of each channel by replacing every
%   sample with the median ('md') or the mean ('mn') of the samples in a
%   centered window of 2*floor(L/2) + 1 samples. The window is truncated at
%   the edges of the record (no padding), so the first and last floor(L/2)
%   samples use shorter, one-sided windows. The median is robust to the
%   short, large deflections of the signal (e.g. the QRS complexes of an
%   ECG) and follows the baseline wander under them when L is long compared
%   with those deflections; the moving average is a linear lowpass filter
%   with its first spectral zero at fs/(2*floor(L/2) + 1). The
%   baseline-corrected signal is x - b.
%
% Syntax:
%   b = baseline_sliding_window(x, L, approach)
%
% Inputs:
%   x: Noisy data, vector or matrix (channels x samples; any amplitude unit).
%       A vector in any orientation is one channel, and the output has
%       the orientation of the input.
%   L: Window length (samples); an even L is rounded up to the odd length
%       2*floor(L/2) + 1.
%   approach: Baseline estimator:
%       - 'md': Median filtering.
%       - 'mn': Moving average.
%       Any other value is an error.
%
% Outputs:
%   b: Baseline wander, same size and units as x.
%
% Example:
%   % ECG baseline wander with a 0.6 s median window (fs: sampling frequency)
%   bl = baseline_sliding_window(ecg, round(0.6*fs), 'md');
%   ecg_corrected = ecg - bl;
%
% Revision History:
%   2006: First release.
%   2023: Renamed from deprecated version BaseLine1().
%   2026: An unknown approach is an error (it returned zeros).
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels and
%       returned unchanged).
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

N = size(x, 2);
b = zeros(size(x));
flen = floor(L/2); % half window: the window spans j - flen ... j + flen

if strcmp(approach, 'mn')
    % Moving average over the centered window, truncated at the record edges
    for j = 1:N
        index = max(j - flen, 1) : min(j + flen, N);
        b(:, j) = mean(x(:, index), 2);
    end
elseif strcmp(approach, 'md')
    % Running median over the same window (robust to sharp deflections such as the QRS)
    for j = 1:N
        index = max(j - flen, 1) : min(j + flen, N);
        b(:, j) = median(x(:, index), 2);
    end
else
    error('Undefined approach');
end
if col_in, b = b.'; end
