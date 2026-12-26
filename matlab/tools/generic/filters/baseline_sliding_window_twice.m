function [baseline, baseline1] = baseline_sliding_window_twice(x, L1, L2, approach)
% baseline_sliding_window_twice - Baseline wander extraction from biomedical recordings using two stages of median or moving average filtering.
%
%   Estimates the slow baseline of each channel with two cascaded sliding-window
%   filters of the same kind: stage 1 filters x with a window of length L1, and
%   stage 2 filters the output of stage 1 with a window of length L2. With the
%   median ('md'), which removes pulses shorter than about half its window,
%   stage 1 (about twice the QRS width) removes the QRS complexes and stage 2
%   (about twice the P- and T-wave widths) removes the P and T waves, leaving
%   the baseline wander; a typical ECG choice is L1 = 200 ms and L2 = 600 ms
%   (de Chazal et al., 2004).
%   With the mean ('mn'), the cascade of two moving averages is a smoother
%   (triangular-like) low-pass filter than a single moving average. The
%   baseline-corrected signal is x - baseline. The windows are centered on the
%   current sample and truncated at the borders, so there is no delay and no
%   padding.
%
% Syntax:
%   [baseline, baseline1] = baseline_sliding_window_twice(x, L1, L2, approach)
%
% Inputs:
%   x: Vector or matrix of noisy data (channels x samples; any amplitude unit).
%       A vector in any orientation is one channel, and the outputs have
%       the orientation of the input.
%   L1: First stage averaging window length (in samples).
%   L2: Second stage averaging window length (in samples).
%   Each stage uses the samples within floor(L/2) of the current one: L
%   samples for odd L, L + 1 for even L (shorter at the borders), as
%   baseline_sliding_window.
%   approach: Approach for baseline extraction.
%       - 'md': Median filtering.
%       - 'mn': Moving average.
%       Any other value is an error.
%
% Outputs:
%   baseline: Baseline wander after stage 2, same size and units as x.
%   baseline1: Baseline wander after stage 1, same size and units as x.
%
% Example:
%   % ECG baseline wander removal (fs in Hz): 200 ms and 600 ms median filters
%   bl = baseline_sliding_window_twice(ecg, round(0.2*fs), round(0.6*fs), 'md');
%   ecg_corrected = ecg - bl;
%
% References:
%   de Chazal P, O'Dwyer M, Reilly RB. Automatic classification of heartbeats
%   using ECG morphology and heartbeat interval features. IEEE Transactions on
%   Biomedical Engineering, 51(7):1196-1206, 2004, doi:10.1109/TBME.2004.827359.
%
% Revision History:
%   2006: First release
%   2023: Renamed from deprecated version BaseLine2()
%   2026: An unknown approach is an error (it returned zeros)
%   2026: Half windows floor(L1/2) and floor(L2/2), as in baseline_sliding_window
%       (round gave L + 2 samples for odd L)
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels and
%       returned unchanged).
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

N = size(x, 2);
baseline1 = zeros(size(x));
baseline = zeros(size(x));

% Half-window lengths: each window spans j - flen ... j + flen around sample j
flen1 = floor(L1/2);
flen2 = floor(L2/2);

if strcmp(approach, 'mn') % Moving average filter
    % Stage 1 on the input, stage 2 on the stage-1 output; windows truncated at the borders
    for j = 1:N
        index = max(j - flen1, 1) : min(j + flen1, N);
        baseline1(:, j) = mean(x(:, index), 2);
    end

    for j = 1:N
        index = max(j - flen2, 1) : min(j + flen2, N);
        baseline(:, j) = mean(baseline1(:, index), 2);
    end
elseif strcmp(approach, 'md') % Median filter
    % Stage 1 removes the short waves (QRS), stage 2 the longer ones (P, T)
    for j = 1:N
        index = max(j - flen1, 1) : min(j + flen1, N);
        baseline1(:, j) = median(x(:, index), 2);
    end

    for j = 1:N
        index = max(j - flen2, 1) : min(j + flen2, N);
        baseline(:, j) = median(baseline1(:, index), 2);
    end
else
    error('Undefined approach');
end
if col_in, baseline = baseline.'; end
if col_in, baseline1 = baseline1.'; end
