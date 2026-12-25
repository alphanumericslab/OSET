function [ECGmean, ECGsd] = avg_beat_calculator(x, peaks, wlen, varargin)
% avg_beat_calculator - Mean and standard deviation of the ECG beats around R-peaks.
%
%   A window of 2*wlen samples is cut around each marked R-peak, from
%   wlen - 1 samples before the peak to wlen samples after it (the peak is
%   sample wlen of the window). An optional per-beat offset (the window mean
%   or the peak amplitude) is removed from each window, and the windows are
%   averaged sample by sample, giving the ensemble-average beat and its
%   sample-wise standard deviation. The signal is zero-padded by wlen
%   samples at both ends so that beats near the record edges are kept; their
%   missing samples count as zeros in the average. The beats must be
%   roughly aligned on the R-peak and of similar length; for beats of
%   varying length, see avg_beat_calculator_phase_domain.
%
% Syntax:
%   [ECGmean, ECGsd] = avg_beat_calculator(x, peaks, wlen, offset_method)
%
% Inputs:
%   x: Single-channel ECG signal (vector, row or column; any amplitude unit).
%   peaks: R-peak indicator of the same length as x (vector, row or
%       column); every nonzero sample marks a beat (e.g. from
%       peak_det_local_search).
%   wlen: Half window length in samples (positive integer); each beat
%       window has 2*wlen samples.
%   offset_method: Per-beat offset removed before averaging (optional,
%       default 'none'):
%       'none': No offset removal.
%       'mean': Mean of the beat window (aligns the beats on their mean
%           level, i.e. removes the local baseline).
%       'peak': Amplitude of the R-peak sample (aligns the beats on the
%           R-peak amplitude).
%
% Outputs:
%   ECGmean: Mean beat (1 x 2*wlen), in the units of x.
%   ECGsd: Sample-wise standard deviation of the beats (1 x 2*wlen; units of x),
%       normalised by the number of beats N (not N - 1).
%
% Example:
%   % Average beat and beat-to-beat variability of an ECG lead (row vector,
%   % baseline removed, sampled at fs), with 250 ms on each side of the R-peaks
%   peaks = peak_det_local_search(ecg, 1.2/fs);
%   [beat, sd] = avg_beat_calculator(ecg, peaks, round(0.25*fs), 'mean');
%
% Revision History:
%   2010: First release
%   2023: Renamed from deprecated version ECGBeatVariance and integrated
%       with offset feature from deprecated function ECGBeatVariance2
%   2026: Column-vector x or peaks errored; both are now read as rows
%
% Authors:
%   Reza Sameni, 2010-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Offset method (optional, default 'none')
if nargin > 3 && ~isempty(varargin{1})
    offset_method = varargin{1};
    if ~isequal(offset_method, 'none') && ~isequal(offset_method, 'mean') && ~isequal(offset_method, 'peak')
        error('Undefined offset method. Please use ''none'', ''mean'', or ''peak''.');
    end
else
    offset_method = 'none';
end

% Any vector orientation: work on rows
x = x(:).';
peaks = peaks(:).';

% Zero-pad both ends by wlen samples so that the windows of the first and last beats stay in range
x = [zeros(1, wlen), x, zeros(1, wlen)];
peaks = [zeros(1, wlen), peaks, zeros(1, wlen)];

% Beat positions (in the padded signal)
I = find(peaks);

N = length(I);

% One beat per row: window I - wlen + 1 ... I + wlen, minus the per-beat offset
ECG = zeros(N, 2 * wlen);
for i = 1:N
    switch offset_method
        case 'none'
            offset = 0;
        case 'mean'
            offset = mean(x(I(i) - wlen + 1:I(i) + wlen));
        case 'peak'
            offset = x(I(i));
    end
    ECG(i, :) = x(I(i) - wlen + 1:I(i) + wlen) - offset;
end

% Ensemble mean and SD over the beats (SD normalised by N)
ECGmean = mean(ECG, 1);
ECGsd = std(ECG, 1, 1);
end
