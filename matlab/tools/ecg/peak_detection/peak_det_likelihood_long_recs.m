function [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood_long_recs(data, fs, varargin)
% peak_det_likelihood_long_recs - Block-wise probabilistic R-peak detection for long ECG records.
%
%   Runs peak_det_likelihood on consecutive non-overlapping segments of
%   seg_len_time seconds and concatenates the results. peak_det_likelihood
%   sets its detection thresholds once per call, from percentiles of the
%   power envelope; processing a long record in segments lets the thresholds
%   follow slow changes of the ECG amplitude and noise level, and bounds the
%   memory and run time per call. Each segment is padded on both sides with
%   pad_len_time seconds of the neighboring samples of the record (passed
%   as left_pad and right_pad), so that the filters and envelopes of
%   peak_det_likelihood see a continuous signal across the segment
%   boundaries rather than edge transients. At the record ends, where no
%   neighboring samples exist, peak_det_likelihood uses its default zero
%   padding. The peak indexes of each segment are shifted by the segment
%   start, so all outputs refer to the whole record.
%
% Syntax:
%   [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood_long_recs(data, fs)
%   [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood_long_recs(data, fs, seg_len_time)
%   [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood_long_recs(data, fs, seg_len_time, pad_len_time)
%   [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood_long_recs(data, fs, seg_len_time, pad_len_time, peak_detector_params)
%
% Inputs:
%   data: single or multichannel ECG, channels x samples (a single channel is
%       a 1 x N row; any amplitude unit).
%   fs: sampling frequency in Hz.
%   seg_len_time (optional): segment length in seconds. Default (or []):
%       10 s (the default is displayed). Records shorter than one segment
%       are processed in a single segment.
%   pad_len_time (optional): length of the neighboring-signal padding on
%       each side of a segment, in seconds. Default (or []): 1 s (the
%       default is displayed).
%   peak_detector_params (optional): parameter structure passed to
%       peak_det_likelihood (see its help); its left_pad and right_pad fields
%       are set here for each segment. Default: [] (all defaults).
%
% Outputs:
%   peaks: 1 x N impulse train with ones at peak_indexes.
%   peak_indexes: R-peak sample indexes (1-based) before the vote of
%       peak_det_likelihood, row vector.
%   peak_indexes_consensus: R-peak sample indexes (1-based) kept by the
%       weighted vote of peak_det_likelihood, row vector; these are the
%       recommended R-peaks.
%   qrs_likelihood: 1 x N R-peak likelihood (unitless, 0 to 1).
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%
% Notes:
%   - The segments do not overlap and each reports only the peaks inside
%     it; the padding only provides the filters and envelopes with context.
%   - The segment and padding lengths are rounded to whole samples.
%
% Example:
%   % R-peaks of a 24-hour single-lead Holter ECG sampled at 250 Hz, in
%   % 10-s segments with 1-s padding
%   [~, ~, r_peaks, lik] = peak_det_likelihood_long_recs(ecg, 250, 10, 1);
%
% Revision History:
%   2023: First release.
%   2026 (v5.1.0): A segment that is constant on every channel (e.g. all
%       zeros) gives no peak (it stopped the whole run with "Expected input
%       signal to be finite."; see peak_det_likelihood).
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for optional input arguments
if nargin > 2 && ~isempty(varargin{1})
    seg_len_time = varargin{1};
else
    seg_len_time = 10.0; % Default segment length in seconds
    disp(['Default seg_len_time = ', num2str(seg_len_time)])
end

if nargin > 3 && ~isempty(varargin{2})
    pad_len_time = varargin{2};
else
    pad_len_time = 1.0; % Default padding length in seconds
    disp(['Default pad_len_time = ', num2str(pad_len_time)])
end

if nargin > 4 && ~isempty(varargin{3})
    peak_detector_params = varargin{3};
else
    peak_detector_params = [];
end

% Calculate segment and padding lengths in samples
seg_len_samples = round(seg_len_time * fs);
pad_len_samples = round(pad_len_time * fs);

% A record shorter than one segment is processed in one piece
if seg_len_samples > size(data, 2)
    seg_len_samples = size(data, 2);
    disp(['Short signal; seg_len_samples truncated to signal length = ', num2str(seg_len_samples)])
end

% Calculate the number of segments
num_seg = ceil(size(data, 2) / seg_len_samples);

% Initialize variables to store results
peak_indexes = [];
peak_indexes_consensus = [];
qrs_likelihood = [];
peaks = [];

% Process each segment
for segment = 1 : num_seg
    first_sample = (segment - 1) * seg_len_samples + 1;
    last_sample = min(size(data, 2), segment * seg_len_samples);

    % Extract the current segment of data
    data_segment = data(:, first_sample : last_sample);

    % Neighboring samples of the record as padding, clipped at the record
    % ends (an empty padding makes peak_det_likelihood pad with zeros)
    peak_detector_params.left_pad = data(:, max(1, first_sample - pad_len_samples): first_sample - 1);
    if last_sample < size(data, 2)
        peak_detector_params.right_pad = data(:, last_sample + 1: min(last_sample + pad_len_samples, size(data, 2)));
    else
        peak_detector_params.right_pad = [];
    end

    % Call peak_det_likelihood for the current segment
    [peaks_segment, peak_indexes_segment, peak_indexes_consensus_segment, qrs_likelihood_segment] = peak_det_likelihood(data_segment, fs, peak_detector_params);

    % Concatenate with the previous segments; the indexes are shifted by the
    % number of samples already processed
    if ~isempty(peak_indexes_segment)
        peak_indexes = cat(2, peak_indexes, peak_indexes_segment + length(peaks));
    end
    if ~isempty(peak_indexes_consensus_segment)
        peak_indexes_consensus = cat(2, peak_indexes_consensus, peak_indexes_consensus_segment + length(peaks));
    end
    qrs_likelihood = cat(2, qrs_likelihood, qrs_likelihood_segment);
    peaks = cat(2, peaks, peaks_segment);
end
