function [interpeaks, ref_to_out_lag] = peak_det_intermed(x, peaks, wlen, n_peaks, varargin)
% peak_det_intermed - Intermediate peak detection between landmark peaks (e.g. T- or P-waves between R-peaks).
%
%   Given landmark peaks found beforehand (e.g. ECG R-peaks), searches x for
%   the dominant local peaks that lie between or after them. Useful for
%   locating T- and P-wave peaks from the R-peaks, or the PCG S1 and S2
%   sounds from the ECG R-peaks. The first and last samples of x are added
%   as landmarks when they are not already, so the whole record is covered.
%   Local peaks are found with peak_det_local_search at the normalized rate
%   1/wlen, i.e. as samples that are the extremum of x within a window of
%   about wlen samples (half window floor(wlen/2)). They are then ranked by
%   amplitude (descending for positive peaks, ascending for negative ones)
%   and the n_peaks dominant ones are kept, in one of three ways:
%
%   method = 0: each interval between successive landmarks is searched on
%       its own (the window edges are those of the segment) and its n_peaks
%       dominant local peaks are marked.
%   method = 1 (default): the local peaks are searched once over the whole
%       record; in each interval all but the n_peaks dominant ones are
%       removed.
%   method = 2: the local peaks are searched once over the whole record; in
%       the wlen samples starting at each landmark the n_peaks dominant ones
%       are marked, and the lag of the most dominant one from the landmark is
%       returned.
%
% Syntax:
%   [interpeaks, ref_to_out_lag] = peak_det_intermed(x, peaks, wlen, n_peaks)
%   [interpeaks, ref_to_out_lag] = peak_det_intermed(x, peaks, wlen, n_peaks, flag, method)
%
% Inputs:
%   x: signal, vector (row or column) of length N (e.g. ECG or PCG),
%       baseline wander removed (any amplitude unit).
%   peaks: landmark impulse train, 1 x N row vector (e.g. ECG R-peaks),
%       nonzero at the landmarks.
%   wlen: search window length in samples; it sets the minimum distance
%       between local peaks (method 0, 1) and the search span after each
%       landmark (method 2).
%   n_peaks: number of intermediate peaks to report per interval or window
%       (fewer when the interval or window has fewer local peaks).
%   flag (optional): 1 to detect positive peaks, 0 for negative peaks.
%       Default (or []): positive if abs(max(x)) > abs(min(x)), negative
%       otherwise.
%   method (optional): 0, 1 or 2, as described above. Default (or []): 1.
%
% Outputs:
%   interpeaks: binary impulse train of the intermediate peaks, 1 x N row
%       vector.
%   ref_to_out_lag: method 2: lag in samples from each landmark (including
%       the added first/last samples) to its most dominant peak, 0 when the
%       window has no local peak; method 1: zeros; method 0: empty.
%
% Notes:
%   - The landmark sample belongs to its own interval (method 0, 1) or
%     window (method 2). If x still contains the landmark waves (e.g. the
%     QRS complexes of an ECG), they are usually the dominant local peaks and
%     are returned; pass a signal in which they are suppressed, or of a
%     different modality, so that the intermediate waves dominate.
%   - In methods 0 and 1 the intervals are I(j) : I(j+1) - 1, so the last
%     sample of the record is not in any interval: method 0 never marks it,
%     method 1 keeps it whenever it is a local peak.
%   - Remove the baseline wander before detection.
%
% Example:
%   % T-wave peaks of an ECG sampled at 1 kHz from its R-peaks: one positive
%   % peak per RR interval, local peaks at least ~300 ms apart. ecg_qrs_removed
%   % is the ECG with its QRS complexes suppressed.
%   T = peak_det_intermed(ecg_qrs_removed, rpeaks, 300, 1, 1, 1);
%
% Revision History:
%   2021: First release
%   2023: Renamed from deprecated version IntermediatePeakDetection
%   2026: Renamed from intermediate_peak_det (purpose-based names);
%       intermediate_peak_det remains as a deprecated wrapper. Intervals
%       (method 0) or windows (method 2) with fewer than n_peaks local peaks
%       report the peaks they have (they errored); flag = [] and method = []
%       take the defaults (flag = [] was false in the sign tests but
%       automatic in peak_det_local_search)
%   2026 (v5.1.0): The half window of the local peak search is floor(wlen/2)
%       for every wlen, as documented (it was one sample short for about 3 %
%       of the lengths, e.g. 186; see peak_det_simple).
%
% Authors:
%   Reza Sameni, 2021-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Handle optional input arguments
if nargin > 4 && ~isempty(varargin{1})
    flag = varargin{1};
else
    flag = abs(max(x)) > abs(min(x)); % Default: Search for the maximum absolute value
end

if nargin > 5 && ~isempty(varargin{2})
    method = varargin{2};
else
    method = 1; % default: method 1
end


% Landmarks, completed with the first and last samples so that the
% intervals cover the record
N = length(x);
I_refpeaks = find(peaks);
if I_refpeaks(1) > 1
    I_refpeaks = [1, I_refpeaks];
end
if I_refpeaks(end) < N
    I_refpeaks = [I_refpeaks, N];
end

% Find the dominant 'n_peaks' local peaks between reference peaks
if method == 0 % Method 0: start from an empty set and add peaks one-by-one
    ref_to_out_lag = [];
    interpeaks = zeros(1, N);
    for j = 1 : length(I_refpeaks) - 1
        ref_ind_range = I_refpeaks(j) : I_refpeaks(j + 1) - 1;
        x_segment = x(ref_ind_range);
        interpeaks_tmp = peak_det_local_search(x_segment, 1 / wlen, flag); % local peaks of this interval only
        JJ = find(interpeaks_tmp);
        I_amps = x_segment(JJ);
        if(flag)
            [~, I] = sort(I_amps, 'descend'); % Sort amplitudes in descending order
        else
            [~, I] = sort(I_amps, 'ascend'); % Sort amplitudes in ascending order
        end
        interpeaks(ref_ind_range(JJ(I(1 : min(n_peaks, length(I)))))) = 1; % Mark the dominant 'n_peaks' local peaks between references (or all of them if fewer)
    end
    
elseif method == 1 % Method 1: start from the superset of points and remove the less probable ones one-by-one
    all_peaks = peak_det_local_search(x, 1 / wlen, flag); % Find all potential local peaks
    
    interpeaks = all_peaks;
    ref_to_out_lag = zeros(1, length(I_refpeaks));
    for j = 1 : length(I_refpeaks) - 1
        ref_ind_range = I_refpeaks(j) : I_refpeaks(j + 1) - 1;
        x_segment = x(ref_ind_range);
        segment_peaks = all_peaks(ref_ind_range);
        I_segment_peaks = find(segment_peaks);
        segment_peaks_amps = x_segment(I_segment_peaks);
        if flag
            [~, I] = sort(segment_peaks_amps, 'descend'); % Sort amplitudes in descending order
        else
            [~, I] = sort(segment_peaks_amps, 'ascend'); % Sort amplitudes in ascending order
        end
        I_absolute_poistion = ref_ind_range(I_segment_peaks(I)); % record indexes, most dominant first
        if length(I_absolute_poistion) > n_peaks
            interpeaks(I_absolute_poistion(n_peaks + 1 : end)) = 0; % Remove less dominant peaks
        end
    end
    
elseif method == 2 % Method 2: the 'n_peaks' dominant local peaks in the 'wlen' samples starting at each reference
    N = length(x);
    all_peaks = peak_det_local_search(x, 1 / wlen, flag); % Call peak_det_local_search function
    
    interpeaks = zeros(1, N);
    ref_to_out_lag = zeros(1, length(I_refpeaks));
    for j = 1 : length(I_refpeaks)
        ref_ind_range = I_refpeaks(j) : min(I_refpeaks(j) + wlen - 1, N); % Define the search window
        x_segment = x(ref_ind_range);
        segment_peaks = all_peaks(ref_ind_range);
        I_segment_peaks = find(segment_peaks);
        segment_peaks_amps = x_segment(I_segment_peaks);
        if flag
            [~, I] = sort(segment_peaks_amps, 'descend'); % Sort amplitudes in descending order
        else
            [~, I] = sort(segment_peaks_amps, 'ascend'); % Sort amplitudes in ascending order
        end
        I_absolute_poistion = ref_ind_range(I_segment_peaks(I));
        if(~isempty(I_absolute_poistion))
            interpeaks(I_absolute_poistion(1 : min(n_peaks, length(I_absolute_poistion)))) = 1; % Mark the 'n_peaks' dominant local peaks after each reference (or all of them if fewer)
            ref_to_out_lag(j) = I_absolute_poistion(1) - I_refpeaks(j); % Lag from the reference to its most dominant peak
        end
    end
else
    error('Unknown method');
end
