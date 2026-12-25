function [peaks, peak_indexes] = PeakDetection2(x, fs, varargin)
% PeakDetection2 - Deprecated: use
% peak_det_modified_pan_tompkins instead (with the new ksigma
% parameter), or replace PeakDetection2(data, fs, wlen, fp1, fp2, th, flag), with:
% peak_det_modified_pan_tompkins(data, fs, wlen, fp1, fp2, th, ksigma, flag)
% Notice the change in the order of ksigma parameter before flag (can be replaced with []).
% peak_det_modified_pan_tompkins applies the refractory period and T-wave rejection
% of the original Pan-Tompkins detector by default; PeakDetection2 keeps the legacy
% results (refractory = false). Pass false as the ninth argument for the same results.
%
% Revision History:
%   2026: Calls peak_det_modified_pan_tompkins with ksigma = [] instead of raising an error
%   2026: Passes refractory = false, so its results stay those of the legacy detector
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

warning('PeakDetection2 has been deprecated. Use peak_det_modified_pan_tompkins instead.');
args = varargin;
if numel(args) >= 5 % (wlen, fp1, fp2, th, flag): insert ksigma = [] before flag
    args = [args(1 : 4), {[]}, args(5 : end)];
end
args(end + 1 : 6) = {[]}; % (wlen, fp1, fp2, th, ksigma, flag)
% refractory = false: the legacy detector had no refractory period or T-wave rejection
[peaks, peak_indexes] = peak_det_modified_pan_tompkins(x, fs, args{1 : 6}, false);
