function [positions, EXITFLAG] = fiducial_det_lsim_v2(data, ecg_rpeaks_index, fs, varargin)
% fiducial_det_lsim_v2 - Deprecated: use ecg_delineate_lsim instead.
%
%   [positions, EXITFLAG] = fiducial_det_lsim_v2(data, ecg_rpeaks_index, fs, ...)
%
%   Earlier version of the LSIM ECG delineator, kept for backward
%   compatibility. It forwards all inputs to ECG_DELINEATE_LSIM, which takes
%   fs as the second input:
%       fiducial_det_lsim_v2(data, ecg_rpeaks_index, fs, ...)    % old
%       ecg_delineate_lsim(data, fs, ecg_rpeaks_index, ...)      % new
%   The previous implementation is that of OSET v4 (branch v4-archived of
%   https://github.com/alphanumericslab/OSET).
%
%   See also ECG_DELINEATE_LSIM, FIDUCIAL_DET_LSIM.
%
%   Sajjad Karimi, Reza Sameni  2024
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

warning('fiducial_det_lsim_v2 has been deprecated. Use ecg_delineate_lsim instead.');
[positions, EXITFLAG] = ecg_delineate_lsim(data, fs, ecg_rpeaks_index, varargin{:});
