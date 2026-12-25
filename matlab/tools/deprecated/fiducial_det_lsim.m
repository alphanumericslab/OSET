function [positions, EXITFLAG] = fiducial_det_lsim(data, ecg_rpeaks_index, fs, varargin)
% fiducial_det_lsim - Deprecated: use ecg_delineate_lsim instead.
%
%   Kept for backward compatibility; it forwards all inputs to
%   ecg_delineate_lsim, which takes fs as the second input:
%       fiducial_det_lsim(data, ecg_rpeaks_index, fs, ...)    % old
%       ecg_delineate_lsim(data, fs, ecg_rpeaks_index, ...)   % new
%   The output struct is a superset of the previous one (it additionally
%   contains beat_snr, index_clustering and rpeak_bp_lower_cutoff_hz).
%   The previous implementation is archived in fiducial_det_lsim_v2.m.
%
% Syntax:
%   [positions, EXITFLAG] = fiducial_det_lsim(data, ecg_rpeaks_index, fs, varargin)
%
% See also:
%   ecg_delineate_lsim
%
% Authors:
%   Sajjad Karimi, Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

persistent warned
if isempty(warned)
    warning('OSET:fiducial_det_lsim:deprecated', ...
        ['fiducial_det_lsim is deprecated and now calls ecg_delineate_lsim. ' ...
        'Please call ecg_delineate_lsim directly.']);
    warned = true;
end

% note the input order of ecg_delineate_lsim: (data, fs, ecg_rpeaks_index, ...)
[positions, EXITFLAG] = ecg_delineate_lsim(data, fs, ecg_rpeaks_index, varargin{:});

end
