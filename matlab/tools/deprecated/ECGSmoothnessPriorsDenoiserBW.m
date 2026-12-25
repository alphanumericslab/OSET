function varargout = ECGSmoothnessPriorsDenoiserBW(varargin)
% ECGSmoothnessPriorsDenoiserBW - Deprecated: use ecg_den_seg_wise_smoother_adaptive instead.
%
%   Calls ecg_den_seg_wise_smoother_adaptive with legacy = true: the
%   implementation before 2026 (in mode 5, gamma is used as lambda; for
%   multichannel x, one smoothness factor is carried from channel to
%   channel, with the matrix 2-norm of x as the reference RMS). Otherwise
%   the same as ecg_den_seg_wise_smoother_adaptive.
%
% Revision History:
%   2026: Calls ecg_den_seg_wise_smoother_adaptive with legacy = true
%       (matlab_issues item 71).
%   2026: legacy = true also keeps the former channel coupling of
%       multichannel x (matlab_issues item 149).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGSmoothnessPriorsDenoiserBW has been deprecated. Use ecg_den_seg_wise_smoother_adaptive instead.');
args = varargin;
args(end+1 : 10) = {[]}; % omitted optional inputs ([] selects their defaults)
args{11} = true; % legacy
[varargout{1:nargout}] = ecg_den_seg_wise_smoother_adaptive(args{:});
