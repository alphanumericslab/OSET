function sig = drift_reject(raw_sig, L1, L2, approach)
% drift_reject - Deprecated: use baseline_sliding_window_twice instead.
%
%   sig = drift_reject(raw_sig, L1)
%   sig = drift_reject(raw_sig, L1, L2, approach)
%
%   is the same as
%
%   sig = raw_sig - baseline_sliding_window_twice(raw_sig, L1, L2, approach)
%
%   with the defaults L2 = L1 and approach = 'mn' (moving average; 'md' for median). Empty
%   arguments ([]) take the defaults.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox, Esmaeil Seraj, Karthiga Mahalingam)
%   2026: Deprecated (duplicate of baseline_sliding_window_twice, which returns the drift itself)
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('drift_reject has been deprecated. Use raw_sig - baseline_sliding_window_twice(raw_sig, L1, L2, approach) instead.');
if nargin < 3 || isempty(L2)
    L2 = L1;
end
if nargin < 4 || isempty(approach)
    approach = 'mn';
end
sig = raw_sig - baseline_sliding_window_twice(raw_sig, L1, L2, approach);
