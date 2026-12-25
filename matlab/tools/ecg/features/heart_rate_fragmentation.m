function [pip, ials, pss, pas, info] = heart_rate_fragmentation(beat_times, varargin)
% heart_rate_fragmentation - Heart rate fragmentation (HRF) indexes of a beat series:
%   alias of hrf (same arguments and outputs; see hrf for the help).
%
% Syntax:
%   [pip, ials, pss, pas, info] = heart_rate_fragmentation(beat_times, is_sinus, nn_min, nn_max, time_step)
%
% Inputs:
%   As in hrf: beat times (s), sinus-beat flags, NN-interval bounds (s) and
%   time resolution of the beat times (s).
%
% Outputs:
%   As in hrf: PIP (%), IALS (1 / NN interval), PSS (%), PAS (%) and the
%   counts.
%
% References:
%   M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate fragmentation:
%   a new approach to the analysis of cardiac interbeat interval dynamics,"
%   Frontiers in Physiology 8:255, 2017. doi:10.3389/fphys.2017.00255.
%   M. Costa, "Software for computing Heart Rate Fragmentation" (version
%   1.0.0), PhysioNet, 2024. doi:10.13026/0mzj-gn98 (source of the test
%   series used to validate this function).
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Reimplemented after the AWK reference program of Costa et al.;
%       pnn_ls and beat_types added
%   2026: Alias of hrf, a clean-room implementation with explicit units
%       (beat times in s). The NN-interval input in ms (seconds guessed from
%       a median below 5), the fs default of 250 Hz, the beat types and the
%       fraction outputs were removed
%   2026: Default nn_max 1.8 s (that of hrf, as in the authors' AWK
%       program) instead of 1.5 s
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[pip, ials, pss, pas, info] = hrf(beat_times, varargin{:});
end
