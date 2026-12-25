function pairs = intervals(fs, t, keep, fname)
% intervals - [index, interval in ms] between successive kept events; the interval goes with the event that ends it.
%
%   The interval between events i - 1 and i is (t(i) - t(i - 1)) x 1000 / fs
%   and is attributed to event i, so the PP or RR interval of a beat is the
%   one that ends at it. An interval is kept only when both of its events are
%   kept, so a flagged (e.g. ectopic) event removes the two intervals it
%   bounds. Port of _rhythm_common.intervals of the Python version.
%
% Syntax:
%   pairs = intervals(fs, t, keep, fname)
%
% Inputs:
%   fs: Sampling frequency (Hz).
%   t: 1 x n event times (samples).
%   keep: Flags per event, or [] (all kept).
%   fname: Name of the calling function (for the error identifier of keep).
%
% Outputs:
%   pairs: m x 2 matrix of [1-based index of the ending event, interval (ms)].
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

MS_PER_S = 1000.0; % ms per s
k = keep_flags(keep, numel(t), fname);
% An interval is kept only when both of its events are kept.
i = 2 : numel(t);
i = i(k(i) & k(i - 1));
pairs = [i(:), ((t(i) - t(i - 1))*MS_PER_S/fs).'];
end
