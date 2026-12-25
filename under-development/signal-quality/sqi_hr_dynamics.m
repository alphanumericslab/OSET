function [rho, mov_rho, sd1, sd2, rr] = sqi_hr_dynamics(peak_indexes, fs, wlen)
% sqi_hr_dynamics - Heart-rate dynamics SQI: lag-1 correlation of the RR intervals
%   (overall and over a moving window of beats).
%
% Usage:
%   [rho, mov_rho, sd1, sd2, rr] = sqi_hr_dynamics(peak_indexes, fs, wlen)
%
% Inputs:
%   peak_indexes: R-peak sample indexes
%   fs: sampling frequency (Hz)
%   wlen: moving window length (number of beats)
%
% Outputs:
%   rho: lag-1 correlation coefficient of the median-removed RR intervals
%   mov_rho: moving lag-1 correlation over wlen beats
%   sd1, sd2: NOT IMPLEMENTED (never assigned; requesting them errors)
%   rr: RR intervals (s)
%
% TODO (to review, 2026 migration): moved to under-development because the
%   function is unfinished: sd1/sd2 (presumably the Poincare plot SD1/SD2)
%   are declared but never computed, the moving-median baseline is commented
%   out, and test_sqi_hr_dynamics.m reads a local file
%   (~/Downloads/FHR_values_per_recording.csv). Header added in 2026.
%
% Reza Sameni
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

rr = diff(peak_indexes)./fs;
wlen_half = round(wlen/2);

% baseline = movmedian(rr, [wlen_half, wlen_half]);
% rr_move_removed = rr - baseline;
% 
% figure
% plot(rr);
% hold on
% plot(baseline);
% grid

rr_move_removed = rr - median(rr);


auto_corr1 = movmean(rr_move_removed(1:end-1).^2, [wlen_half, wlen_half]);
auto_corr2 = movmean(rr_move_removed(2:end).^2, [wlen_half, wlen_half]);
cross_corr = movmean(rr_move_removed(1:end-1) .* rr_move_removed(2:end), [wlen_half, wlen_half]);

mov_rho = cross_corr./sqrt(auto_corr1 .* auto_corr2);
R = corrcoef(rr_move_removed(1:end-1), rr_move_removed(2:end));
rho = R(1, 2);

