function polarity = ecg_polarity(ecg, fs)
% ecg_polarity - Polarity of each lead of a multilead ECG from the sign of its skewness.
%
%   The baseline of each lead is estimated with a zero-phase first-order
%   lowpass filter (lp_filter_zero_phase) with a 3 Hz cut-off, which is
%   aggressive on purpose: it removes the baseline wander together with the
%   slow P and T waves and leaves the sharp QRS complexes. The skewness
%   (third standardized moment) of the residual is then dominated by the QRS
%   deflections: positive when the main QRS deflection is upward (dominant R
%   waves), negative when it is downward (dominant Q or S waves). The sign
%   of the skewness is the polarity of the lead. It can be used to
%   distinguish QRS complexes with positive and negative deflections, to
%   flip a lead before R-peak detection or averaging, or to identify
%   polarity-inverted leads (e.g. due to wrong lead placement during
%   acquisition).
%
% Syntax:
%   polarity = ecg_polarity(ecg, fs)
%
% Inputs:
%   ecg: Multilead ECG, leads x samples (a single lead may be a row or a
%       column vector), a few seconds or more so that several beats are
%       included.
%   fs: Sampling frequency (Hz).
%
% Outputs:
%   polarity: Leads x 1 logical, true for a positive and false for a negative
%       polarity (a zero skewness counts as positive; a constant lead gives
%       NaN skewness and false).
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Example:
%   % Make the dominant QRS deflection of every lead positive
%   pol = ecg_polarity(ecg, fs);
%   ecg(~pol, :) = -ecg(~pol, :);
%
% Revision History:
%   2021: First release
%   2026: A single lead given as a column vector is read as one lead (it was
%       read as one-sample leads)
%
% Authors:
%   Reza Sameni, 2021-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A single lead (row or column vector) is processed as a row
if isvector(ecg)
    ecg = ecg(:).';
end

fc = 3.0; % Hz: an aggressive cut-off, so that only the sharp QRS complexes remain above the baseline

% Baseline wander, together with the slow P and T waves: zero-phase lowpass filter
baseline = lp_filter_zero_phase(ecg, fc/fs);

% Skewness of the residual: its sign follows the dominant QRS deflection
skw = skew(ecg - baseline);

% Polarity: sign of the skewness (zero counts as positive)
polarity = skw >= 0;
