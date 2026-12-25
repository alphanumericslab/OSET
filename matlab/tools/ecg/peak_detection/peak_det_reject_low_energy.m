function [peaks, removed] = peak_det_reject_low_energy(x, fs, peaks, opts)
% peak_det_reject_low_energy - Remove the R-peak candidates whose multilead QRS-band energy is far below that of the other beats.
%
%   Removes false R-peaks, typically tall T or P waves taken for beats by an
%   envelope-based detector. A T or P wave has slow slopes and therefore
%   little energy in the QRS band, while a true QRS complex has most of its
%   energy there. The method:
%
%   1. A multilead QRS-band energy e(t) is formed as the sum over leads of the
%      squared band-passed signals (2nd-order Butterworth, 8-40 Hz by
%      default, applied forward and backward so that its maxima stay on the
%      QRS). A broadband energy eb(t) is the sum over leads of the squared
%      signals.
%   2. For every candidate, the maxima of e and eb within +/- half_ms are
%      taken; the references are the ref_percentile-th percentiles of these
%      maxima over all candidates (an upper percentile, so that the reference
%      reflects the true beats even when a fraction of the candidates are
%      false).
%   3. A candidate is removed when its QRS-band energy is below energy_frac
%      times the QRS-band reference, unless its broadband energy reaches
%      broad_frac times the broadband reference: a wide, smooth ectopic beat
%      larger than the others also has little QRS-band energy, but must be
%      kept.
%
% Syntax:
%   [peaks, removed] = peak_det_reject_low_energy(x, fs, peaks)
%   [peaks, removed] = peak_det_reject_low_energy(x, fs, peaks, Name=Value)
%
% Inputs:
%   x: baseline-free ECG, channels x samples matrix (a vector of either
%       orientation is one channel), any unit.
%   fs: sampling frequency in Hz.
%   peaks: R-peak candidate indexes (1-based), vector; they are sorted and
%       duplicates removed.
%   Name-Value options:
%     'energy_frac': a candidate whose QRS-band energy is below this fraction
%         of the QRS-band reference is removed (default 0.02, an amplitude
%         ratio of about 0.14).
%     'broad_frac': ... unless its broadband energy reaches this fraction of
%         the broadband reference (default 1.0, the energy of the reference
%         beats; [] lets the QRS-band energy alone decide).
%     'ref_percentile': percentile of the candidates' energies used as the
%         reference (default 75).
%     'half_ms': half width of the window around each candidate, in ms
%         (default 50).
%     'band': QRS band of the energy, [low high] in Hz (default [8 40]).
%     'min_peaks': with fewer candidates than this, none is removed
%         (default 3).
%     'nyquist_frac': the upper band edge is limited to this fraction of fs
%         (default 0.45), which keeps it below the Nyquist frequency.
%
% Outputs:
%   peaks: kept candidates (1-based), 1 x K row, increasing.
%   removed: removed candidates (1-based), 1 x M row, increasing (empty if
%       none).
%
% Notes:
%   - The thresholds were set on 400 random 12-lead PTB-XL records: the T
%     waves an envelope detector had taken for beats reached at most 0.013 of
%     the QRS-band reference and 0.55 of the broadband one (tall T waves);
%     the true beats at least 0.089 of the QRS-band reference.
%   - A flat signal (zero reference energy) removes nothing.
%   - The zero-phase filter uses the padding rules of scipy.signal.sosfiltfilt
%     (odd extension) and the percentile is numpy's linear one, so MATLAB and
%     Python give the same result.
%
% Example:
%   % Remove T waves detected as beats on a 12-lead ECG
%   % (x: 12 x N, fs = 500 Hz, r: detected R-peaks)
%   [r2, removed] = peak_det_reject_low_energy(x, 500, r);
%
% References:
%   J. Pan and W. J. Tompkins, "A real-time QRS detection algorithm," IEEE
%   Transactions on Biomedical Engineering, vol. 32, no. 3, pp. 230-236,
%   1985. doi:10.1109/TBME.1985.325532 (signal and noise peaks told apart by
%   their level). The energy fractions, the reference percentile and the
%   window used here are not from that paper.
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port with
%       matching results.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    peaks {mustBeNumeric}
    opts.energy_frac (1,1) double = 0.02
    opts.broad_frac {mustBeNumeric} = 1.0
    opts.ref_percentile (1,1) double = 75.0
    opts.half_ms (1,1) double = 50.0
    opts.band (1,2) double = [8.0, 40.0]
    opts.min_peaks (1,1) double = 3
    opts.nyquist_frac (1,1) double = 0.45
end
o = opts;

% One channel per row; peaks as a sorted row of unique integer indexes
x = double(x); fs = double(fs);
if isvector(x), x = x(:).'; end
peaks = unique(fix(double(peaks(:)).'));
removed = zeros(1, 0);
if numel(peaks) < o.min_peaks % too few candidates for a reference
    return
end
% QRS-band energy: sum over leads of the squared zero-phase band-passed signals; the upper edge is kept below
% the Nyquist frequency.
sos = scipy_butter_sos(2, [o.band(1) / (fs / 2), min(o.band(2), o.nyquist_frac * fs) / (fs / 2)], 'bandpass');
e = sum(scipy_sosfiltfilt(sos, x).^2, 1);
n = numel(e);
% Per candidate: the largest QRS-band and broadband energies within +/- half_ms.
h = np_round(o.half_ms * fs / 1000.0);
eb = sum(x .* x, 1);
pe = zeros(1, numel(peaks)); pb = pe;
for i = 1 : numel(peaks)
    r = max(1, peaks(i) - h) : min(n, peaks(i) + h);
    pe(i) = max(e(r));
    pb(i) = max(eb(r));
end
% References: the ref_percentile-th percentile of the candidates' energies.
ref = np_percentile(pe, o.ref_percentile);
ref_b = np_percentile(pb, o.ref_percentile);
% A flat signal gives no reference: nothing is removed.
if ref <= 0 || ref_b <= 0
    return
end
% Kept: enough QRS-band energy, or (when broad_frac is set) a broadband energy as large as the reference beats'.
keep = pe >= o.energy_frac * ref;
if ~isempty(o.broad_frac)
    keep = keep | pb >= o.broad_frac * ref_b;
end
removed = peaks(~keep);
peaks = peaks(keep);
end
