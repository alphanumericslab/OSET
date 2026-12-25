function [peaks, added] = peak_det_gap_search(x, fs, peaks, opts)
% peak_det_gap_search - Search the long RR gaps of an R-peak series for missed beats.
%
%   Recovers beats that an R-peak detector has missed, typically premature
%   ventricular beats (PVCs) of another shape and polarity, which an
%   envelope-based detector tuned on the dominant beats can skip. The method
%   is a search-back in long RR intervals, in the spirit of Pan and Tompkins
%   (1985):
%
%   1. A multilead QRS-band energy e(t) is formed as the sum over leads of the
%      squared band-passed signals (2nd-order Butterworth, 8-40 Hz by
%      default, applied forward and backward so that its maxima stay on the
%      QRS). A broadband energy eb(t) is the sum over leads of the squared
%      signals.
%   2. The reference energies are the medians, over the given peaks, of the
%      maxima of e and eb within +/- half_s of each peak.
%   3. Every RR gap longer than gap_factor times the median RR interval (of
%      the given peaks) is searched: the maximum of e at least refractory_ms
%      away from both neighbouring peaks is accepted as a beat when it reaches
%      energy_frac of the QRS-band reference, or, as a second chance for wide
%      and smooth ectopic beats that carry little QRS-band energy, when it
%      reaches low_energy_frac of that reference and the maximum of eb within
%      +/- half_s reaches broad_frac of the broadband reference.
%   4. After every added beat the scan restarts, since the new beat splits its
%      gap and the two halves may still hold another missed beat; it stops
%      when no gap yields a beat.
%
%   The accepted samples are energy maxima of the band-passed signals, not
%   necessarily the R-peak sample; refine them with peak_det_refine_multilead
%   when the main QRS peak is needed.
%
% Syntax:
%   [peaks, added] = peak_det_gap_search(x, fs, peaks)
%   [peaks, added] = peak_det_gap_search(x, fs, peaks, Name=Value)
%
% Inputs:
%   x: baseline-free ECG, channels x samples matrix (a vector of either
%       orientation is one channel), any unit.
%   fs: sampling frequency in Hz.
%   peaks: R-peak sample indexes (1-based), vector; they are sorted and
%       duplicates removed.
%   Name-Value options:
%     'gap_factor': a gap longer than gap_factor times the median RR interval
%         is searched (default 1.6).
%     'refractory_ms': minimum distance of a new beat from both neighbouring
%         peaks, in ms (default 250).
%     'energy_frac': minimum QRS-band energy of a new beat, as a fraction of
%         the QRS-band reference (default 0.2).
%     'band': QRS band of the energy, [low high] in Hz (default [8 40]).
%     'low_energy_frac', 'broad_frac': second-chance acceptance: a candidate
%         with at least low_energy_frac of the QRS-band reference is accepted
%         when its broadband energy reaches broad_frac of the broadband
%         reference (defaults 0.05 and 0.5; [] for either disables the second
%         chance, leaving only energy_frac).
%     'min_peaks': with fewer given peaks than this, nothing is searched and
%         the peaks are returned unchanged (default 3).
%     'nyquist_frac': the upper band edge is limited to this fraction of fs
%         (default 0.45), which keeps it below the Nyquist frequency.
%     'half_s': half width, in s, of the window over which the energy maxima
%         are taken around each peak and candidate (default 0.05).
%
% Outputs:
%   peaks: R-peak indexes (1-based) including the added beats, 1 x K row,
%       increasing.
%   added: indexes (1-based) of the added beats, 1 x M row, increasing
%       (empty if none).
%
% Notes:
%   - The thresholds were set on 12-lead PTB-XL records: in record 11177 a
%     3 mV PVC reached 0.16 of the QRS-band reference, which motivates the
%     broadband second chance, while T and P waves stayed below 0.02.
%   - The median RR interval is computed once from the given peaks and is not
%     updated as beats are added.
%   - The zero-phase filter uses the padding rules of scipy.signal.sosfiltfilt
%     (odd extension), so MATLAB and Python give the same energy.
%
% Example:
%   % Add PVCs missed by an envelope-based detector on a 12-lead ECG
%   % (x: 12 x N, fs = 500 Hz, r: detected R-peaks)
%   [r2, added] = peak_det_gap_search(x, 500, r);
%
% References:
%   J. Pan and W. J. Tompkins, "A real-time QRS detection algorithm," IEEE
%   Transactions on Biomedical Engineering, vol. 32, no. 3, pp. 230-236,
%   1985. doi:10.1109/TBME.1985.325532 (search-back in RR intervals longer
%   than 1.66 times the average RR). The gap factor and the energy fractions
%   used here are not from that paper.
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
    opts.gap_factor (1,1) double = 1.6
    opts.refractory_ms (1,1) double = 250.0
    opts.energy_frac (1,1) double = 0.2
    opts.band (1,2) double = [8.0, 40.0]
    opts.low_energy_frac {mustBeNumeric} = 0.05
    opts.broad_frac {mustBeNumeric} = 0.5
    opts.min_peaks (1,1) double = 3
    opts.nyquist_frac (1,1) double = 0.45
    opts.half_s (1,1) double = 0.05
end
o = opts;

% One channel per row; peaks as a sorted row of unique integer indexes
x = double(x); fs = double(fs);
if isvector(x), x = x(:).'; end
peaks = unique(fix(double(peaks(:)).'));
added = zeros(1, 0);
if numel(peaks) < o.min_peaks % too few beats for a median RR
    return
end
% QRS-band energy: sum over leads of the squared zero-phase band-passed signals (no delay, so its maxima stay
% at the QRS); the upper edge is kept below the Nyquist frequency.
sos = scipy_butter_sos(2, [o.band(1) / (fs / 2), min(o.band(2), o.nyquist_frac * fs) / (fs / 2)], 'bandpass');
e = sum(scipy_sosfiltfilt(sos, x).^2, 1);
n = numel(e);
% References: median over the detected peaks of the largest QRS-band and broadband energies within +/- half_s.
half = np_round(o.half_s * fs);
eb = sum(x .* x, 1);
pe = zeros(1, numel(peaks)); pb = pe;
for i = 1 : numel(peaks)
    r = max(1, peaks(i) - half) : min(n, peaks(i) + half);
    pe(i) = max(e(r));
    pb(i) = max(eb(r));
end
ref_e = median(pe);
ref_b = median(pb);
% Median RR of the given peaks (not updated as beats are added) and the refractory distance, in samples.
rr = median(diff(peaks));
gap = np_round(o.refractory_ms * fs / 1000.0);
use_broad = ~isempty(o.low_energy_frac) && ~isempty(o.broad_frac);
changed = true;
% Rescan from the start after every added beat: the new beat splits its gap, which may still hold another beat.
while changed
    changed = false;
    % Only gaps longer than gap_factor times the median RR are searched.
    for i = 1 : numel(peaks) - 1
        a = peaks(i); b = peaks(i + 1);
        if b - a <= o.gap_factor * rr
            continue
        end
        % Candidate: the QRS-band energy maximum at least the refractory distance from both neighbours.
        lo = a + gap; hi = b - gap;
        if hi <= lo % too short for a beat refractory_ms from both
            continue
        end
        [~, j] = max(e(lo : hi));
        kk = lo + j - 1;
        ok = e(kk) >= o.energy_frac * ref_e;
        % Second chance for a wide, smooth ectopic beat: some QRS-band energy and a large broadband energy.
        if ~ok && use_broad && ref_b > 0
            ok = e(kk) >= o.low_energy_frac * ref_e && ...
                max(eb(max(1, kk - half) : min(n, kk + half))) >= o.broad_frac * ref_b;
        end
        if ok
            added(end + 1) = kk; %#ok<AGROW>
            peaks = unique([peaks, kk]);
            changed = true;
            break
        end
    end
end
added = sort(added);
end
