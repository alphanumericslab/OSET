function [r_peaks, energy] = peak_det_refine_multilead(x, fs, peaks, opts)
% peak_det_refine_multilead - Moves R-peak candidates to the main peak of the QRS complex, one global fiducial per beat for all leads
%
%   Envelope-based detectors (e.g. peak_det_likelihood) return the maximum
%   of a power envelope, which can lie tens of milliseconds from the QRS
%   peak. Each candidate is moved to the maximum, within +/- search_ms, of
%   the multilead instantaneous energy sum_l x_l(n)^2 of the baseline-free
%   signals: the sample where the heart vector is largest, i.e. the main QRS
%   peak of all leads at once. The same fiducial in every beat is what the
%   RR intervals and the coherent alignment of the beats for averaging
%   need. Refined peaks closer than refractory_ms (scanned in time order)
%   are merged, the one with the larger energy being kept, since two
%   candidates of the same beat usually converge to nearby samples.
%
% Syntax:
%   [r_peaks, energy] = peak_det_refine_multilead(x, fs, peaks)
%   [r_peaks, energy] = peak_det_refine_multilead(..., Name=Value)
%
% Inputs:
%   x: baseline-free ECG, channels x samples (a vector of either orientation
%       is one channel), any unit.
%   fs: sampling frequency in Hz.
%   peaks: 1-based candidate R-peak indexes (non-integer values are
%       truncated); candidates whose search window lies wholly outside the
%       record are dropped.
%   Name-Value options:
%   search_ms: half width of the search window around each candidate, in
%       ms. Default 100.
%   refractory_ms: refined peaks closer than this are merged, in ms.
%       Default 200 (a 300 bpm upper bound on the heart rate).
%
% Outputs:
%   r_peaks: 1 x K 1-based refined R-peak indexes, strictly increasing.
%   energy: 1 x samples multilead energy sum_l x_l^2, one value per sample
%       (squared unit of x).
%
% Notes:
%   - The baseline must be removed first; otherwise the energy maximum
%     follows the baseline offset rather than the QRS.
%   - In a single lead the energy is x^2, so the refined peak is the sample
%     of largest absolute amplitude (the R or the S wave, whichever is
%     larger).
%
% Example:
%   % Refine the R-peaks of a 12-lead ECG (12 x N, 500 Hz) found by
%   % peak_det_likelihood
%   [~, ~, cand] = peak_det_likelihood(ecg12, 500);
%   r_peaks = peak_det_refine_multilead(ecg12, 500, cand, search_ms=80);
%
% References:
%   Kligfield P, et al. Recommendations for the standardization and
%   interpretation of the electrocardiogram: part I: the electrocardiogram
%   and its technology. Circulation 2007;115(10):1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 (the
%   representative complex requires coherent alignment of the sequential
%   complexes)
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project) and MATLAB port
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
    opts.search_ms (1,1) double = 100.0
    opts.refractory_ms (1,1) double = 200.0
end
search_ms = opts.search_ms;
refractory_ms = opts.refractory_ms;
x = double(x); fs = double(fs);
if isvector(x), x = x(:).'; end
% Instantaneous multilead energy: the squared length of the heart vector at every sample.
energy = sum(x .* x, 1);
n = numel(energy);
h = np_round(search_ms * fs / 1000.0); % half window in samples (NumPy rounding, as Python)
p0 = fix(double(peaks(:)).') - 1; % 0-based
% Each candidate moves to the energy maximum within +/- search_ms (clipped at the record's ends).
out = zeros(1, 0);
for p = p0
    lo = max(0, p - h); hi = min(n, p + h + 1);
    if hi <= lo % a candidate wholly outside the record
        continue
    end
    [~, k] = max(energy(lo + 1 : hi));
    out(end + 1) = lo + k; %#ok<AGROW> lo is 0-based, k 1-based: a 1-based sample
end
out = unique(out);
% Merge refined peaks closer than refractory_ms (scanned in time order): the one with the larger energy stays.
ref = refractory_ms * fs / 1000.0;
kept = zeros(1, 0);
for p = out
    if ~isempty(kept) && p - kept(end) < ref
        if energy(p) > energy(kept(end))
            kept(end) = p;
        end
        continue
    end
    kept(end + 1) = p; %#ok<AGROW>
end
r_peaks = kept;
end
