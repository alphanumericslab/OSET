function o = detections_12lead_local_p_search(a, lo, hi, fs, k)
% detections_12lead_local_p_search - Local search for a P wave missed by the record-wide threshold of the atrial envelope.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.local_p_search); not part of the public API.
%
%   The atrial events of atrial_activity_12lead are the peaks of the atrial
%   envelope (the activity of the QRST-cancelled residual) above a
%   record-wide threshold. A small P wave, e.g. the P wave buried before a
%   premature beat, can stay below it. This function looks again in a given
%   window, lo .. hi - 1, of the envelope:
%   1. the local maxima of the envelope in the window, excluding those within
%      local_p_mask_guard_s (s) of the QRS mask (the residue of the QRS
%      cancellation is not a P wave);
%   2. the largest of them is accepted when it reaches k (local_p_noise_k)
%      times the envelope noise and, when the amplitude envelope is given,
%      abs_th_uv (uV) in amplitude;
%   3. its onset is found by walking back from the peak until the envelope
%      falls to local_p_onset_frac of the peak, at most local_p_onset_max_s
%      (s) before it and never into the QRS mask (the onset rule of
%      atrial_peak_detect).
%
%   NaN for a window shorter than three samples (after it is kept one sample
%   inside the record, so every candidate has two neighbours), no finite
%   envelope noise estimate, no local maximum away from the QRS, or a largest
%   peak failing either threshold.
%
% Syntax:
%   o = detections_12lead_local_p_search(a, lo, hi, fs)
%   o = detections_12lead_local_p_search(a, lo, hi, fs, k)
%
% Inputs:
%   a: The working atrial analysis (detections_12lead_atrial_state, or the
%       analysis of atrial_activity_12lead), a struct with fields params
%       (local_p_noise_k, local_p_mask_guard_s, abs_th_uv,
%       local_p_onset_max_s, local_p_onset_frac), info (envelope: 1 x n;
%       noise: scalar; amplitude_envelope: 1 x n, optional or []) and mask
%       (1 x n logical, the masked QRS)
%   lo, hi: First sample and the sample after the last of the window
%       (1-based; rounded half away from zero)
%   fs: Sampling frequency (Hz)
%   k: Noise factor (unitless; [] or omitted: a.params.local_p_noise_k)
%
% Outputs:
%   o: The onset of the P wave found (1-based sample), or NaN
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
p = a.params;
if nargin < 5 || isempty(k)
    k = p.local_p_noise_k;
end
env = a.info.envelope;
noise = a.info.noise;
mask = logical(a.mask);
n = numel(env);
o = NaN;
% Keep one sample on each side inside the envelope so every candidate has two neighbours for the peak test
% (Python 0-based [1, n - 1)).
lo = max(round(lo), 2);
hi = min(round(hi), n);
if hi - lo < c.min_segment_samples || ~isfinite(noise)
    return
end
% Local maxima of the envelope, away from the masked QRS (the QRS cancellation residue is not a P wave).
g = round(p.local_p_mask_guard_s * fs);
pk = zeros(1, 0);
for j = lo + 1 : hi - 2
    if env(j) >= env(j - 1) && env(j) >= env(j + 1) && ~any(mask(max(j - g, 1) : min(j + g, n)))
        pk(end + 1) = j; %#ok<AGROW>
    end
end
if isempty(pk)
    return
end
% The largest one, accepted above the local noise threshold and the absolute amplitude floor.
[~, i] = max(env(pk));
cpk = pk(i);
raw = [];
if isfield(a.info, 'amplitude_envelope')
    raw = a.info.amplitude_envelope;
end
if env(cpk) < k * noise || (~isempty(raw) && raw(cpk) < p.abs_th_uv)
    return
end
% Onset: walk back from the peak until the envelope falls below a fraction of it (not into the QRS mask).
lim = max(cpk - round(p.local_p_onset_max_s * fs), 1);
o = cpk;
while o > lim && env(o) > p.local_p_onset_frac * env(cpk) && ~mask(o - 1)
    o = o - 1;
end
end
