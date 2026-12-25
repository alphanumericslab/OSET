function [chamber, beat_of_spike, beat_paced] = pace_spike_classify(spikes, r_peaks, fs, opts)
% pace_spike_classify - Chamber of each pacemaker stimulus (atrial, ventricular, biventricular) and the paced kind of each beat.
%
%   The chamber is told from the timing of the stimuli relative to the QRS
%   complexes. Each spike is attached to the first beat whose reference
%   point (QRS onset when given, else R peak) follows it by at most
%   max_lead_ms (a spike may also fall up to after_ms after the reference
%   point, as in pseudo-fusion). The beats are searched on their R peaks,
%   which must be finite and increasing; the QRS onset only sets the
%   window (a QRS onset is assumed not to lie after its R peak). A
%   ventricular stimulus is followed at once by the QRS complex it
%   captures; an atrial stimulus precedes it by an AV delay. Hence, with
%   the QRS onset q of the beat:
%     ventricular   q - spike <= v_lead_ms (and >= -after_ms)
%     atrial        v_lead_ms < q - spike <= max_lead_ms
%   With the R peak R only (no QRS onset), the paced QRS is wide and its R
%   peak late, so the last spike of the beat is ventricular when
%   R - spike <= v_lead_r_ms; each earlier spike is then atrial when it
%   precedes the last one by more than bv_ms, else ventricular. When the
%   last spike is farther from R, all spikes of the beat keep an unknown
%   chamber. Two ventricular spikes not more than bv_ms apart are the two
%   stimuli of a biventricular pacemaker ('If two spikes were recorded within
%   50ms of each other, they were deemed to be two ventricular spikes',
%   Jennings et al. 2009). A spike attached to no beat (e.g. a stimulus that
%   does not capture) has an unknown chamber.
%
%   A spike inside the QRS complex of a beat with a known QRS onset, i.e.
%   more than after_ms after that onset but not more than after_ms after the
%   beat's R peak (the QRS end is not an input, so the R peak bounds the QRS
%   here), is attached to no beat (unknown chamber): it is a late
%   ventricular stimulus (pseudo-fusion, or one that falls in the refractory
%   period and does not capture), and attaching it to the next beat, as an
%   early atrial stimulus, would be wrong. With the R peak only (no QRS
%   onset) no spike can be told to lie inside the QRS, and the rule does not
%   apply.
%
% Syntax:
%   [chamber, beat_of_spike, beat_paced] = pace_spike_classify(spikes, r_peaks, fs)
%   [chamber, beat_of_spike, beat_paced] = pace_spike_classify(..., Name=Value)
%
% Inputs:
%   spikes: 1-based sample indexes of the pace spikes, increasing (any
%      orientation; e.g. from pace_spike_detect).
%   r_peaks: 1-based R-peak sample of each beat, finite and increasing (any
%      orientation); otherwise an error is raised.
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   qrs_onsets: 1-based QRS onset sample of each beat, one per R peak (NaN
%      where unknown). Default: [] (all unknown).
%   v_lead_ms: Largest spike-to-QRS-onset interval (ms) of a ventricular
%      stimulus. Default: 50
%   v_lead_r_ms: Largest spike-to-R-peak interval (ms) of a ventricular
%      stimulus when the QRS onset is unknown. Default: 120
%   max_lead_ms: Largest interval (ms) from a spike to the beat it belongs
%      to. Default: 400
%   after_ms: Latest a spike may fall after the QRS onset (or R peak) of its
%      beat (ms); a later spike up to after_ms after the R peak of a beat
%      with a known QRS onset lies inside its QRS and is attached to no beat.
%      Default: 10
%   bv_ms: Ventricular spikes at most this far apart (ms) are biventricular.
%      Default: 50
%
% Outputs:
%   chamber: 1 x spikes cell array of char, per spike: 'atrial',
%      'ventricular', 'biventricular' or 'unknown'.
%   beat_of_spike: 1 x spikes, the 1-based beat each spike belongs to, NaN
%      for none (also for a spike inside the QRS of a beat).
%   beat_paced: 1 x beats cell array of char, per beat: '' (no spike),
%      'atrial', 'ventricular', 'av', 'biventricular' (biventricular, with or
%      without an atrial spike) or 'unknown' (spikes of unknown chamber only).
%
% References:
%   M. Jennings, B. Devine, S. Luo, P. W. Macfarlane, Enhanced software based
%   detection of implanted cardiac pacemaker stimuli, Computers in Cardiology
%   2009;36:833-836: two ventricular stimuli within 50 ms = biventricular
%   pacing.
%   J. A. A. Fairweather, P. Johnston, S. Luo, P. W. Macfarlane, Computer
%   analysis of implanted cardiac pacemaker rhythm, Computers in Cardiology
%   2007;34:193-196: biventricular stimuli 2.28 to 10.95 ms apart, doi:10.1109/CIC.2007.4745454.
%   The timing windows v_lead_ms, v_lead_r_ms, max_lead_ms and after_ms are
%   design choices (not from a printed source).
%
% Revision History:
%   2026: First release in Python (ecg-diagnosis project); MATLAB port,
%       kept in sync with the Python version.
%   2026: The beat of a spike is searched on the R peaks (the QRS onsets,
%       which may be missing for some beats, only set the window); R peaks
%       that are not finite and increasing raise an error.
%   2026: A spike inside the QRS of a beat (more than after_ms after its QRS
%       onset, not more than after_ms after its R peak) is attached to no
%       beat (unknown chamber); it was attached to the next beat, where it
%       was called atrial whenever RR < max_lead_ms.
%
% Authors:
%   Reza Sameni, 2026: Python version and MATLAB port
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    spikes {mustBeNumeric}
    r_peaks {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.qrs_onsets {mustBeNumeric} = []
    opts.v_lead_ms (1,1) double = 50.0
    opts.v_lead_r_ms (1,1) double = 120.0
    opts.max_lead_ms (1,1) double = 400.0
    opts.after_ms (1,1) double = 10.0
    opts.bv_ms (1,1) double = 50.0
end
qrs_onsets = opts.qrs_onsets;
v_lead_ms = opts.v_lead_ms;
v_lead_r_ms = opts.v_lead_r_ms;
max_lead_ms = opts.max_lead_ms;
after_ms = opts.after_ms;
bv_ms = opts.bv_ms;

spikes = double(spikes(:).');
r = double(r_peaks(:).');
nb = numel(r);
if ~all(isfinite(r))
    error('pace_spike_classify:finite', 'r_peaks must be finite');
end
if nb > 1 && ~all(diff(r) > 0)
    error('pace_spike_classify:increasing', 'r_peaks must be increasing');
end
if isempty(qrs_onsets)
    q = nan(1, nb);
else
    q = double(qrs_onsets(:).');
end
% Samples per ms; the reference point of a beat is its QRS onset, else its R peak.
ms = fs / 1000.0;
ref = r;
ref(~isnan(q)) = q(~isnan(q));
ns = numel(spikes);
chamber = repmat({'unknown'}, 1, ns);
beat_of_spike = nan(1, ns); % NaN: no beat
% Beat of each spike: the first beat whose reference point is at most after_ms before the spike, if it follows
% the spike by at most max_lead_ms. The search starts on the R peaks (increasing; a reference point never lies
% after its R peak), then steps over the beats whose QRS onset is still too early. A beat stepped over has its QRS
% onset more than after_ms before the spike and its R peak at most after_ms before it: the spike lies inside that
% beat's QRS and is attached to no beat.
for j = 1 : ns
    s = spikes(j);
    k = search_sorted_left(r, s - after_ms * ms);
    k0 = k;
    while k <= nb && ref(k) < s - after_ms * ms % QRS onset more than after_ms before the spike
        k = k + 1;
    end
    if k == k0 && k <= nb && ref(k) - s <= max_lead_ms * ms
        beat_of_spike(j) = k;
    end
end
beat_paced = repmat({''}, 1, nb);
for k = 1 : nb
    idx = find(beat_of_spike == k);
    if isempty(idx)
        continue
    end
    % With the QRS onset: a spike close before it is ventricular (it captures the QRS), an earlier one atrial.
    if ~isnan(q(k))
        for j = idx
            if q(k) - spikes(j) <= v_lead_ms * ms
                chamber{j} = 'ventricular';
            else
                chamber{j} = 'atrial';
            end
        end
    % R peak only: the last spike is ventricular when close enough before the late R peak of a paced QRS;
    % earlier spikes are atrial when more than bv_ms before it, else ventricular. Otherwise all stay unknown.
    else
        last = idx(end);
        if r(k) - spikes(last) <= v_lead_r_ms * ms
            chamber{last} = 'ventricular';
            for j = idx(1 : end-1)
                if spikes(last) - spikes(j) > bv_ms * ms
                    chamber{j} = 'atrial';
                else
                    chamber{j} = 'ventricular';
                end
            end
        end
    end
    % Two or more ventricular spikes within bv_ms: the two stimuli of a biventricular pacemaker.
    vent = idx(strcmp(chamber(idx), 'ventricular'));
    if numel(vent) >= 2 && spikes(vent(end)) - spikes(vent(1)) <= bv_ms * ms
        chamber(vent) = {'biventricular'};
    end
    % Paced kind of the beat from the chambers of its spikes.
    kinds = chamber(idx);
    if any(strcmp(kinds, 'biventricular'))
        beat_paced{k} = 'biventricular';
    elseif any(strcmp(kinds, 'ventricular')) && any(strcmp(kinds, 'atrial'))
        beat_paced{k} = 'av';
    elseif any(strcmp(kinds, 'ventricular'))
        beat_paced{k} = 'ventricular';
    elseif any(strcmp(kinds, 'atrial'))
        beat_paced{k} = 'atrial';
    else
        beat_paced{k} = 'unknown';
    end
end
end

function k = search_sorted_left(a, v)
% search_sorted_left - 1-based index of the first element of the increasing vector a that is not smaller
% than v (numel(a) + 1 when there is none): a binary search equal to numpy.searchsorted(a, v, side='left') + 1,
% with NaN sorting last as in numpy.
lo = 0; hi = numel(a);
while lo < hi
    mid = lo + floor((hi - lo) / 2);
    am = a(mid + 1);
    if am < v || (isnan(v) && ~isnan(am))
        lo = mid + 1;
    else
        hi = mid;
    end
end
k = lo + 1;
end
