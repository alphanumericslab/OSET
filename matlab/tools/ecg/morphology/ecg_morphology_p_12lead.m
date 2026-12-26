function out = ecg_morphology_p_12lead(delineation, fs, opts)
% ecg_morphology_p_12lead - P-wave shape detections of the average beats of a delineated 12-lead ECG: notches, the notch interval, the terminal P axis, and low-amplitude or undetected P waves.
%
%   - p_notch (per lead): a notch in any part of the P wave (p_wave_notches);
%   - P_notch (per lead): a notch in its positive part;
%   - P_notch_interval_ms (record): the largest interval between the two
%     peaks of a P notch over notch_interval_leads ('widely notched P wave
%     (40 ms or more)', Hancock et al. 2009); 0 when the P waves of those
%     leads have no notch;
%   - P_terminal_axis_deg (record): the frontal axis of the mean level over
%     the last terminal_ms of the P wave (the global P points, else the
%     lead's own), against the P-onset level, in I and aVF ('left axis of the
%     terminal P wave (-30 to -90)');
%   - P_low_amplitude (record): true when no lead has a P wave (all P points
%     absent); with P waves, true when the largest abs(P) over p_low_leads is
%     below p_low_uv ('Reduced PVL1 was defined as a P-wave voltage in lead I
%     less than 0.10 mV', Alexander et al. 2017; applied to the largest P over
%     the twelve leads, not in the paper; p_low_leads = {'I'} is the paper's
%     reading).
%
%   Method. The P wave of every lead's average beat, between the delineator's
%   own P onset and P offset, is the model of one atrial depolarization. (1)
%   Each lead's P wave is split, against its onset level, into positive and
%   negative parts, and each part is searched for a notch: two peaks with a
%   dip between them (p_wave_notches). (2) The notch interval of the record is
%   the largest peak-to-peak interval of a notch over notch_interval_leads
%   ('widely notched P wave (40 ms or more)', Hancock et al. 2009). (3) The
%   terminal P axis is the frontal axis of the last terminal_ms of the P wave
%   in I and aVF ('left axis of the terminal P wave (-30 to -90)', Hancock et
%   al. 2009). (4) The P amplitude is the largest absolute P part over
%   p_low_leads; below p_low_uv it is low ('P-wave voltage in lead I less than
%   0.10 mV', Alexander et al. 2017), and with no P wave in any lead the
%   record has undetected P waves.
%
%   The notch limits of p_wave_notches are not printed in the cited sources;
%   they are parameters (notch_params). The P points read are the
%   delineator's own per-lead points (before the Bayesian fusion); the
%   terminal axis prefers the record's global P points, one window shared by
%   I and aVF.
%
% Syntax:
%   out = ecg_morphology_p_12lead(delineation, fs)
%   out = ecg_morphology_p_12lead(delineation, fs, Name=Value)
%
% Inputs:
%   delineation: The output struct of ecg_delineate_12lead; its ECG must
%       be in microvolts (uV): the absolute thresholds (*_uv, *_uV) are in uV.
%       A delineation built by hand must hold the beats (r_peaks and the
%       beats' points in named_points): the average beats and their points
%       are read only when it has beats
%   fs: Sampling frequency (Hz)
%   Name-Value options:
%   notch_params: Struct of overrides of the p_wave_notches defaults ([] for
%       none). Default: []
%   notch_interval_leads: Leads of P_notch_interval_ms (cell array; all
%       twelve: no source names the leads). Default: the twelve standard leads
%   terminal_ms: The terminal P wave: its last this many ms (ms; the cited
%       source prints no length). Default: 40
%   p_low_uv: Largest abs(P) over p_low_leads below this: low amplitude (uV;
%       []: decided only without P waves). Default: 100
%   p_low_leads: Leads of P_low_amplitude (cell array; all twelve: a P wave
%       low in every lead; {'I'} is the paper's reading). Default: the twelve
%       standard leads
%
% Outputs:
%   out: Struct, always the same fields; [] for a missing flag, NaN for a
%       missing number:
%       leads: 1 x L cell array of the delineated leads
%       p_notch, P_notch: 1 x L cell arrays of true / false / [] (false for an
%           absent P wave; [] where not delineated)
%       P_notch_interval_ms: ms (NaN missing)
%       P_terminal_axis_deg: deg (NaN missing)
%       P_low_amplitude: true without a P wave in any lead, or with the
%           largest abs(P) over p_low_leads below p_low_uv; false; or []
%
%   P_notch_interval_ms is 0 when the P waves of notch_interval_leads have no
%   notch, and NaN when none of those leads is judged. P_terminal_axis_deg is
%   NaN without a P wave in I or aVF. P_low_amplitude is [] without judged
%   leads, without a judged lead among p_low_leads, or with p_low_uv [] and P
%   waves present. A lead whose average beat contains NaN, or whose P wave is
%   shorter than the p_min_samples of p_wave_notches (4 samples by default),
%   is not judged ([] in the per-lead cell arrays); the other leads are
%   measured.
%
% References:
%   E. W. Hancock et al., AHA/ACCF/HRS Recommendations for the standardization
%   and interpretation of the ECG, part V: electrocardiogram changes
%   associated with cardiac chamber hypertrophy, J Am Coll Cardiol
%   2009;53:992-1002. doi:10.1016/j.jacc.2008.12.015 (p. 998: left atrial
%   abnormality).
%   B. Alexander et al., Reduced P-wave voltage in lead I is associated with
%   development of atrial fibrillation in patients with coronary artery
%   disease, J Atr Fibrillation 2017;10:1657. doi:10.4022/jafib.1657.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): A lead whose P wave is shorter than p_min_samples is not
%       judged ([]) and the other leads are measured (the error of
%       p_wave_notches stopped the whole record)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    delineation (1,1) struct
    fs (1,1) double
    opts.notch_params = []
    opts.notch_interval_leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}
    opts.terminal_ms (1,1) double = 40.0
    opts.p_low_uv double {mustBeScalarOrEmpty} = 100.0
    opts.p_low_leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}
end
% A uniform view of the delineation: lead names, average beats and their points.
v = detections_12lead_view(delineation, fs);
npar = opts.notch_params;
% Per-lead notches and P amplitudes; an absent P wave has no notch and zero amplitude.
leads = morph12_p_leads(v);
intervals = containers.Map('KeyType', 'char', 'ValueType', 'any');
amps = containers.Map('KeyType', 'char', 'ValueType', 'any');
pn = containers.Map('KeyType', 'char', 'ValueType', 'any');
pp = containers.Map('KeyType', 'char', 'ValueType', 'any');
n_have = 0;
n_nan = 0;
for q = leads
    if q.absent
        pn(q.lead) = false;
        pp(q.lead) = false;
        intervals(q.lead) = 0.0;
        amps(q.lead) = 0.0;
        continue
    end
    r = detections_12lead_morph(@p_wave_notches, q.beat, v.fs, q.onset, q.offset, npar);
    if isempty(r)
        n_nan = n_nan + 1;
        continue                        % the lead's beat contains NaN: not delineated
    end
    pn(q.lead) = r.any_notch;
    pp(q.lead) = r.positive_notch;
    mi = r.max_interval_ms;
    if isfinite(mi), intervals(q.lead) = mi; else, intervals(q.lead) = 0.0; end   % NaN: no notch
    n_have = n_have + 1;
    % P amplitude of the lead: the largest absolute part (positive or negative) of its P wave.
    a = 0.0;
    if ~isempty(r.parts), a = max(abs([r.parts.amp_uV])); end
    amps(q.lead) = a;
end
% Record-level measures over the selected leads: the widest notch interval, then the P amplitude.
out = struct('leads', {v.leads}, 'p_notch', {detections_12lead_per_lead(v.leads, pn)}, ...
    'P_notch', {detections_12lead_per_lead(v.leads, pp)}, 'P_notch_interval_ms', NaN, ...
    'P_terminal_axis_deg', NaN, 'P_low_amplitude', []);
sel = selected(intervals, opts.notch_interval_leads);
if ~isempty(sel)
    out.P_notch_interval_ms = max(sel);
end
if ~isempty(leads)
    % P waves absent in every judged lead: 'low amplitude or undetected P waves'
    if n_have == 0 && n_nan == 0
        out.P_low_amplitude = true;
    elseif ~isempty(opts.p_low_uv)
        sel_amp = selected(amps, opts.p_low_leads);
        if ~isempty(sel_amp)
            out.P_low_amplitude = max(sel_amp) < opts.p_low_uv;
        end
    end
end
% Terminal P axis from the mean terminal P levels of I and aVF.
out.P_terminal_axis_deg = morph12_p_terminal_axis(v, opts.terminal_ms);
end

function x = selected(values, leads)
% selected - The values of the requested leads that have one, in the order of leads.
%   values is a containers.Map (lead name -> number); leads is a cell array or string array
%   of lead names. Leads not in the map (not delineated, or not judged) are skipped, so the
%   result is 1 x 0 when none of the requested leads has a value.
leads = cellstr(string(leads));
x = zeros(1, 0);
for i = 1 : numel(leads)
    if isKey(values, leads{i})
        x(end + 1) = values(leads{i}); %#ok<AGROW>
    end
end
end
