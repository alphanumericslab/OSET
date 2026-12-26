function out = ecg_morphology_st_t_12lead(delineation, fs, opts)
% ecg_morphology_st_t_12lead - ST segment, T and U wave shape detections and secondary ST-T changes on the average beats of a delineated 12-lead ECG.
%
%   Repolarization is analyzed on the average beat of each lead (over
%   delineation.leads). All ST and T levels are taken against the lead's
%   QRS-onset level, the isoelectric reference of the beat, and the points
%   used are the delineator's own (before the Bayesian fusion). The analysis
%   runs in three stages:
%
%   (1) ST segment, from the J point (QRS offset) to the T onset, or to
%       J + 80 ms but not past the T peak when no T onset is given
%       (st_segment_shape): its curvature (straight, concave up or concave
%       down), its slope over the segment ('horizontal or downsloping'), its
%       course in the 100 ms after J (ascending, horizontal or descending; the
%       early-repolarisation reading, Macfarlane et al. 2015) and, in V1-V3
%       and their high intercostal positions, the Brugada ST types (coved,
%       saddleback). A convex ('domed') ST elevation is an ST segment that is
%       concave downward with the J point above the reference level.
%   (2) T and U waves, from the T onset (else the J point) to the T offset
%       (t_wave_morphology): flat T (abs(peak T) < 0.1 mV, Rautaharju et al.
%       2009), symmetric, biphasic, notched and upright T, and tall and
%       prominent T against tall_t_uv and prominent_t_uv (default 1.0 mV:
%       'T-wave amplitudes for V2 from 1.0 to 1.4 mV have been listed as upper
%       normal thresholds in men ... and from 0.7 up to 1.0 mV in women',
%       Rautaharju et al. 2009; 1.0 mV is where the two ranges meet, the
%       source prints no single limit). The leads with a delineated U peak
%       give the record's T-U fusion ('merged with the T wave') and prominent
%       U wave ('amplitude is greater than that of the T wave').
%   (3) Secondary ST-T changes: among the leads with a dominant QRS deflection
%       of at least secondary_qrs_min_uv and a T wave of at least
%       secondary_t_min_uv, the T wave is opposite to the dominant QRS
%       deflection in at least secondary_min_frac of them and in at least
%       secondary_min_leads leads ('ST and T waves usually opposite in
%       direction to QRS', Surawicz et al. 2009), as in bundle branch block
%       and ventricular pre-excitation.
%
%   Limits that no cited source prints are marked as such in the options.
%
% Syntax:
%   out = ecg_morphology_st_t_12lead(delineation, fs)
%   out = ecg_morphology_st_t_12lead(delineation, fs, Name=Value)
%
% Inputs:
%   delineation: The output struct of ecg_delineate_12lead; its ECG must
%       be in microvolts (uV): the absolute thresholds (*_uv, *_uV) are in uV.
%       A delineation built by hand must hold the beats (r_peaks and the
%       beats' points in named_points): the average beats and their points
%       are read only when it has beats
%   fs: Sampling frequency (Hz)
%   Name-Value options:
%   qrs_window: 'union' or 'lead', the QRS window of a lead (as
%       ecg_morphology_qrs_12lead): the reference level is at its onset, the J
%       point at its offset. Default: 'union'
%   st_params, t_params: Structs of overrides of the st_segment_shape and
%       t_wave_morphology defaults ([] for none). Default: []
%   tall_t_uv: tall_T: T peak against the QRS-onset level at or above this
%       (uV; the upper normal T amplitude of V2 is 1.0-1.4 mV in men and
%       0.7-1.0 mV in women, Rautaharju et al. 2009: 1.0 mV, where the two
%       ranges meet, applied to every lead; []: the name is not supplied).
%       Default: 1000
%   prominent_t_uv: T_prominent: the same reading (uV; []: not supplied).
%       Default: 1000
%   secondary_qrs_min_uv: Smallest dominant QRS deflection of a lead that
%       enters the secondary ST-T test (uV). Not printed in the cited source.
%       Default: 500
%   secondary_t_min_uv: Smallest T wave (abs(T peak) against the QRS-onset
%       level) of a lead that enters the test (uV). Not printed in the cited
%       source. Default: 100
%   secondary_min_frac: Smallest share of the qualifying leads whose T wave
%       is discordant to the QRS (unitless). Empirical. Default: 0.75
%   secondary_min_leads: Smallest number of discordant leads (count).
%       Empirical. Default: 3
%
% Outputs:
%   out: Struct, always the same fields; per-lead entries are 1 x L cell
%       arrays over leads ([] where not delineated):
%       leads: 1 x L cell array of the delineated leads
%       st_shape: ST curvature, 'straight', 'concave_up' or 'concave_down'
%       ST_shape: The slope over the ST segment (st_segment_shape, e.g.
%           'horizontal or downsloping')
%       ST_after_J_shape: 'ascending', 'horizontal' or 'descending' (the
%           100 ms after J)
%       ST_convex: true for a convex ('domed') ST elevation: concave downward
%           with the J point above the reference level
%       ST_morphology: Brugada ST type, 'coved', 'saddleback' or 'other' (V1-V3
%           and their high positions only): the shape, not the Brugada type.
%           'coved' and 'saddleback' need a J elevation of at least
%           st_params.brugada_min_elev_uV (default 50 uV); 'coved' takes
%           st_params.coved_min_elev_uV instead when it is given (uV; 200
%           gives the 5.0.0 label, a coved ST with J >= 2 mm). The type 1
%           criterion ('coved ST-segment elevation >= 2 mm', Antzelevitch et
%           al. 2016, p. 3) is the caller's amplitude test on the lead's ST-J
%           level (e.g. STJ_uV of ecg_features_12lead >= 200) beside the
%           shape. st_params.saddleback_needs_positive_t = false accepts a
%           saddle-back with a negative or flat T (default true)
%       flat_t: abs(peak T) < 0.1 mV
%       symmetric_t, T_symmetrical: symmetric T wave (same value)
%       T_biphasic: T wave with a positive and a negative part
%       t_notch, T_notched: notched T wave (same value)
%       T_upward_inflected: upright T wave
%       tall_T, T_prominent: T peak against the QRS-onset level at or above
%           tall_t_uv and prominent_t_uv
%       TU_fusion, U_prominent: record names, true, false or [] (see Notes)
%       secondary_STT_changes: record name, true, false or []
%
% Notes:
%   A lead without QRS points, or whose average beat contains NaN, gets [].
%   The ST names need a T onset or T peak (the ST end), or a T wave delivered
%   as absent. A T wave delivered as absent is flat, not biphasic, not
%   notched, not upright, not tall; its symmetry is []. Without a T peak or T
%   offset the T shapes are [] and only the height (tall_T, T_prominent) is
%   measured, at the lead's T peak, else at the global T peak. A lead whose T
%   window (T onset, else the J point, to the T offset) is shorter than the
%   t_min_samples of t_wave_morphology (4 samples by default) gets [] for its
%   T names; the other leads are measured. TU_fusion and
%   U_prominent are true when a lead with a U peak shows them, false when U
%   waves were delineated and none was found, [] when no lead's U wave was
%   delineated. secondary_STT_changes is [] without a qualifying lead.
%
%   Errors: the errors of detections_12lead_qrs_leads (an unknown qrs_window).
%
% References:
%   P. M. Rautaharju, B. Surawicz, L. S. Gettes, et al., AHA/ACCF/HRS
%   recommendations for the standardization and interpretation of the
%   electrocardiogram, part IV: the ST segment, T and U waves, and the QT
%   interval, Circulation 2009;119:e241-e250 (also J Am Coll Cardiol
%   2009;53:982-991), doi:10.1161/CIRCULATIONAHA.108.191096 (p. e244: flat
%   T, the upper normal T amplitudes).
%   B. Surawicz, R. Childers, B. J. Deal, L. S. Gettes, et al., AHA/ACCF/HRS
%   recommendations for the standardization and interpretation of the
%   electrocardiogram, part III: intraventricular conduction disturbances,
%   Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095.
%   P. W. Macfarlane et al., The early repolarization pattern: a consensus
%   paper, J Am Coll Cardiol 2015;66:470-477, doi:10.1016/j.jacc.2015.05.033.
%   K. Thygesen et al., Fourth universal definition of myocardial infarction
%   (2018), Circulation 2018;138:e618-e651, doi:10.1161/CIR.0000000000000617.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The global T peak is range-tested after rounding (a peak in the
%         last half sample raised an index error); empirical defaults and the
%         reasons of the T polarity and ST_convex rules documented
%   2026: ST_morphology 'coved' needs a J elevation of at least 200 uV (st_segment_shape coved_min_elev_uV,
%         Brugada type 1; settable through st_params); before: 50 uV, the type 2 floor
%   2026 (v5.1.0): ST_morphology 'coved' is the shape only: J elevation of at least 50 uV (st_segment_shape
%         coved_min_elev_uV now defaults to brugada_min_elev_uV); 5.0.0: 200 uV, st_params.coved_min_elev_uV = 200
%   2026 (v5.1.0): A lead whose T window is shorter than t_min_samples gets [] for its T names and the other
%         leads are measured (the error of t_wave_morphology stopped the whole record)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    delineation (1,1) struct
    fs (1,1) double
    opts.qrs_window = 'union'
    opts.st_params = []
    opts.t_params = []
    opts.tall_t_uv double {mustBeScalarOrEmpty} = 1000.0
    opts.prominent_t_uv double {mustBeScalarOrEmpty} = 1000.0
    opts.secondary_qrs_min_uv (1,1) double = 500.0
    opts.secondary_t_min_uv (1,1) double = 100.0
    opts.secondary_min_frac (1,1) double = 0.75
    opts.secondary_min_leads (1,1) double = 3
end
% The leads of the Brugada ST types: V1-V3 and their positions in the 3rd and 2nd intercostal spaces.
BRUGADA_LEADS = {'V1', 'V2', 'V3', 'V1_ICS3', 'V2_ICS3', 'V3_ICS3', 'V1_ICS2', 'V2_ICS2', 'V3_ICS2'};
% The per-lead names of the function, in output order.
LEAD_NAMES = {'st_shape', 'ST_shape', 'ST_after_J_shape', 'ST_convex', 'ST_morphology', 'flat_t', 'symmetric_t', ...
    'T_symmetrical', 'T_biphasic', 't_notch', 'T_notched', 'T_upward_inflected', 'tall_T', 'T_prominent'};
% Leads whose average beat has a usable QRS window (the reference level is at its onset, J at its offset).
v = detections_12lead_view(delineation, fs);
leads = detections_12lead_qrs_leads(v, opts.qrs_window);
sp = opts.st_params;
tpar = opts.t_params;
lead_det = containers.Map('KeyType', 'char', 'ValueType', 'any');     % lead -> struct of its names

% Stage 1, ST segment: J point (QRS offset) to the T onset, against the QRS-onset level.
for q = leads
    x = q.beat;
    pts = v.avg_points{strcmp(v.leads, q.lead)};
    [ton, tp, ~, absent] = morph12_st_t_points(pts);
    if isnan(ton) && isnan(tp) && ~absent
        continue                        % no T points: the ST end is not known
    end
    lvl = x(round(q.onset));            % isoelectric reference: the level at QRS onset
    r = detections_12lead_morph(@st_segment_shape, x, v.fs, q.offset, sp, 'st_end', ton, 't_peak', tp, ...
        'level', lvl);
    if isempty(r)
        continue                        % the lead's beat contains NaN: not delineated
    end
    d = struct();
    % Convex ('domed') elevation: concave downward with the J point above the reference level ('J-point elevation
    % and convex ("domed") ST segment elevation': convex upward is concave down, elevation is J above the level).
    % A name the shape function leaves undecided ([]) is not set, so the lead reads [] for it.
    if ~isempty(r.curvature)
        d.st_shape = r.curvature;
        d.ST_convex = strcmp(r.curvature, 'concave_down') && r.j_uV > 0;
    end
    if ~isempty(r.slope)
        d.ST_shape = r.slope;
    end
    if ~isempty(r.after_j)
        d.ST_after_J_shape = r.after_j;
    end
    if any(strcmp(q.lead, BRUGADA_LEADS)) && ~isempty(r.brugada)
        d.ST_morphology = r.brugada;
    end
    set_names(lead_det, q.lead, d);
end

% Stage 2, T and U waves: T onset (else the J point) to the T offset. tu and up collect, over the leads with a
% U peak, the T-U fusion and the U taller than T, for the record names.
tu = false(1, 0);
up = false(1, 0);
u_looked = false;                       % some lead's U wave was delineated (u_peak given, a sample or [])
[gtp, gtp_ok] = detections_12lead_number(v.detection_points, 't_peak');    % global T peak, the height fallback
for q = leads
    x = q.beat;
    pts = v.avg_points{strcmp(v.leads, q.lead)};
    [ton, tp, toff, absent] = morph12_st_t_points(pts);
    % A T wave delivered as absent is a flat T (no notch, not biphasic, not upright, not tall); its symmetry is
    % undefined.
    if absent
        d = struct('flat_t', true, 'T_biphasic', false, 't_notch', false, 'T_notched', false, ...
            'T_upward_inflected', false);
        if ~isempty(opts.tall_t_uv), d.tall_T = false; end
        if ~isempty(opts.prominent_t_uv), d.T_prominent = false; end
        set_names(lead_det, q.lead, d);
        continue
    end
    if isnan(tp) || isnan(toff)
        % Without a T peak or offset the shapes are undecided; the height is still read at the lead's T peak, else
        % at the global T peak.
        hp = tp;
        if isnan(hp) && gtp_ok && round(gtp - 1) >= 0 && round(gtp - 1) < numel(x)  % the rounded global T peak lies in the beat
            hp = gtp;
        end
        if ~isnan(hp)
            amp = x(round(hp)) - x(round(q.onset));
            d = struct();
            if ~isempty(opts.tall_t_uv), d.tall_T = amp >= opts.tall_t_uv; end
            if ~isempty(opts.prominent_t_uv), d.T_prominent = amp >= opts.prominent_t_uv; end
            set_names(lead_det, q.lead, d);
        end
        continue
    end
    % T window from the T onset, else from the J point; the U peak (if any) gives the T-U relation.
    lvl = x(round(q.onset));
    if isnan(ton), start = q.offset; else, start = ton; end
    u_looked = u_looked || (isstruct(pts) && isfield(pts, 'u_peak'));
    [u, u_ok] = detections_12lead_number(pts, 'u_peak');
    if ~u_ok, u = NaN; end
    r = detections_12lead_morph(@t_wave_morphology, x, v.fs, start, tp, toff, tpar, 'level', lvl, 'u_peak', u);
    if isempty(r)
        continue                        % the lead's beat contains NaN: not delineated
    end
    d = struct('flat_t', r.flat, 'T_biphasic', r.biphasic, 't_notch', r.notched, 'T_notched', r.notched, ...
        'T_upward_inflected', r.upright);
    if ~isempty(r.symmetric)
        d.symmetric_t = r.symmetric;
        d.T_symmetrical = r.symmetric;
    end
    if ~isempty(opts.tall_t_uv), d.tall_T = r.amp_uV >= opts.tall_t_uv; end
    if ~isempty(opts.prominent_t_uv), d.T_prominent = r.amp_uV >= opts.prominent_t_uv; end
    set_names(lead_det, q.lead, d);
    % Only leads where the T-U relation was measurable vote for the record U names.
    if ~isempty(r.tu_merged)
        tu(end + 1) = r.tu_merged; %#ok<AGROW>
        up(end + 1) = isequal(r.u_taller, true); %#ok<AGROW>
    end
end
% Assemble the per-lead names over all delineated leads ([] where a lead has no value).
out = struct('leads', {v.leads});
for k = LEAD_NAMES
    out.(k{1}) = detections_12lead_per_lead(v.leads, values_of(lead_det, k{1}));
end
% Record U names: true when some lead shows them, false when U waves were looked for and none was found.
out.TU_fusion = [];
out.U_prominent = [];
if ~isempty(tu)
    out.TU_fusion = any(tu);
    out.U_prominent = any(up);
elseif u_looked
    out.TU_fusion = false;
    out.U_prominent = false;
end

% Stage 3, secondary ST-T changes: the T wave against the dominant QRS deflection, in the leads where both are
% clear. n counts the qualifying leads, disc the discordant ones.
n = 0;
disc = 0;
for q = leads
    x = q.beat;
    [~, tp] = morph12_st_t_points(v.avg_points{strcmp(v.leads, q.lead)});
    if isnan(tp)
        continue
    end
    sw = detections_12lead_morph(@qrs_wave_segments, x, v.fs, q.onset, q.offset);
    if isempty(sw)
        continue                        % the lead's beat contains NaN: not measured
    end
    w = sw.waves;
    if isempty(w)
        continue                        % no QRS deflection reaches the wave threshold
    end
    % Largest R (positive wave) and deepest S/Q (negative wave) of the split.
    amp = [w.amp_uV];
    sgn = [w.sign];
    r = max([amp(sgn > 0), 0]);
    s = min([amp(sgn < 0), 0]);
    if r >= -s, dom = r; else, dom = s; end     % dominant deflection: the larger of R and abs(S), with its sign
    lvl = x(round(q.onset));
    % T polarity at the T peak, against the QRS-onset level: the T peak is the T wave's largest deviation, so a
    % biphasic T wave is read by its dominant part.
    t = x(round(tp)) - lvl;
    % Only clear QRS and T deflections qualify; discordant when their signs differ.
    if abs(dom) >= opts.secondary_qrs_min_uv && abs(t) >= opts.secondary_t_min_uv
        n = n + 1;
        disc = disc + ((dom > 0) ~= (t > 0));
    end
end
% Secondary ST-T changes need both a share of the qualifying leads and an absolute number of discordant leads.
if n > 0
    out.secondary_STT_changes = disc >= opts.secondary_min_leads && disc >= opts.secondary_min_frac * n;
else
    out.secondary_STT_changes = [];
end
end

function set_names(lead_det, lead, s)
% set_names - Merge the fields of struct s into the names stored for one lead.
%   lead_det is a containers.Map (a handle object), so the update is visible to the caller without a return
%   value; a name already set for the lead is overwritten by the value in s.
if isKey(lead_det, lead), d = lead_det(lead); else, d = struct(); end
for f = fieldnames(s).'
    d.(f{1}) = s.(f{1});
end
lead_det(lead) = d; %#ok<NASGU>
end

function m = values_of(lead_det, name)
% values_of - Map lead -> value of one name, over the leads that have it.
%   The result feeds detections_12lead_per_lead, which places the values in lead order and [] elsewhere.
m = containers.Map('KeyType', 'char', 'ValueType', 'any');
for l = keys(lead_det)
    d = lead_det(l{1});
    if isfield(d, name)
        m(l{1}) = d.(name);
    end
end
end
