function out = ecg_morphology_qrs_12lead(delineation, fs, opts)
% ecg_morphology_qrs_12lead - QRS shape detections of the average beats of a delineated 12-lead ECG: delta wave, the QRS waves with their notches and slurs, broad and monophasic waves, the end-QRS notch or slur (J wave), the epsilon wave, the precordial transition, the terminal QRS axis and the bizarre QRS.
%
%   Per lead (over delineation.leads), from the lead's average beat; the QRS
%   window is the earliest of the lead's and the global QRS onset to the
%   latest of the two offsets (qrs_window 'union': a lead's own points can cut
%   a slow terminal S wave or a delta wave), or the lead's own points
%   ('lead'):
%   - delta_wave (the common delta-wave test of qrs_delta_wave, from the
%     global QRS onset by default, delta_onset), delta_wave_amp_uV (lead II, 0
%     without a delta wave), delta_wave_polarity (II, III, aVF; the
%     accessory-pathway localisation variables of Fitzpatrick et al. 1994),
%     delta_wave_confidence_pct (the share of the record's beats whose own QRS
%     passes the test in the lead, in percent, rounded to
%     delta_confidence_step_pct);
%   - the QRS waves (qrs_wave_segments) and their notches and slurs
%     (wave_notches): broad_r (the largest positive wave lasts at least
%     broad_r_ms), broad_S (an S wave longer than the R wave or than
%     broad_s_ms: 'S wave of greater duration than R wave or greater than 40
%     ms in leads I and V6', Surawicz et al. 2009; in a lead without an R
%     wave, e.g. a QS complex, only broad_s_ms applies), monophasic_R (one positive
%     wave, no negative wave of monophasic_neg_uv), prominent_R (R taller than
%     S is deep), qrs_m_or_w_shape (two or more positive peaks, or negative
%     troughs), qrs_notch ('+' a notch or slur in a positive wave, '-' in a
%     negative wave, 'none'), qrs_notched (a notch in any wave, or an R'
%     wave), QRS_notch_after_R_peak, R_notch, r_notch_count,
%     R_notched_or_slurred (the largest positive wave has a notch or slur,
%     or is plateau-topped with plateau_is_slur, whatever its width) and
%     R_broad_notched_slurred (the same R is also broad, broad_r: 'monophasic
%     notched or plateau-topped R waves', Hancock et al. 2009);
%   - J_wave_kind ('notch', 'slur', 'none'; terminal_qrs_notch_slur,
%     Macfarlane et al. 2015), Jp_amp_uV (Jp against the QRS-onset level, 0
%     without one), end_qrs_notch_or_slur, end_qrs_notch_amp_uV (the Jo level,
%     0 without one);
%   - epsilon_wave (V1-V3; epsilon_wave_detect from the QRS offset to the T
%     onset).
%   Record: delta_wave_frontal_axis_deg (from the delta levels of I and aVF),
%   delta_wave_beats_count (beats whose own QRS passes the delta test in
%   beat_delta_min_leads leads), QRS_equiphasic (every limb lead equiphasic
%   within equiphasic_tol), qrs_transition (precordial_transition),
%   tall_biphasic_RS_several_leads (an equiphasic lead with R + |S| of at
%   least tall_rs_uv, the Katz-Wachtel voltage, in tall_rs_min_leads leads),
%   QRS_bizarre (the Brugada criteria of ventricular origin: no RS complex in
%   V1-V6, or an RS interval above bizarre_rs_interval_ms in a precordial lead
%   with one, i.e. the longest RS interval of V1-V6 is above it; Brugada et
%   al. 1991; the RS complex and its interval are those of rs_interval with
%   bizarre_rs_definition: by default an R wave followed by an S wave only, so
%   that QR, QRS, QS, monophasic R and rSR' complexes are not RS complexes,
%   measured from the onset of the R wave to the nadir of the S wave),
%   QRS_terminal_axis_deg (the frontal axis of the mean level over the last
%   terminal_ms of the QRS in I and aVF).
%
%   Method. Each lead's average beat is analyzed in its QRS window
%   (qrs_window) in four stages. (1) Delta wave: the slurred initial upstroke
%   of ventricular pre-excitation is tested from the global QRS onset, where
%   the pre-excited activation starts (a lead's own onset can lie after its
%   delta wave), by qrs_delta_wave (levels a fixed time after the onset
%   against fractions of the peak level); the test is also run on every
%   beat's own QRS, giving the number of beats with a delta wave in
%   beat_delta_min_leads leads and the per-lead share of such beats. (2) QRS
%   waves: the QRS is split against its onset level into its deflections (Q,
%   R, S, R', S'; qrs_wave_segments), and each wave is searched for notches (a
%   reversal of the slope inside the wave) and slurs (a marked flattening
%   without reversal; wave_notches). The per-lead shape names follow from the
%   waves and their notches: broad, monophasic and prominent R, broad S (RBBB,
%   Surawicz et al. 2009), M or W shape, notched R and the 'monophasic notched
%   or plateau-topped R waves' of LBBB (Hancock et al. 2009); and record names
%   from the R and S amplitudes: equiphasic limb leads, the precordial
%   transition, tall biphasic R/S complexes (the Katz-Wachtel voltage), the
%   bizarre QRS of ventricular origin (Brugada et al. 1991) and the terminal
%   QRS axis. (3) J wave: a notch or slur on the downslope of the terminal R
%   wave, with its Jo and Jp levels (terminal_qrs_notch_slur; Macfarlane et
%   al. 2015). (4) Epsilon wave: a small deflection between the QRS end and
%   the T onset in V1-V3 (epsilon_wave_detect; Drezner et al. 2017).
%
%   A lead without QRS points, or a test that cannot be applied, leaves the
%   name missing (never guessed). The points read are the delineator's own
%   (before the Bayesian fusion). Limits that no cited source prints are
%   marked as such in the options.
%
% Syntax:
%   out = ecg_morphology_qrs_12lead(delineation, fs)
%   out = ecg_morphology_qrs_12lead(delineation, fs, Name=Value)
%
% Inputs:
%   delineation: The output struct of ecg_delineate_12lead; its ECG must
%       be in microvolts (uV): the absolute thresholds (*_uv, *_uV) are in uV.
%       A delineation built by hand must hold the beats (r_peaks and the
%       beats' points in named_points): the average beats and their points
%       are read only when it has beats
%   fs: Sampling frequency (Hz)
%   Name-Value options:
%   qrs_window: 'union' or 'lead', the QRS window of a lead: the union of its
%       own and the global QRS points, or its own. Default: 'union'
%   delta_params, waves_params, notch_params, jwave_params, epsilon_params:
%       Structs of overrides of the defaults of qrs_delta_wave,
%       qrs_wave_segments, wave_notches, terminal_qrs_notch_slur and
%       epsilon_wave_detect ([] for none). Default: []
%   delta_onset: 'global' or 'lead', the QRS onset of the delta test: the
%       global one (where the pre-excited activation starts) or the lead's.
%       Default: 'global'
%   beat_delta_min_leads: A beat with a delta wave passes the test in at
%       least this many leads (count; no source gives the count of leads for
%       a beat; 3, the record-level 'three or more of 12 leads' applied to one
%       beat). Default: 3
%   beat_delta_pad_ms: Margin added on both sides of a beat's own QRS for
%       its delta test, so that the test sees the baseline before the
%       upstroke (ms). Empirical (no record). Default: 50
%   broad_r_ms: A broad R wave lasts at least this (ms; between the R widths
%       of PTB-XL normal and LBBB records). Default: 70
%   broad_s_ms: A broad S wave lasts longer than this (ms; RBBB, Surawicz et
%       al. 2009). Default: 40
%   monophasic_neg_uv: A monophasic R has no negative wave this deep (uV; not
%       printed in the cited source). Empirical (no record). Default: 50
%   equiphasic_tol: Equiphasic: abs(R - abs(S)) at most this times (R +
%       abs(S)) (unitless; not printed in the cited source). Empirical (no
%       record). Default: 0.2
%   transition_tol: Tolerance of precordial_transition (unitless).
%       Default: 0.1
%   terminal_ms: The terminal QRS: its last this many ms (ms; the cited
%       source does not say which part is terminal). Default: 40
%   tall_rs_uv: Tall biphasic R/S: R + abs(S) at least this (uV; the
%       Katz-Wachtel 5.0 mV; []: not supplied). Default: 5000
%   tall_rs_min_leads: 'Several leads' (count; the cited source prints no
%       number). Default: 3
%   bizarre_reading: 'brugada1991' or [] (not supplied), the reading of
%       QRS_bizarre. Default: 'brugada1991'
%   bizarre_rs_interval_ms: RS interval of ventricular origin (ms; 'an RS
%       interval of more than 100 msec in one precordial lead', Brugada et
%       al. 1991, doi:10.1161/01.CIR.83.5.1649). Default: 100
%   delta_confidence_step_pct: Rounding step of delta_wave_confidence_pct (%;
%       a probability exported in steps of 10 %). Default: 10
%   plateau_is_slur: A plateau-topped R counts as notched or slurred
%       (R_notched_or_slurred; R_broad_notched_slurred when it is also
%       broad). Default: true
%   bizarre_rs_definition: 'brugada' or 'any_r_then_s': which complex is an
%       RS complex and where its interval starts (rs_definition of
%       rs_interval). 'brugada' (Brugada et al. 1991,
%       doi:10.1161/01.CIR.83.5.1649): an R wave followed by an S wave and
%       nothing else ('Complexes with QR, QRS, QS, monophasic R, or rSR
%       morphology are not considered RS complexes'), from the onset of the R
%       wave to the nadir of the S wave. 'any_r_then_s': the behavior of OSET
%       5.0.0, any first positive wave followed by an S wave (qRS and rSR'
%       counted), from the QRS onset. Default: 'brugada'
%
% Outputs:
%   out: Struct, always the same fields; per-lead entries over leads: 1 x L
%       cell arrays ([] where not delineated) for the flags and labels, 1 x L
%       double rows (NaN where not delineated) for the numbers:
%       leads: 1 x L cell array of the delineated leads
%       delta_wave, broad_r, broad_S, monophasic_R, prominent_R,
%           qrs_m_or_w_shape, qrs_notched, QRS_notch_after_R_peak, R_notch,
%           R_notched_or_slurred, R_broad_notched_slurred,
%           end_qrs_notch_or_slur, epsilon_wave: cell arrays of true / false
%           / []
%       qrs_notch: cell array of '+', '-', 'none' or []
%       J_wave_kind: cell array of 'notch', 'slur', 'none' or []
%       delta_wave_amp_uV (lead II only), delta_wave_polarity (+1, -1, or 0
%           for isoelectric initial forces, within polarity_iso_uV of
%           delta_params; II, III and aVF only), delta_wave_confidence_pct, r_notch_count,
%           Jp_amp_uV, end_qrs_notch_amp_uV: double rows
%       delta_wave_frontal_axis_deg, QRS_terminal_axis_deg: deg (NaN missing)
%       delta_wave_beats_count: NaN without beats with QRS points
%       QRS_equiphasic, tall_biphasic_RS_several_leads, QRS_bizarre: true,
%           false or []
%       qrs_transition: The precordial transition (precordial_transition), or
%           []
%       waves: 1 x L cell array: the result of qrs_wave_segments of the lead
%           (level, waves), each wave with the field shape (its wave_notches
%           result; 1-based samples), or []
%
%   A lead without QRS points, whose average beat contains NaN, or for which
%   a test cannot be applied gets [] (flags, labels) or NaN (numbers):
%   nothing is guessed. A lead with an isoelectric QRS (no wave) has no shape
%   names. QRS_equiphasic needs all six limb leads, qrs_transition V1-V4,
%   QRS_bizarre all six precordial leads; otherwise they are [].
%   QRS_terminal_axis_deg uses the global QRS points, else the per-lead
%   terminal levels of I and aVF; NaN without either. Only the delineator's
%   own points are read (before the Bayesian fusion).
%
%   Errors: ecg_morphology_qrs_12lead:delta_onset for an unknown delta_onset;
%   ecg_morphology_qrs_12lead:bizarre_rs_definition for an unknown
%   bizarre_rs_definition;
%   ecg_morphology_qrs_12lead:bizarre_reading for an unknown bizarre_reading
%   (raised only with all six precordial leads); the errors of
%   detections_12lead_qrs_leads (an unknown qrs_window).
%
% References:
%   B. Surawicz et al., AHA/ACCF/HRS Recommendations for the standardization
%   and interpretation of the ECG, part III: intraventricular conduction
%   disturbances, Circulation 2009;119:e235-e240.
%   doi:10.1161/CIRCULATIONAHA.108.191095 (p. e237: RBBB, the broad S wave).
%   E. W. Hancock et al., AHA/ACCF/HRS Recommendations for the standardization
%   and interpretation of the ECG, part V: electrocardiogram changes
%   associated with cardiac chamber hypertrophy, J Am Coll Cardiol
%   2009;53:992-1002. doi:10.1016/j.jacc.2008.12.015 (p. 995: the LBBB
%   definitions).
%   P. Brugada, J. Brugada, L. Mont, J. Smeets, E. W. Andries, A new approach
%   to the differential diagnosis of a regular tachycardia with a wide QRS
%   complex, Circulation 1991;83(5):1649-1659. doi:10.1161/01.CIR.83.5.1649
%   (the RS complex, the RS interval and its 100 ms limit).
%   P. W. Macfarlane et al., The early repolarization pattern: a consensus
%   paper, J Am Coll Cardiol 2015;66:470-477. doi:10.1016/j.jacc.2015.05.033.
%   N. Owsianka et al., Electrocardiographic markers of hypertrophy in
%   children: revisiting R/S overlap and the Katz-Wachtel phenomenon, Front
%   Pediatr 2025;13:1713053. doi:10.3389/fped.2025.1713053 (Katz-Wachtel
%   voltage, 5.0 mV).
%   J. A. Drezner et al., International criteria for electrocardiographic
%   interpretation in athletes: consensus statement, Br J Sports Med
%   2017;51:704-731. doi:10.1136/bjsports-2016-097331 (epsilon wave, V1-V3).
%   A. P. Fitzpatrick, R. P. Gonzales, M. D. Lesh, G. W. Modin, R. J. Lee,
%   M. M. Scheinman, New algorithm for the localization of accessory
%   atrioventricular connections using a baseline electrocardiogram, J Am
%   Coll Cardiol 1994;23:107-116. doi:10.1016/0735-1097(94)90508-8 (delta
%   wave amplitude in II, polarities in II, III and aVF, frontal axis).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The precordial transition gets V1 up to the first missing lead (with V5 missing, V6 was passed as V5);
%         beat_delta_pad_ms exposed as a parameter (default unchanged); empirical defaults marked as such
%   2026: R_notched_or_slurred is a notched or slurred (or plateau-topped) R of any width; it was the same as
%         R_broad_notched_slurred (broad R only), which is unchanged
%   2026 (v5.1.0): broad_S: the comparison with the R wave applies only when the lead has an R wave (every QS
%         complex and every S wave of a lead without R was broad, whatever its width); help: delta_wave_polarity
%         can be 0 (isoelectric)
%   2026 (v5.1.0): QRS_bizarre: the RS complex of Brugada et al. 1991 (rs_interval, rs_definition 'brugada': no Q
%         wave before the R wave, no R' after the S wave; a qRS or rSR' complex was counted as an RS complex and
%         the interval of a qRS complex included its Q wave); bizarre_rs_definition 'any_r_then_s' gives the 5.0.0
%         behavior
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
    opts.delta_params = []
    opts.waves_params = []
    opts.notch_params = []
    opts.jwave_params = []
    opts.epsilon_params = []
    opts.delta_onset = 'global'
    opts.beat_delta_min_leads (1,1) double = 3
    opts.broad_r_ms (1,1) double = 70.0
    opts.broad_s_ms (1,1) double = 40.0
    opts.monophasic_neg_uv (1,1) double = 50.0
    opts.equiphasic_tol (1,1) double = 0.2
    opts.transition_tol (1,1) double = 0.1
    opts.terminal_ms (1,1) double = 40.0
    opts.tall_rs_uv double {mustBeScalarOrEmpty} = 5000.0
    opts.tall_rs_min_leads (1,1) double = 3
    opts.bizarre_reading = 'brugada1991'
    opts.bizarre_rs_interval_ms (1,1) double = 100.0
    opts.delta_confidence_step_pct (1,1) double = 10.0
    opts.plateau_is_slur (1,1) logical = true
    opts.beat_delta_pad_ms (1,1) double = 50.0
    opts.bizarre_rs_definition = 'brugada'
end
PERCENT = 100.0;                        % % per unit
LIMB = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF'};
PRECORDIAL = {'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
TRANSITION_LEADS = PRECORDIAL(1 : 4);   % the precordial leads needed for the transition: V1-V4
EPSILON_LEADS = {'V1', 'V2', 'V3'};     % 'in leads V1-V3' (Drezner et al. 2017)
% the per-lead names of the function, by kind
LEAD_FLAGS = {'delta_wave', 'broad_r', 'broad_S', 'monophasic_R', 'prominent_R', 'qrs_m_or_w_shape', ...
    'qrs_notched', 'QRS_notch_after_R_peak', 'R_notch', 'R_notched_or_slurred', 'R_broad_notched_slurred', ...
    'end_qrs_notch_or_slur', 'epsilon_wave'};
LEAD_LABELS = {'qrs_notch', 'J_wave_kind'};
LEAD_NUMBERS = {'delta_wave_amp_uV', 'delta_wave_polarity', 'delta_wave_confidence_pct', 'r_notch_count', ...
    'Jp_amp_uV', 'end_qrs_notch_amp_uV'};
c = detections_12lead_constants();
% Only the two onset readings of the delta test exist; an unknown one is an error, not a silent default.
if ~((ischar(opts.delta_onset) || (isstring(opts.delta_onset) && isscalar(opts.delta_onset))) && ...
        any(strcmp(opts.delta_onset, {'global', 'lead'})))
    error('ecg_morphology_qrs_12lead:delta_onset', 'delta_onset: ''%s'' is not ''global'' or ''lead''', ...
        char(strjoin(string(opts.delta_onset))));
end
% Only the two RS definitions of rs_interval exist.
rs_definition = opts.bizarre_rs_definition;
if ~((ischar(rs_definition) || (isstring(rs_definition) && isscalar(rs_definition))) && ...
        any(strcmp(rs_definition, {'brugada', 'any_r_then_s'})))
    error('ecg_morphology_qrs_12lead:bizarre_rs_definition', ...
        'bizarre_rs_definition: ''%s'' is not ''brugada'' or ''any_r_then_s''', char(strjoin(string(rs_definition))));
end
% The view of the delineation (average beats, their points, the record points) and the QRS window of each lead
v = detections_12lead_view(delineation, fs);
leads = detections_12lead_qrs_leads(v, opts.qrs_window);
dp = opts.delta_params;
lead_det = containers.Map('KeyType', 'char', 'ValueType', 'any');     % lead -> struct of its names

% Delta wave: the common test on the average beat, from the global QRS onset (pre-excitation start)
res = containers.Map('KeyType', 'char', 'ValueType', 'any');
[g_on, g_on_ok] = detections_12lead_number(v.detection_points, 'qrs_onset');
use_global = strcmp(opts.delta_onset, 'global') && g_on_ok;
for q = leads
    on = q.onset;
    % The pre-excited activation starts at the global QRS onset (a lead's own onset can lie after its delta
    % wave); a global onset past the lead's offset is not this lead's QRS
    if use_global && g_on < q.offset
        on = g_on;
    end
    r = detections_12lead_morph(@qrs_delta_wave, q.beat, v.fs, on, q.offset, dp);
    if isempty(r)
        continue                        % the lead's beat contains NaN: not delineated
    end
    res(q.lead) = r;
    if ~isempty(r.present)
        set_name(lead_det, q.lead, 'delta_wave', logical(r.present));
    end
    if strcmp(q.lead, 'II') && ~isempty(r.present)
        if r.present, amp = r.amp_uV; else, amp = 0.0; end
        set_name(lead_det, q.lead, 'delta_wave_amp_uV', amp);
    end
    if any(strcmp(q.lead, {'II', 'III', 'aVF'})) && ~isnan(r.polarity)
        set_name(lead_det, q.lead, 'delta_wave_polarity', r.polarity);
    end
end
% record names start missing (NaN or []) and are filled only where they can be measured
rec = struct('delta_wave_frontal_axis_deg', NaN, 'delta_wave_beats_count', NaN, 'QRS_equiphasic', [], ...
    'qrs_transition', [], 'tall_biphasic_RS_several_leads', [], 'QRS_bizarre', [], 'QRS_terminal_axis_deg', NaN);
% delta axis from the signed delta levels of I and aVF (Fitzpatrick et al. 1994)
if all(isKey(res, {'I', 'aVF'})) && isfinite(res('I').amp_uV) && isfinite(res('aVF').amp_uV)
    ax = ecg_frontal_axis(res('I').amp_uV, res('aVF').amp_uV);
    if isfinite(ax)
        rec.delta_wave_frontal_axis_deg = ax;
    end
end
% beat by beat: the count of pre-excited beats and, per lead, the share of beats with a delta wave
flags = morph12_qrs_beat_delta_flags(v, dp, opts.beat_delta_pad_ms);
if ~isempty(flags)
    rec.delta_wave_beats_count = sum(sum(flags, 2) >= opts.beat_delta_min_leads);
    step = opts.delta_confidence_step_pct;
    for i = 1 : numel(v.leads)
        pct = PERCENT * mean(flags(:, i));
        set_name(lead_det, v.leads{i}, 'delta_wave_confidence_pct', step * round(pct / step));
    end
end

% QRS waves, notches, slurs: the deflections of each lead, then the notches and slurs inside each
np_ = opts.notch_params;
wp = opts.waves_params;
rs = containers.Map('KeyType', 'char', 'ValueType', 'any');
eq = containers.Map('KeyType', 'char', 'ValueType', 'any');
terminal = containers.Map('KeyType', 'char', 'ValueType', 'any');
rsi = containers.Map('KeyType', 'char', 'ValueType', 'any');
waves_out = containers.Map('KeyType', 'char', 'ValueType', 'any');
for q = leads
    x = q.beat;
    on = q.onset;
    off = q.offset;
    sw = detections_12lead_morph(@qrs_wave_segments, x, v.fs, on, off, wp);
    waves_out(q.lead) = sw;
    if isempty(sw)
        continue                        % the lead's beat contains NaN: not delineated
    end
    waves = sw.waves;
    base = sw.level;
    if isempty(waves)
        continue                        % an isoelectric QRS: shapes undecided, left out
    end
    shapes = cell(1, numel(waves));
    for j = 1 : numel(waves)
        w = waves(j);
        shapes{j} = detections_12lead_morph(@wave_notches, x, v.fs, w.start, w.end, w.sign, base, np_);
    end
    if any(cellfun(@isempty, shapes))
        continue                        % the lead's beat contains NaN: not delineated
    end
    for j = 1 : numel(waves)
        waves(j).shape = shapes{j};
    end
    sw.waves = waves;
    waves_out(q.lead) = sw;
    % R and S amplitudes: equiphasic test, precordial transition, RS interval (Brugada criteria)
    sgn = [waves.sign];
    pos = waves(sgn > 0);
    neg = waves(sgn < 0);
    big_r = [];
    if ~isempty(pos)
        [~, k] = max([pos.amp_uV]);    % the first of equal maxima, as Python's max
        big_r = pos(k);
    end
    [r_amp, s_amp] = morph12_qrs_r_s(waves);
    rs(q.lead) = [r_amp, s_amp];
    if any(strcmp(q.lead, PRECORDIAL))
        rsi(q.lead) = rs_interval(waves, on, v.fs, rs_definition);
    end
    % equiphasic: R and abs(S) nearly equal, abs(R - abs(S)) <= equiphasic_tol * (R + abs(S)) (s_amp <= 0)
    tot = r_amp - s_amp;
    eq(q.lead) = tot > 0 && abs(r_amp + s_amp) <= opts.equiphasic_tol * tot;
    d = struct();
    % wave widths and polarity: broad R (LBBB), broad S (RBBB: longer than R or than broad_s_ms), monophasic R
    d.broad_r = ~isempty(big_r) && big_r.dur_ms >= opts.broad_r_ms;
    r_dur = 0.0;
    if ~isempty(big_r), r_dur = big_r.dur_ms; end
    s_waves = neg(startsWith({neg.name}, 'S') | strcmp({neg.name}, 'QS'));
    % (the comparison with the R wave applies only when the lead has an R wave: a QS complex, or an S wave
    % without R, is broad only when longer than broad_s_ms)
    d.broad_S = any((~isempty(big_r) & [s_waves.dur_ms] > r_dur) | [s_waves.dur_ms] > opts.broad_s_ms);
    d.monophasic_R = isscalar(pos) && ~any(abs([neg.amp_uV]) >= opts.monophasic_neg_uv);
    d.prominent_R = r_amp > 0 && r_amp > abs(s_amp);
    % notches and slurs: M (two positive peaks) or W shape; a positive-wave notch gives '+' before a negative one.
    % A notch is a reversal of the slope inside a wave, a local peak that does not cross the baseline, so it
    % counts as a peak: a notched R has the M shape
    n_pos_notch = count_of(pos, 'notches');
    n_neg_notch = count_of(neg, 'notches');
    n_pos_slur = count_of(pos, 'slurs');
    n_neg_slur = count_of(neg, 'slurs');
    d.qrs_m_or_w_shape = (numel(pos) + n_pos_notch >= 2) || (numel(neg) + n_neg_notch >= 2);
    if n_pos_notch || n_pos_slur
        d.qrs_notch = '+';
    elseif n_neg_notch || n_neg_slur
        d.qrs_notch = '-';
    else
        d.qrs_notch = 'none';
    end
    d.qrs_notched = n_pos_notch > 0 || n_neg_notch > 0 || numel(pos) >= 2;     % an R' (rSR') counts as notched
    % 'after the R peak' refers to the first R wave; an R' is itself a second peak after it (rSR')
    if ~isempty(pos)
        r1 = pos(1);
        after = ~isempty(r1.shape.notches) && any([r1.shape.notches.index] > r1.shape.peak);
        d.QRS_notch_after_R_peak = after || numel(pos) >= 2;
    else
        d.QRS_notch_after_R_peak = false;
    end
    d.R_notch = n_pos_notch > 0;
    d.r_notch_count = n_pos_notch;
    % A notched, slurred or plateau-topped R (any width); the LBBB R is also broad
    ns = ~isempty(big_r) && (~isempty(big_r.shape.notches) || ~isempty(big_r.shape.slurs) ...
        || (opts.plateau_is_slur && ~isempty(big_r.shape.plateau)));
    d.R_notched_or_slurred = ns;                      % any width
    d.R_broad_notched_slurred = d.broad_r && ns;      % broad R only
    set_names(lead_det, q.lead, d);
    % per-lead terminal QRS level: the fallback of the terminal axis without global QRS points; the mean over the
    % last terminal_ms of the QRS (the whole QRS when shorter) against the QRS-onset sample
    k = round(opts.terminal_ms * v.fs / c.ms_per_s);
    lo = max(round(off) - k, round(on));
    terminal(q.lead) = mean(x(lo : min(round(off), numel(x)))) - x(round(on));  % min: Python slicing
end
% record names from the per-lead R and S amplitudes
if all(isKey(eq, LIMB))
    rec.QRS_equiphasic = all(cellfun(@(l) eq(l), LIMB));
end
if all(isKey(rs, TRANSITION_LEADS))
    % precordial_transition reads its inputs as V1, V2, ... by position: V1 up to the first missing lead
    k_miss = find(~isKey(rs, PRECORDIAL), 1);
    if isempty(k_miss), k_miss = numel(PRECORDIAL) + 1; end
    pl = PRECORDIAL(1 : k_miss - 1);
    a = cell2mat(cellfun(@(l) rs(l), pl, 'UniformOutput', false).');
    rec.qrs_transition = precordial_transition(a(:, 1).', a(:, 2).', struct('equiphasic_tol', opts.transition_tol));
end
% tall biphasic R/S: equiphasic leads with R + abs(S) of the Katz-Wachtel voltage
if ~isempty(opts.tall_rs_uv) && rs.Count > 0
    n_tall = 0;
    for l = keys(rs)
        a = rs(l{1});
        n_tall = n_tall + (eq(l{1}) && a(1) - a(2) >= opts.tall_rs_uv);
    end
    rec.tall_biphasic_RS_several_leads = n_tall >= opts.tall_rs_min_leads;
end
rec.QRS_bizarre = morph12_qrs_bizarre(rsi, opts.bizarre_reading, opts.bizarre_rs_interval_ms);
ax = morph12_qrs_terminal_axis(v, opts.terminal_ms);
if ~isnan(ax)
    rec.QRS_terminal_axis_deg = ax;
elseif all(isKey(terminal, {'I', 'aVF'}))
    a = ecg_frontal_axis(terminal('I'), terminal('aVF'));
    if isfinite(a)
        rec.QRS_terminal_axis_deg = a;
    end
end

% End-QRS notch or slur (J wave) on the downslope of the terminal R wave; no terminal R: left out
jp = opts.jwave_params;
for q = leads
    r = detections_12lead_morph(@terminal_qrs_notch_slur, q.beat, v.fs, q.onset, q.offset, jp);
    if isempty(r) || isempty(r.kind)
        continue
    end
    set_names(lead_det, q.lead, struct('J_wave_kind', r.kind, 'Jp_amp_uV', r.jp_uV, ...
        'end_qrs_notch_or_slur', ~strcmp(r.kind, 'none'), 'end_qrs_notch_amp_uV', r.jo_uV));
end

% Epsilon wave, V1-V3, from the QRS offset to the lead's T onset (else the detector's own search limit)
ep = opts.epsilon_params;
for q = leads
    if ~any(strcmp(q.lead, EPSILON_LEADS))
        continue
    end
    [t_on, t_ok] = detections_12lead_number(v.avg_points{strcmp(v.leads, q.lead)}, 't_onset');
    if ~t_ok, t_on = NaN; end
    r = detections_12lead_morph(@epsilon_wave_detect, q.beat, v.fs, q.offset, ep, 'st_end', t_on);
    if ~isempty(r) && ~isempty(r.present)
        set_name(lead_det, q.lead, 'epsilon_wave', logical(r.present));
    end
end

% Fixed field set: per-lead cell arrays and rows over the leads, [] or NaN where not delineated
out = struct('leads', {v.leads});
for k = [LEAD_FLAGS, LEAD_LABELS]
    out.(k{1}) = detections_12lead_per_lead(v.leads, values_of(lead_det, k{1}));
end
for k = LEAD_NUMBERS
    out.(k{1}) = detections_12lead_per_lead(v.leads, values_of(lead_det, k{1}), as_float=true);
end
for k = fieldnames(rec).'
    out.(k{1}) = rec.(k{1});
end
out.waves = detections_12lead_per_lead(v.leads, waves_out);
end

function n = count_of(waves, name)
% count_of - Total number of notches (name 'notches') or slurs ('slurs') found by wave_notches over a set of
% waves, read from the shape field each wave carries.
n = 0;
for j = 1 : numel(waves)
    n = n + numel(waves(j).shape.(name));
end
end

function set_name(lead_det, lead, name, value)
% set_name - Store one per-lead name. lead_det is a containers.Map (a handle object) from the lead to a struct
% of its names, so the update is seen by the caller without a return value.
if isKey(lead_det, lead), d = lead_det(lead); else, d = struct(); end
d.(name) = value;
lead_det(lead) = d; %#ok<NASGU>
end

function set_names(lead_det, lead, s)
% set_names - Store every field of the struct s as a per-lead name of the lead (set_name, field by field).
for f = fieldnames(s).'
    set_name(lead_det, lead, f{1}, s.(f{1}));
end
end

function m = values_of(lead_det, name)
% values_of - The values of one name over the leads: a containers.Map from the lead to the value, holding only
% the leads where the name was set (the others become [] or NaN in the output).
m = containers.Map('KeyType', 'char', 'ValueType', 'any');
for l = keys(lead_det)
    d = lead_det(l{1});
    if isfield(d, name)
        m(l{1}) = d.(name);
    end
end
end
