function out = ecg_delineate_avg_beat(avg, fs, r_index, rr_ms, params, opts)
% ecg_delineate_avg_beat - Fiducial points of multilead average (median) beats:
%   global points by multilead methods and the points of every lead, delineated on
%   the average beats themselves.
%
%   The QRS is bounded on the spatial velocity of the 40 Hz low-passed beats (per lead
%   on |slope| inside the global QRS); the beats are then referred to their level just
%   before the QRS onset and low-passed at 25 Hz, and the P and T waves are found on
%   the RMS curve over leads (globally) and on each lead. A first P pass bounds the T
%   search before the next P wave; the final P pass starts after the previous beat's
%   T end. U waves are looked for per lead after the T end. Average beats are nearly
%   noise-free, so the points are located by simple, documented rules on them:
%   - QRS onset and offset (global): the spatial velocity SV(n) = sqrt(sum_l
%     (dx_l/dt)^2) of the 40 Hz low-passed beats rises above a fraction of its range
%     around the R peak; the onset (offset) is the last (first) sample, going outward
%     from the steepest part of the QRS, before a run of at least iso_ms below that
%     threshold. Spatial-velocity boundaries are the classical multilead approach
%     (e.g. van Bemmel, Kors, van Herpen, Methods Inf Med 1990;29:346-353; Laguna
%     et al. 1994). Per lead, the same rule on |dx_l/dt| inside the
%     global QRS. The offset threshold is counted from the lowest velocity after the
%     QRS peak (qrs_off_floor): a steep ST segment (bundle branch block, paced beats)
%     keeps the velocity above the beat's floor, and an offset counted from that floor
%     runs into the ST segment. A late QRS component (e.g. the R' of a right bundle
%     branch block, the second half of a left one) extends the QRS when the velocity
%     rises again within qrs_resume_ms (to qrs_resume_frac of the range, or, still
%     rising at the end of that time, to qrs_resume_edge_frac). A lead's QRS offset at
%     the extremum of a wide terminal wave (the nadir of a wide S) moves on to where
%     the lead returns to its baseline or flattens (lead_off_return_uv).
%   - T and P ends (and P onset, time reversed): the area indicator of Zhang et al.
%     (2006), A(t) = pol * sum_{tau=t-W+1..t} (s(tau) - s(t)); the end of the wave is
%     the argmax of A after the wave's (last) peak of polarity pol. Globally on the
%     RMS curve over leads of the baseline-referenced beats, per lead on the lead. By
%     default (t_end_rule 'fusion') the T end is the median of three estimators, the
%     area indicator, the end of a half raised cosine fitted after the T peak and the
%     tangent of a cubic fitted on the descending limb, as the QT of Li et al. 2026
%     (Physiol Meas, p. 4) is the median of independent estimators. The global T end
%     is then the latest lead T end, stepping past a lead more than 40 ms later than
%     the next (t_off_lead_rule 'aha4': the lead with the longest QT, a measurement
%     differing by more than 40 ms from the other leads possibly in error; AHA/ACCF/HRS
%     recommendations, part IV, p. 5). A lead's T end is searched at most
%     t_lead_off_slack_ms after the global T end (0 ms for a low T wave, below
%     t_lead_low_frac of the largest lead's): a low, flat T wave has no sharp end and
%     its indicator drifts into the following baseline (per-lead QT outliers of
%     ~120 ms in aVL, III, V1 on PTB-XL). The 30 ms default is of the order of the CSE
%     tolerance of the T end (2 SD of the differences between the median of the
%     individual readers and the final referee estimates, 30.6 ms: Martinez et al.
%     2004, below, Table III, journal page 578, row 'Tolerances (2s_CSE)', taken
%     from the CSE Working Party, Eur Heart J 1985;6:815-825, Table 2).
%   - The T search ends before the next QRS complex: a spatial velocity of
%     next_qrs_frac of the QRS's range after the QRS end + next_qrs_skip_ms (0.5:
%     the T wave of a slow, low-velocity QRS such as a left bundle branch block
%     reaches a third of the QRS velocity).
%   - T onset (end of the ST segment): the point between the J point and the T peak
%     farthest from the chord joining them (the knee of the ST-T curve).
%   - U wave (per lead): the largest deflection from the line joining the signal at
%     T end + u_gap_ms and at the end of the search window (T end + u_search_ms,
%     before the next P wave or QRS), when it reaches u_min_uv and u_noise_k times the
%     beat's high-frequency noise (robust SD: 1.4826 x the median absolute
%     deviation), with the T wave's polarity (u_concordant); onset and end by the
%     Zhang indicator. Otherwise [] (absent); left out when there is no room to look.
%   - P wave: searched before the QRS onset (back to p_search_ms, and not before the
%     previous beat's T end when the RR interval is given). It is present when its
%     largest amplitude over the leads reaches p_min_uv; otherwise all P points are []
%     (absent). A T wave of a lead below t_min_uv is absent in that lead. The P peak
%     is the latest local maximum of the RMS curve in the search window that reaches
%     p_hump_frac of the largest there (the wave nearest the QRS: the end of the
%     preceding T or U wave can be the larger hump; on PTB-XL, 250 records, seed 4104,
%     the SD of PR against 12SL fell from 18.3 to 9.9 ms with 0.5 against the largest
%     hump). Its bounds: the area indicator (p_bound_rule 'zhang'), or optionally
%     where the curve falls to p_level_frac of the hump ('level', 'both'; not better
%     on PTB-XL). The P end (and, with p_slope_sides 'both', the onset) is then
%     tightened on the slope curve (the RMS over leads of the derivative, which does
%     not depend on the reference level): to where it falls to p_slope_frac of the
%     steepest P slope within p_slope_search_ms of the P peak. A P end still at the
%     QRS onset after that is no bound, and moves to the knee of the P curve
%     (p_end_edge_rule).
%   The defaults of these minimum amplitudes (20 uV, the CSE minimum wave: Willems JL
%   et al., CSE Working Party, Eur Heart J 1985;6:815-825) are
%   parameters; the rules and the defaults are listed in private/avg_beat_defaults.m,
%   with a comment per field.
%
%   All indexes are 1-based samples of the average-beat axis. In the point structs
%   (global_points and every lead's) a field whose value is [] is an absent wave, and
%   a field left out is a wave not delineated (a wave out of order is left out); the
%   two are kept distinct on purpose.
%
% Syntax:
%   out = ecg_delineate_avg_beat(avg, fs, r_index)
%   out = ecg_delineate_avg_beat(avg, fs, r_index, rr_ms)
%   out = ecg_delineate_avg_beat(avg, fs, r_index, rr_ms, params)
%   out = ecg_delineate_avg_beat(..., sv_leads=sv_leads, next_ms=next_ms)
%   The argument order is that of the Python function. The call form of
%   version 5.0.0, ecg_delineate_avg_beat(avg, fs, r_index, params, rr_ms=rr_ms,
%   ...), is still accepted: a struct in the fourth place is params, and rr_ms
%   may be given by name.
%
% Inputs:
%   avg: Average beats, leads x samples (uV), one common time axis (a vector is
%       one lead, either orientation)
%   fs: Sampling frequency (Hz)
%   r_index: Alignment sample (R peak) of the average beats (1-based)
%   rr_ms (optional): Median RR interval of the averaged beats (ms); bounds the T
%       search and the start of the P search. [] (default): only the absolute
%       limits apply
%   params (optional): Struct of overrides of the defaults; [] for none. The field
%       names and defaults are those of the Python DEFAULTS (listed in
%       private/avg_beat_defaults.m, with a comment per field); a Python None is []
%       here, a tuple a cell array of strings, and the lead lists p_curve_leads
%       and t_curve_leads are 1-based lead numbers. Main fields: lp_qrs_hz (40), lp_wave_hz (25),
%       qrs_on_frac (0.02), qrs_off_frac (0.035), iso_ms (8), curve_stat ('rms',
%       'std', 'std_signal'), t_end_rule ('fusion', 'zhang', 'tangent',
%       'half_gaussian'), t_off_lead_rule ('aha4' or []), p_bound_rule ('zhang',
%       'level', 'both', 'half_gaussian', 'tangent'), p_reference ('qrs_onset',
%       'tp_pr_line'), p_end_edge_rule ('knee', 'slope_min', []), p_onset_edge_rule
%       ([], 'knee', 'not_found'), t_min_uv (20), p_min_uv (20), u_min_uv (25).
%       A field that is not a parameter (a misspelt name), and a rule parameter
%       whose value is not one of its documented values (curve_stat,
%       qrs_off_floor, t_end_rule, t_off_lead_rule, t_lead_edge_rule, tan_slope,
%       tan_baseline, hg_peak_rule, p_reference, p_bound_rule, p_slope_sides,
%       p_end_edge_rule, p_onset_edge_rule), is an error
%   Name-Value options:
%   sv_leads: Leads entering the multilead (global) curves (1-based); [] (default)
%       for all. For 12 leads, the 8 independent ones (I, II, V1-V6) avoid weighting
%       the limb leads twice
%   next_ms: Time from the R peak of the averaged beats to the next beat (ms), e.g.
%       a low percentile of the following RR intervals; bounds the T search,
%       with or without rr_ms. Default rr_ms. (The rule that drops a T-peak
%       candidate in the next beat's P-wave zone, t_peak_max_corr_ms, needs
%       rr_ms.)
%
% Outputs:
%   out: Struct with the fixed fields
%       global_points: struct {name: 1-based index or []} (qrs_onset, qrs_offset,
%           p_onset, p_peak, p_offset, t_onset, t_peak, t_offset) from the
%           multilead curves (the Python key 'global' is a MATLAB keyword)
%       global_extremes: struct: the earliest onset and latest offset over the
%           per-lead points (qrs_onset, qrs_offset, p_onset, p_offset, t_offset;
%           every field present, NaN when no lead has the point)
%       leads: 1 x leads cell array of point structs (the same names, plus u_onset,
%           u_peak, u_offset)
%       curves: struct with the row vectors sv (spatial velocity, uV/ms with
%           'rms'), t_rms, p_rms (uV) and t_search_end (the last sample of the T
%           search, 1-based)
%
% Notes:
%   Errors: ecg_delineate_avg_beat:params (a field of params that is not a parameter;
%   params or rr_ms given twice), ecg_delineate_avg_beat:<name> (the rule
%   parameter <name> has an unknown value), ecg_delineate_avg_beat:curve_leads
%   (curve_stat 'std' or 'std_signal' with fewer than two curve leads)
%
% Example:
%   % 12-lead median beat avg (leads x samples, uV) at fs = 500 Hz, R peak at
%   % sample 301, median RR 850 ms, standard lead order (I, II, III, aVR,
%   % aVL, aVF, V1-V6); the global curves on I, II and V1-V6; global QT and
%   % QRS duration in ms
%   out = ecg_delineate_avg_beat(avg, 500, 301, 850, [], sv_leads=[1 2 7:12]);
%   g = out.global_points;
%   qt_ms = (g.t_offset - g.qrs_onset) * 1000 / 500;
%   qrs_ms = (g.qrs_offset - g.qrs_onset) * 1000 / 500;
%
% References:
%   Zhang Q, Manriquez AI, Medigue C, Papelier Y, Sorine M. An algorithm for robust
%   and efficient location of T-wave ends in electrocardiograms. IEEE Trans Biomed
%   Eng 2006;53(12):2544-2552. doi:10.1109/TBME.2006.884644
%   Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in multilead
%   ECG signals: validation with the CSE database. Comput Biomed Res 1994;27(1):45-60.
%   doi:10.1006/cbmr.1994.1006
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031 (search windows; Table III,
%   journal page 578: the CSE tolerances, 2s_CSE)
%   Rautaharju PM, Surawicz B, Gettes LS. AHA/ACCF/HRS recommendations for the
%   standardization and interpretation of the electrocardiogram, part IV: the ST
%   segment, T and U waves, and the QT interval. Circulation 2009;119:e241-e250.
%   doi:10.1161/CIRCULATIONAHA.108.191096 (p. 5: the lead with the longest QT, the 40 ms outlier rule, the tangent method;
%   p. 6: Bazett's correction)
%   GE Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C (12SL v23,
%   2019), p. 27: onsets the earliest and offsets the latest deflection in any lead
%   Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram
%   parameter estimation. IEEE Trans Signal Process 2022;70:3181-3192.
%   doi:10.1109/TSP.2022.3182113 (p. 7: onset and offset at the Gaussian centre minus
%   and plus beta = 3 widths)
%   Li Q, Barnett K, Xue J, Albert DE, Deepanshi, Bahrami Rad A, Sameni R, Clifford GD.
%   Fusion-based QT interval estimation for enhanced long QT detection on a South
%   African population using mobile ECG. Physiol Meas 2026;47:025011.
%   doi:10.1088/1361-6579/ae3fe4 (p. 4: the QT as the median of independent estimators)
%   Welch Allyn MEANS ECG Physicians' Manual, DIR 80011564 Ver F, 2016, p. 4:
%   straight-line baselines between isoelectric points
%   Philips DXL ECG Algorithm Physician's Guide, 453564106411 Rev E, 2016, p. 33
%   (Figure 1-19: the reference line from the P onset)
%   Kalyakulina AI et al. LUDB: a new open-access validation tool for electrocardiogram
%   delineation algorithms. IEEE Access 2020;8:186181-186190.
%   doi:10.1109/ACCESS.2020.3029211
%   Pages cited as "p. N" are PDF page indices of the documents.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it; qrs_peak_search_ms and next_qrs_skip_ms made parameters
%       (formerly fixed at 60 and 100 ms; values unchanged)
%   2026 (v5.1.0): rr_ms is the fourth input and params the fifth, as in Python
%       (the 5.0.0 form, params fourth and rr_ms by name, is still accepted);
%       next_ms bounds the T search also when rr_ms is not given (it was
%       ignored); a field of params that is not a parameter and an unknown value
%       of a rule parameter are errors (they were accepted silently)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    avg {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    r_index (1,1) double
    rr_ms = []
    params = []
    opts.rr_ms = []
    opts.sv_leads = []
    opts.next_ms = []
end
% The call form of 5.0.0 had params in the fourth place and rr_ms by name: a struct there is params.
if isstruct(rr_ms)
    if ~isempty(params)
        error('ecg_delineate_avg_beat:params', ['a struct in the fourth place is params (the 5.0.0 call form): ' ...
            'params cannot be given a second time']);
    end
    params = rr_ms;
    rr_ms = [];
end
if ~isempty(opts.rr_ms)
    if ~isempty(rr_ms)
        error('ecg_delineate_avg_beat:params', 'rr_ms is given twice (by position and by name)');
    end
    rr_ms = opts.rr_ms;
end
sv_leads = opts.sv_leads;
next_ms = opts.next_ms;

p = avg_beat_defaults();
if isstruct(params)
    % A misspelt parameter or rule name would silently run the defaults (or another rule): both are errors.
    fn = fieldnames(params);
    unknown = fn(~cellfun(@(f) isfield(p, f), fn));   % (isfield of an empty list is a scalar)
    if ~isempty(unknown)
        error('ecg_delineate_avg_beat:params', ...
            'params: unknown parameter(s) %s (the names are those of avg_beat_defaults)', ...
            strjoin(sort(unknown(:).'), ', '));
    end
    for i = 1 : numel(fn)
        p.(fn{i}) = params.(fn{i});
    end
end
% The values each rule parameter accepts ([] where the rule can be switched off; the Python RULE_VALUES).
rules = {'curve_stat', {'rms', 'std', 'std_signal'}, false; 'qrs_off_floor', {'after_min', 'percentile'}, false; ...
    't_end_rule', {'fusion', 'zhang', 'tangent', 'half_gaussian'}, false; 't_off_lead_rule', {'aha4'}, true; ...
    't_lead_edge_rule', {'window', 'bound'}, false; 'tan_slope', {'raw', 'half_gaussian', 'poly3'}, false; ...
    'tan_baseline', {'hg_level', 'reference', 'segment_line'}, false; ...
    'hg_peak_rule', {'detected', 'envelope_poly'}, false; 'p_reference', {'qrs_onset', 'tp_pr_line'}, false; ...
    'p_bound_rule', {'zhang', 'level', 'both', 'half_gaussian', 'tangent'}, false; ...
    'p_slope_sides', {'end', 'both', 'onset'}, false; 'p_end_edge_rule', {'knee', 'slope_min'}, true; ...
    'p_onset_edge_rule', {'knee', 'not_found'}, true};
for i = 1 : size(rules, 1)
    v = p.(rules{i, 1});
    is_text = ischar(v) || (isstring(v) && isscalar(v));
    none_ok = rules{i, 3} && isnumeric(v) && isempty(v);
    if ~none_ok && ~(is_text && any(strcmp(v, rules{i, 2})))
        if is_text, shown = sprintf('''%s''', char(v)); else, shown = sprintf('a value of class %s', class(v)); end
        allowed = strjoin(cellfun(@(c) sprintf('''%s''', c), rules{i, 2}, 'UniformOutput', false), ', ');
        if rules{i, 3}, allowed = [allowed ', []']; end
        error(['ecg_delineate_avg_beat:' rules{i, 1}], 'param %s: %s is not one of %s', rules{i, 1}, shown, allowed);
    end
end
has_rr = truthy(rr_ms);
zc = logical(p.zhang_clip);
x = double(avg);
if isvector(x), x = x(:).'; end
[nl, n] = size(x);
ms = @(v) np_round(v * fs / 1000.0);     % ms -> samples
r = double(r_index);
if isempty(sv_leads), idx = 1 : nl; else, idx = double(sv_leads(:).'); end
% The leads of the global P and T curves (default: those of the QRS's spatial velocity); e.g. a wave's own
% NSCA component (ecg_wave_components_nsca)
if isempty(p.p_curve_leads), p_idx = idx; else, p_idx = double(p.p_curve_leads(:).'); end
if isempty(p.t_curve_leads), t_idx = idx; else, t_idx = double(p.t_curve_leads(:).'); end

% Slopes of the QRS-band beats: low-pass (40 Hz default), then the derivative per lead.
xq = lp(x, fs, p.lp_qrs_hz);
d = gradient_samples(xq) * fs / 1000.0;             % uV/ms
stat = p.curve_stat;
across = @(v, rows) across_leads(v, rows, stat);
% The global QRS curve: the spatial velocity (root sum of squares of the lead slopes), or the SD across leads
% of the slopes ('std') or of the low-passed signal ('std_signal').
if strcmp(stat, 'rms')
    sv = sqrt(sum(d(idx, :) .^ 2, 1));
elseif strcmp(stat, 'std')
    sv = across(d, idx);
else
    sv = across(xq, idx);
end
% the next-QRS test always on a velocity curve (with 'std_signal' a tall T wave reaches the signal
% SD's QRS fraction); for 'rms' and 'std' this is sv itself
same_next = ~strcmp(stat, 'std_signal');
if same_next, sv_next = sv; else, sv_next = across(d, idx); end
k_iso = max(1, ms(p.iso_ms));     % samples: the run below threshold that ends a QRS boundary

% Global QRS. The steepest point of the QRS: the velocity peak within qrs_peak_search_ms of the R peak. One
% sample is kept off each end of the beat (samples 2 to n - 1): there the velocity is a central difference, at
% the ends the gradient's one-sided one.
lo_r = max(2, r - ms(p.qrs_peak_search_ms)); hi_r = min(n - 1, r + ms(p.qrs_peak_search_ms));
[~, k] = max(sv(lo_r : hi_r)); pk = lo_r + k - 1;
% Thresholds are fractions of the velocity range above the beat's floor (a low percentile of the whole beat).
floor_ = np_percentile(sv, p.floor_pct);
rng = sv(pk) - floor_;
lim_on = max(1, r - ms(p.qrs_max_before_r_ms)); lim_off = min(n, r + ms(p.qrs_max_after_r_ms));
% Onset: walking back from the peak, the last sample before a run below the threshold (the search limit when
% there is none).
f = runs_below(sv, floor_ + p.qrs_on_frac * rng, pk, -1, lim_on, k_iso);
if ~isempty(f), g_on = f + 1; else, g_on = lim_on; end
% Offset: the same walking forward, its threshold counted from the lowest velocity after the peak (a steep ST
% segment keeps the velocity above the beat's floor).
floor_off = floor_;
if strcmp(p.qrs_off_floor, 'after_min')
    floor_off = max(floor_, min(sv(pk : lim_off)));
end
f = runs_below(sv, floor_off + p.qrs_off_frac * rng, pk, +1, lim_off, k_iso);
if ~isempty(f), g_off = f - 1; else, g_off = lim_off; end
v = first_valley(sv, pk + ms(p.valley_min_after_peak_ms), g_off, floor_ + p.qrs_valley_frac * rng, ms(p.valley_rise_ms));
if ~isempty(v)     % a steep ST-T keeps the velocity up: the QRS ends at the deep valley before it
    g_off = v;
end
% a late QRS component after a short pause (e.g. the terminal R' of a right bundle branch block): when the
% velocity rises again to qrs_resume_frac of its range within qrs_resume_ms, the QRS continues
for it = 1 : p.qrs_resume_max_count %#ok<FXUP>
    % The largest velocity within qrs_resume_ms after the current offset.
    a_ = g_off + 1; b_ = min(lim_off, g_off + ms(p.qrs_resume_ms));
    if b_ <= a_ % no samples left before the QRS search limit
        break
    end
    [~, k] = max(sv(a_ : b_)); j = a_ + k - 1;
    if j == b_ && ~isempty(p.qrs_resume_edge_frac)
        % still rising at the end of the window: a late QRS component when its own peak is large enough
        j_max = min(lim_off, b_ + ms(p.qrs_resume_ms));
        % follow the rise to its peak, for at most another qrs_resume_ms
        while j < j_max && sv(j + 1) >= sv(j)
            j = j + 1;
        end
        if sv(j) < floor_ + p.qrs_resume_edge_frac * rng || j >= j_max
            break
        end
    elseif sv(j) < floor_ + p.qrs_resume_frac * rng || j == b_
        break
    end
    % The component's own end, by the offset rule (run below the threshold, or an earlier valley).
    f = runs_below(sv, floor_off + p.qrs_off_frac * rng, j, +1, lim_off, k_iso);
    if ~isempty(f), nxt = f - 1; else, nxt = lim_off; end
    v = first_valley(sv, j + 1, nxt, floor_ + p.qrs_valley_frac * rng, ms(p.valley_rise_ms));
    if ~isempty(v), g_off = max(g_off, v); else, g_off = max(g_off, nxt); end
end
g_off = max(g_off, g_on + 1);        % at least one sample of QRS

% QRS per lead: the same rule on the lead's |slope|, inside the global QRS (the offset up to lead_off_ext_ms
% beyond it).
leads = cell(1, nl);
lead_off_g = zeros(1, nl);
ret_uv = p.lead_off_return_uv;
if ~isempty(ret_uv)     % each lead's level at the global QRS onset (as the reference level)
    base_q = mean(xq(:, max(1, g_on - ms(p.ref_level_ms)) : g_on), 2);
end
for l = 1 : nl
    % The lead's steepest QRS sample, its floor and range.
    a = abs(d(l, :));
    [~, k] = max(a(g_on : g_off)); lp_ = g_on + k - 1;
    fl = np_percentile(a, p.floor_pct);
    rg = a(lp_) - fl;
    f1 = runs_below(a, fl + p.lead_on_frac * rg, lp_, -1, g_on, k_iso);
    if ~isempty(f1), on = f1 + 1; else, on = g_on; end
    stop = min(n, g_off + ms(p.lead_off_ext_ms));
    fl_off = fl;
    if strcmp(p.qrs_off_floor, 'after_min')
        fl_off = max(fl, min(a(lp_ : stop)));
    end
    % Two offsets: the lead's own (lead_off_frac) and the one that may extend the global offset
    % (global_lead_off_frac); each past a still-returning terminal wave and to a valley at or after the global
    % offset.
    fracs = [p.lead_off_frac, p.global_lead_off_frac];
    turns = [true, logical(p.lead_off_return_global)];
    offs_ = zeros(1, 2);
    for q = 1 : 2
        f2 = runs_below(a, fl_off + fracs(q) * rg, lp_, +1, stop, k_iso);
        if ~isempty(f2), off = f2 - 1; else, off = g_off; end
        if ~isempty(ret_uv) && turns(q) && ~isempty(f2)
            off = lead_off_past_turn(xq(l, :), a, off, g_off, stop, fl_off + fracs(q) * rg, k_iso, base_q(l), ret_uv);
        end
        v = first_valley(a, lp_ + ms(p.valley_min_after_peak_ms), off, fl + p.lead_valley_frac * rg, ms(p.valley_rise_ms));
        if ~isempty(v) && v >= g_off
            off = v;
        end
        offs_(q) = min(off, stop);
    end
    off = offs_(1); off_g = offs_(2);
    on = max(on, g_on);
    % An empty lead QRS falls back to the global bounds.
    if off <= on
        on = g_on; off = g_off;
    end
    leads{l} = struct('qrs_onset', on, 'qrs_offset', off);
    lead_off_g(l) = off_g;
end
% the global offset reaches the k-th latest lead offset (slow terminal waves, e.g. the R' of a bundle branch
% block, have little spatial velocity); the lead offsets stay within the global QRS
k = fix(p.qrs_off_lead_k);
if k > 0
    offs = sort(lead_off_g(idx), 'descend');
    if numel(offs) >= k
        g_off = max(g_off, offs(k)); % k counts from 1
    end
end
for l = 1 : nl
    leads{l}.qrs_offset = min(leads{l}.qrs_offset, g_off);
    if leads{l}.qrs_offset <= leads{l}.qrs_onset
        leads{l}.qrs_onset = g_on; leads{l}.qrs_offset = g_off;
    end
end

% Reference level: the signal just before the global QRS onset (the PR segment); the P and T curves are the
% 25 Hz low-passed beats referred to it.
xw = lp(x, fs, p.lp_wave_hz);
k0 = max(1, g_on - ms(p.ref_level_ms));
ref = mean(xw(:, k0 : g_on), 2);
y = xw - ref;

% P wave, first pass (bounded by the RR only): bounds the T search before the next P wave. The P search ends
% p_gap_ms before the QRS onset.
ctx.p_b = g_on - ms(p.p_gap_ms);
ctx.wP = max(2, ms(p.p_window_ms)); % w = 1 gives a zero area indicator at every sample
ctx.wPo = max(2, ms(p.p_off_window_ms)); % w = 1 gives a zero area indicator at every sample
ctx.p_rms0 = across(y, p_idx);
ctx.p_slope = across(gradient_samples(xw), p_idx);     % the P slope curve, free of the reference level
ctx.g_on = g_on; ctx.xw = xw; ctx.y = y; ctx.p_idx = p_idx; ctx.fs = fs; ctx.p = p; ctx.stat = stat;
p_rms0 = ctx.p_rms0;

% First-pass search start: p_search_ms before the QRS onset, and within the last p_rr_frac of the RR.
p_a0 = max(1, g_on - ms(p.p_search_ms));
if has_rr
    p_a0 = max(p_a0, g_on - ms(p.p_rr_frac * rr_ms));
end
p1 = find_p(p_a0, ctx);

% T wave. End of the T search: R + t_end_max_ms, and t_end_before_next_ms before the next QRS onset when the
% RR (or next_ms) is known.
t_end = min(n, r + ms(p.t_end_max_ms));
% The time to the next beat: next_ms when given (also without rr_ms), else the median RR.
if truthy(next_ms), nxt = next_ms; else, nxt = rr_ms; end
if truthy(nxt)
    t_end = min(t_end, g_on + ms(nxt - p.t_end_before_next_ms));
end
% ... and before another QRS complex inside the window (a premature beat that follows most averaged beats)
% The next QRS: the velocity above next_qrs_frac of the QRS's range, from next_qrs_skip_ms after the QRS offset.
if same_next
    after = find(sv(g_off + ms(p.next_qrs_skip_ms) : end) > floor_ + p.next_qrs_frac * rng, 1);
else
    % floor and range of the velocity curve itself, its range over the global QRS
    fl_n = np_percentile(sv_next, p.floor_pct);
    if g_off >= g_on
        rg_n = max(sv_next(max(1, g_on) : g_off)) - fl_n;
    else
        rg_n = 0.0;
    end
    after = find(sv_next(g_off + ms(p.next_qrs_skip_ms) : end) > fl_n + p.next_qrs_frac * rg_n, 1);
end
if ~isempty(after)
    t_end = min(t_end, g_off + ms(p.next_qrs_skip_ms) + (after - 1) - ms(p.t_end_before_next_ms));
end
% The T search starts st_min_ms after the QRS offset (J point), on the T curve over leads.
t_a = g_off + ms(p.st_min_ms);
t_rms = across(y, t_idx);
if ~isempty(p1) && has_rr && rr_ms >= p.next_p_min_rr_ms
    % when the largest wave after the QRS lies where the next sinus beat's P wave is (P peak + normal-to-normal
    % RR, +/- 40 ms, after its onset), it is that P wave (a T wave smaller than the P): the T search ends before it
    nxt_p = p1.p_onset + ms(rr_ms) - ms(p.t_end_before_next_ms);
    seg = t_rms(t_a : t_end);
    loc = local_max(seg);
    if ~isempty(loc)
        [~, i] = max(seg(loc));
        cand = t_a + loc(i) - 1;
        if cand > nxt_p && abs(cand - (p1.p_peak + ms(rr_ms))) <= ms(p.next_p_tol_ms)
            t_end = min(t_end, nxt_p);
        end
    end
end
t_w = p.t_window_ms; t_tail = p.t_tail_ms;
if truthy(p.t_window_rr_exp) && has_rr
    % the T-end geometry scaled with the cycle, the Zhang window and (with t_tail_rr_scaled) the search
    % range after the T peak alike, by (RR / 1000 ms) ^ t_window_rr_exp; the window must not outgrow the search
    % range, or the indicator rises to the end of the range and the T end is pinned there
    f = (rr_ms / 1000.0) ^ p.t_window_rr_exp;
    t_w = t_w * f;
    if p.t_tail_rr_scaled
        t_tail = t_tail * f;
    end
end
wT = max(2, ms(t_w)); % w = 1 gives a zero area indicator at every sample
% a lead's own T end may use its own window (t_lead_window_ms; []: the global window)
if isempty(p.t_lead_window_ms), wTl = wT; else, wTl = max(2, ms(p.t_lead_window_ms)); end % w = 1: a zero area indicator
hg_opts = struct('fit', p.hg_fit, 'segment', p.hg_segment, 'shape', p.hg_shape);
if zc, zfloor = g_off; else, zfloor = []; end
glob = struct('qrs_onset', g_on, 'qrs_offset', g_off);
% T peak candidates: the interior local maxima of the T curve in the search window.
seg = t_rms(t_a : t_end);
loc = local_max(seg);
if t_end - t_a >= ms(p.t_min_search_ms) && ~isempty(loc)
    % the T peak is the largest interior local maximum of the RMS curve (not the decaying end of the QRS)
    % Drop a candidate in the next beat's P-wave zone that is too late for a T peak (it is the next P wave);
    % all candidates dropped: keep them.
    if has_rr && ~isempty(p.t_peak_max_corr_ms)
        if truthy(next_ms), nq = g_on + ms(next_ms); else, nq = g_on + ms(rr_ms); end
        cap = g_on + ms(p.t_peak_max_corr_ms * sqrt(rr_ms / 1000.0));
        tj = t_a + loc - 1;
        keep = loc(~(tj > cap & nq - tj <= ms(p.t_next_p_zone_ms)));
        if ~isempty(keep), loc = keep; end
    end
    [~, i] = max(seg(loc));
    tp = t_a + loc(i) - 1;
    % Present: the T peak reaches t_min_uv in one of the T curve's leads.
    if max(abs(y(t_idx, tp))) >= p.t_min_uv
        % the global end follows the last lobe of the RMS curve that is >= t2_frac of the largest
        last = tp;
        for j = tp + 1 : min(t_end, tp + ms(p.t2_max_ms)) - 1 % j + 1 stays inside the T search
            if t_rms(j) >= p.t2_frac * t_rms(tp) && t_rms(j) >= t_rms(j - 1) && t_rms(j) >= t_rms(j + 1)
                last = j;
            end
        end
        switch p.t_end_rule
            case 'fusion'
                f_end = min(t_end, last + ms(t_tail));      % the area indicator's range, as for the lead T ends
                zt = zhang_end(t_rms, last, f_end, wT, +1.0, zfloor);
                te = t_end_fused(t_rms, fs, last, f_end, zt, +1, p);
            case 'tangent'
                % the tangent at the steepest descent after the (last) T peak, intersected with the baseline fitted
                % on that side (the half-Gaussian's level; the tangent method of AHA/ACCF/HRS recommendations, part
                % IV, p. 5)
                hg = half_gaussian_bounds(t_rms, fs, last, last, t_end, hg_opts, pol=+1, k=p.hg_k);
                lv = finite_or_empty(hg.level_right); ln = [];
                zt = zhang_end(t_rms, last, min(t_end, last + ms(t_tail)), wT, +1.0, zfloor);
                if strcmp(p.tan_baseline, 'reference')
                    lv = 0.0;
                elseif strcmp(p.tan_baseline, 'segment_line') && ~isempty(zt)
                    ln = segment_line(t_rms, zt, t_end);
                end
                cv = [];
                if strcmp(p.tan_slope, 'half_gaussian')
                    cv = model_curve(t_rms, numel(t_rms), hg=hg, side='right');
                elseif strcmp(p.tan_slope, 'poly3') && ~isempty(zt)
                    cv = model_curve(t_rms, numel(t_rms), poly=[last, zt, 3]);
                end
                tb = tangent_baseline_bound(t_rms, fs, last, last, t_end, pol=+1, side='right', level=lv, line=ln, curve=cv);
                te = round_idx(tb, @(v) min(t_end, max(last + 1, v)));
            case 'half_gaussian'
                % a half-Gaussian fitted on the T curve after its (last) peak, up to the end of the T search
                c = last;
                if strcmp(p.hg_peak_rule, 'envelope_poly')
                    c = first_set(envelope_poly_peak(t_rms, t_a, t_end, order=p.hg_poly_order), last); % too short: last T peak
                end
                hg = half_gaussian_bounds(t_rms, fs, c, c, t_end, hg_opts, pol=+1, k=p.hg_k);
                te = round_idx(hg.offset, @(v) min(t_end, v));
            otherwise
                te = zhang_end(t_rms, last, min(t_end, last + ms(t_tail)), wT, +1.0, zfloor);
        end
        % T onset: the knee of the T curve between the QRS offset and the T peak. No T end: not delineated.
        if ~isempty(te)
            ton = knee(t_rms, g_off, tp);
            glob.t_onset = ton; glob.t_peak = tp; glob.t_offset = te;
        end
    else
        % below t_min_uv: the T wave is absent
        glob.t_onset = []; glob.t_peak = []; glob.t_offset = [];
    end
    g_te = getpt(glob, 't_offset');
    % a lead's T wave lies in the global T wave (up to t_lead_slack_ms beyond its end)
    if isempty(g_te), l_end = t_end; else, l_end = min(t_end, g_te + ms(p.t_lead_slack_ms)); end
    % The largest T amplitude over the T curve's leads: the scale of a "low" lead T wave.
    t_big = 0.0;
    if l_end - t_a >= ms(p.t_lead_min_search_ms)
        t_big = max(max(abs(y(t_idx, t_a : l_end))));
    end
    for l = 1 : nl
        pt = leads{l};
        if l_end - t_a < ms(p.t_lead_min_search_ms)
            continue
        end
        % The lead's T peak (largest |y|) and its last component, with the polarity the T end is searched with.
        [first, last, pol] = t_last_peak(y(l, :), t_a, l_end, p.t2_frac, ms(p.t2_max_ms));
        if abs(y(l, first)) < p.t_min_uv
            pt.t_onset = []; pt.t_peak = []; pt.t_offset = [];
            leads{l} = pt;
            continue
        end
        if first == t_a || first == l_end || last == l_end    % no extreme inside the window: not delineated
            continue
        end
        e_end = min(t_end, last + ms(t_tail));
        w_end = e_end;           % the end of the lead's own search window (before the global-T-end bound)
        if ~isempty(g_te) && ~isempty(p.t_lead_off_slack_ms)
            % the lead's T end is bounded by the global (multilead) T end: a low, flat T wave has no sharp end
            % and the indicator drifts into the following baseline
            slack = p.t_lead_off_slack_ms;
            if truthy(p.t_lead_low_frac) && abs(y(l, first)) < p.t_lead_low_frac * t_big
                slack = min(slack, p.t_lead_low_slack_ms);
            end
            e_end = min(e_end, g_te + ms(slack));
        end
        if e_end <= last % no samples after the last T peak to search
            continue
        end
        % a T end at the end of the lead's own window is no end (the wave runs past it); at the bound
        % set by the global T end it is that bound (a low, flat T wave ends there by design)
        if ~any(strcmp(p.t_lead_edge_rule, {'window', 'bound'}))
            error('ecg_delineate_avg_beat:t_lead_edge_rule', 'unknown t_lead_edge_rule ''%s''', p.t_lead_edge_rule);
        end
        at_window = e_end == w_end || strcmp(p.t_lead_edge_rule, 'bound');
        % The lead's T end by the same rule as the global one, on the lead with the T wave's polarity; the Zhang
        % window starts no earlier than the lead's QRS offset.
        if zc, lfloor = first_set(getpt(pt, 'qrs_offset'), g_off); else, lfloor = []; end
        switch p.t_end_rule
            case 'fusion'
                zt = zhang_end(y(l, :), last, e_end, wTl, pol, lfloor, at_window);
                te = t_end_fused(y(l, :), fs, last, e_end, zt, pol, p, at_window);
            case 'tangent'
                hg = half_gaussian_bounds(y(l, :), fs, last, last, e_end, hg_opts, pol=pol, k=p.hg_k);
                lv = finite_or_empty(hg.level_right); ln = [];
                zt = zhang_end(y(l, :), last, e_end, wTl, pol, lfloor, at_window);
                if strcmp(p.tan_baseline, 'reference')
                    lv = 0.0;
                elseif strcmp(p.tan_baseline, 'segment_line') && ~isempty(zt)
                    ln = segment_line(y(l, :), zt, t_end);
                end
                cv = [];
                if strcmp(p.tan_slope, 'half_gaussian')
                    cv = model_curve(y(l, :), n, hg=hg, side='right');
                elseif strcmp(p.tan_slope, 'poly3') && ~isempty(zt)
                    cv = model_curve(y(l, :), n, poly=[last, zt, 3]);
                end
                tb = tangent_baseline_bound(y(l, :), fs, last, last, e_end, pol=pol, side='right', level=lv, line=ln, curve=cv);
                te = round_idx(tb, @(v) min(e_end, max(last + 1, v)));
            case 'half_gaussian'
                if strcmp(p.hg_peak_rule, 'envelope_poly')
                    % fitted on the lead's envelope |y|, positive whatever the T polarity
                    env_l = abs(y(l, :));
                    c = first_set(envelope_poly_peak(env_l, t_a, e_end, order=p.hg_poly_order), last); % too short: last T peak
                    hg = half_gaussian_bounds(env_l, fs, c, c, e_end, hg_opts, pol=+1, k=p.hg_k);
                else
                    hg = half_gaussian_bounds(y(l, :), fs, last, last, e_end, hg_opts, pol=pol, k=p.hg_k);
                end
                te = round_idx(hg.offset, @(v) min(e_end, v));
            otherwise
                te = zhang_end(y(l, :), last, e_end, wTl, pol, lfloor, at_window);
        end
        if isempty(te)          % the wave reaches the end of the search window: not delineated
            continue
        end
        % lead T onset: the knee between the lead's QRS offset and its T peak
        ton = knee(y(l, :), pt.qrs_offset, first);
        pt.t_onset = ton; pt.t_peak = first; pt.t_offset = te;
        leads{l} = pt;
    end
    if strcmp(p.t_off_lead_rule, 'aha4') && ~isempty(g_te)
        % AHA/ACCF/HRS recommendations, part IV, p. 5: 'When the QT interval is measured in individual leads, the
        % lead showing the longest QT should be used ... if this measurement differs by more than 40 ms from that in
        % other leads, the measurement may be in error, and measurements from adjacent leads should be considered':
        % the latest lead T end, stepping down past any that lies more than t_off_lead_outlier_ms after the next
        % latest (read as the next one in order); the global T end is that lead's (later or earlier than the RMS
        % curve's)
        ends = lead_t_ends(leads, t_idx, y, p, t_big);
        % Step down from the latest lead T end while it is an outlier against the next one.
        gap = ms(p.t_off_lead_outlier_ms);
        i = 1;
        while i + 1 <= numel(ends) && ends(i) - ends(i + 1) > gap
            i = i + 1;
        end
        if ~isempty(ends)
            glob.t_offset = ends(i);
        end
    end
    % 'offsets are defined as the latest deflection in any lead ... the QT interval is measured from the
    % earliest detection of depolarization in any lead to the latest detection of repolarization in any lead'
    % (GE 12SL Physician's Guide, p. 27): with t_off_lead_k, the global T end reaches the k-th latest lead T end
    % (as the QRS offset, qrs_off_lead_k), over the leads whose T wave is not low (t_lead_low_frac of the
    % largest; a low, flat T wave has no sharp end)
    if truthy(p.t_off_lead_k), kt = fix(p.t_off_lead_k); else, kt = 0; end
    if kt > 0 && ~isempty(g_te)
        ends = lead_t_ends(leads, t_idx, y, p, t_big);
        % against the current global T end, which the aha4 rule above may have set: the two rules compose in
        % order
        if numel(ends) >= kt && ends(kt) > glob.t_offset % kt counts from 1
            glob.t_offset = ends(kt);
        end
    end
end

% P wave, final pass: not before the previous beat's T end (this T end one RR earlier, plus p_after_t_ms).
p_a = max(1, g_on - ms(p.p_search_ms));
if has_rr && ~isempty(getpt(glob, 't_offset'))
    p_a = max(p_a, glob.t_offset - ms(rr_ms) + ms(p.p_after_t_ms));
end
gp = find_p(p_a, ctx);
if isempty(gp)
    gp = struct('p_onset', [], 'p_peak', [], 'p_offset', []);
end
glob.p_onset = gp.p_onset; glob.p_peak = gp.p_peak; glob.p_offset = gp.p_offset;
wP = ctx.wP; wPo = ctx.wPo;
% Lead P points: inside the global P wave; a lead whose P wave is large enough gets its own bounds by the area
% indicator (within p_lead_slack_ms of the global bounds), the global bounds when its peak is not inside them.
for l = 1 : nl
    pt = leads{l};
    if isempty(gp.p_onset)
        pt.p_onset = []; pt.p_peak = []; pt.p_offset = [];
        leads{l} = pt;
        continue
    end
    on = gp.p_onset; off = gp.p_offset;
    [~, k] = max(abs(y(l, on : off))); kk = on + k - 1;
    if abs(y(l, kk)) >= p.p_lead_min_uv
        pol = sign(y(l, kk)); if pol == 0, pol = 1; end % a zero peak (p_lead_min_uv 0) counts as positive
        lon = zhang_start(y(l, :), max(p_a, on - ms(p.p_lead_slack_ms)), kk, wP, pol);
        loff = zhang_end(y(l, :), kk, min(pt.qrs_onset, off + ms(p.p_lead_slack_ms)), wPo, pol);
        if ~isempty(lon), on = max(on, lon); end
        if ~isempty(loff), off = min(off, loff); end
        if ~(on < kk && kk < off)
            on = gp.p_onset; off = gp.p_offset;
        end
    end
    % the lead P peak is the largest interior local extremum of |y| between the bounds (an argmax on
    % a monotone lead would fall on the onset or the end); none: the global P peak when it lies inside the bounds, else
    % the lead's P wave is not delineated
    off = min(off, pt.qrs_onset); % the lead's P wave ends by its QRS onset
    av = abs(y(l, on : off));
    loc = local_max(av);
    if ~isempty(loc)
        [~, i] = max(av(loc));
        kk = on + loc(i) - 1;
    elseif on < gp.p_peak && gp.p_peak < off
        kk = gp.p_peak;
    else
        pt.p_onset = []; pt.p_peak = []; pt.p_offset = [];
        leads{l} = pt;
        continue
    end
    pt.p_onset = on; pt.p_peak = kk; pt.p_offset = off;
    leads{l} = pt;
end

% U wave per lead (after the T end, before the next P wave or QRS).
u_lim = min(n, t_end);          % t_end holds the next-QRS limit even without RR
if has_rr && ~isempty(gp.p_onset)
    u_lim = min(u_lim, gp.p_onset + ms(rr_ms) - ms(p.u_before_next_p_ms));
end
hf = x - xw;                         % what the 25 Hz low-pass removed: the beat's own noise level
wU = max(2, ms(p.u_window_ms)); % w = 1 gives a zero area indicator at every sample
% unitless: the consistency factor of the median absolute deviation for a Gaussian SD (1 / Phi^-1(3/4))
MAD_TO_SD = 1.4826;
for l = 1 : nl
    pt = leads{l};
    if isempty(getpt(pt, 't_offset'))
        if isfield(pt, 't_offset')        % no T wave: no U wave either
            pt.u_onset = []; pt.u_peak = []; pt.u_offset = [];
            leads{l} = pt;
        end
        continue
    end
    % Search window: u_gap_ms to u_search_ms after the lead's T end, within the limit above.
    a = pt.t_offset + ms(p.u_gap_ms);
    b = min(u_lim, pt.t_offset + ms(p.u_search_ms));
    if b - a < ms(p.u_min_search_ms)
        continue                    % no room to look: not delineated
    end
    % Deflection from the line joining the two ends of the window (removes the T tail's slope and the baseline).
    line = y(l, a) + (y(l, b) - y(l, a)) * ((a : b) - a) / (b - a);
    us = y(l, a : b) - line;
    tpol = sign(y(l, pt.t_peak)); if tpol == 0, tpol = 1; end % a zero T peak counts as positive
    if p.u_concordant
        [~, k] = max(tpol * us);
    else
        [~, k] = max(abs(us));
    end
    noise = MAD_TO_SD * median(abs(hf(l, :) - median(hf(l, :))));     % robust SD (MAD)
    % A U wave of the wrong polarity has no amplitude when only concordant U waves are looked for.
    amp = abs(us(k));
    if p.u_concordant && sign(us(k)) ~= tpol
        amp = 0.0;
    end
    % Present: an interior peak above both the absolute and the noise-relative thresholds.
    if 1 < k && k < numel(us) && amp >= max(p.u_min_uv, p.u_noise_k * noise)
        pol = sign(us(k));
        % the detrended window in place on the beat axis, zero outside, for the area indicator
        sig = [zeros(1, a - 1), us, zeros(1, n - b)];
        uon = zhang_start(sig, a, a + k - 1, wU, pol);
        uoff = zhang_end(sig, a + k - 1, b, wU, pol);
        if ~isempty(uon) && ~isempty(uoff) && a < uon && uon < a + k - 1 && a + k - 1 < uoff    % onset not at the search start
            pt.u_onset = uon; pt.u_peak = a + k - 1; pt.u_offset = uoff;
            leads{l} = pt;
            continue
        end
    end
    pt.u_onset = []; pt.u_peak = []; pt.u_offset = [];
    leads{l} = pt;
end

% Order check per lead and globally (a wave out of order is left out: not delineated).
for l = 1 : nl
    leads{l} = order(leads{l});
end
glob = order(glob);
% Global extremes over the leads: the earliest onsets and the latest offsets (NaN when no lead has the point).
ext = struct('qrs_onset', min(cellfun(@(s) s.qrs_onset, leads)), ...
    'qrs_offset', max(cellfun(@(s) s.qrs_offset, leads)));
keys = {'p_onset', 'p_offset', 't_offset'};
fns = {@min, @max, @max};
for q = 1 : 3
    vv = [];
    for l = 1 : nl
        e = getpt(leads{l}, keys{q});
        if ~isempty(e), vv(end + 1) = e; end %#ok<AGROW>
    end
    if isempty(vv), ext.(keys{q}) = NaN; else, ext.(keys{q}) = fns{q}(vv); end
end
out = struct('global_points', glob, 'global_extremes', ext);
out.leads = leads;
out.curves = struct('sv', sv, 't_rms', t_rms, 'p_rms', p_rms0, 't_search_end', t_end);
end

function gp = find_p(p_a, ctx)
% find_p - The global P wave in the samples [p_a, p_b] before the QRS onset.
%
% The P peak is the latest hump of the P curve reaching p_hump_frac of the largest; it must reach p_min_uv in
% one of the P curve's leads. Its onset and end come from the rule p_bound_rule, tightened on the slope curve
% and corrected when they sit at the edge of the search. Returns a struct with p_onset, p_peak, p_offset
% (1-based samples), or [] when no P wave is found.
p = ctx.p; y = ctx.y; xw = ctx.xw; p_idx = ctx.p_idx; g_on = ctx.g_on; p_b = ctx.p_b; fs = ctx.fs;
ms = @(v) np_round(v * fs / 1000.0);     % ms -> samples
gp = [];
if p_b - p_a < ms(p.p_min_search_ms)
    return
end
p_rms = ctx.p_rms0;
p_slope = ctx.p_slope;
if strcmp(p.p_reference, 'tp_pr_line')
    % the P curve referred to the straight line between the isoelectric levels at the two ends of the
    % search (the TP segment at its start, the PR segment at the QRS onset; straight-line baselines between
    % isoelectric points, MEANS Physicians' Manual, p. 4; Philips' reference line from P onset, Philips DXL
    % Physician's Guide, p. 33), not to the QRS-onset level alone: a baseline that is not at the QRS-onset
    % level at the start of the search otherwise makes the search start the largest 'hump' and hides the P
    % wave (LUDB, BUT PDB)
    k0 = max(1, ms(p.p_line_level_ms)); % at least one sample at low fs
    lv0 = mean(xw(p_idx, p_a : min(size(xw, 2), p_a + k0 - 1)), 2);
    lv1 = mean(xw(p_idx, max(1, g_on - k0) : g_on), 2);
    tt = ((1 : size(xw, 2)) - p_a) / max(1, g_on - p_a); % no division by zero when p_a = g_on
    line = lv0 + (lv1 - lv0) .* tt;
    dv = xw(p_idx, p_a : g_on) - line(:, p_a : g_on);
    p_rms(p_a : g_on) = across_leads(dv, 1 : size(dv, 1), ctx.stat);
end
% P peak: the latest local maximum reaching p_hump_frac of the largest (the wave nearest the QRS; the
% preceding T or U tail can be the larger hump), else the largest.
seg = p_rms(p_a : p_b);
[~, k] = max(seg); ppk = p_a + k - 1;
if ~isempty(p.p_hump_frac)
    sm = max(seg);
    loc = local_max(seg);
    loc = loc(seg(loc) >= p.p_hump_frac * sm);
    if ~isempty(loc)
        ppk = p_a + loc(end) - 1;
    end
end
% Present: an interior peak reaching p_min_uv in one of the P curve's leads.
if ~(max(abs(y(p_idx, ppk))) >= p.p_min_uv && p_a < ppk && ppk < p_b)
    return
end
% the P onset is searched no earlier than p_onset_max_before_peak_ms before the P peak ([]: back
% to the search start); with a long search window the onset otherwise runs into a drifting baseline
if isempty(p.p_onset_max_before_peak_ms)
    on_a = p_a;
else
    on_a = max(p_a, ppk - ms(p.p_onset_max_before_peak_ms));
end
% Default bounds: the area indicator on the P curve (positive: an RMS or SD curve).
pon = zhang_start(p_rms, on_a, ppk, ctx.wP, +1.0);
poff = zhang_end(p_rms, ppk, g_on, ctx.wPo, +1.0);
hg_opts = struct('fit', p.hg_fit, 'segment', p.hg_segment, 'shape', p.hg_shape);
if strcmp(p.p_bound_rule, 'half_gaussian')
    % two half-Gaussians fitted on the P curve, one on either side of the P peak (Fattahi and Sameni
    % 2022, p. 7)
    c = ppk;
    if strcmp(p.hg_peak_rule, 'envelope_poly')
        c = first_set(envelope_poly_peak(p_rms, max(p_a, ppk - ms(p.hg_p_half_ms)), ...
            min(g_on, ppk + ms(p.hg_p_half_ms)), order=p.hg_poly_order), ppk); % segment too short: the P peak
    end
    hg = half_gaussian_bounds(p_rms, fs, c, p_a, g_on, hg_opts, pol=+1, k=p.hg_k);
    pon = round_idx(hg.onset, @(v) max(p_a, v));
    poff = round_idx(hg.offset, @(v) min(g_on, v));
end
if strcmp(p.p_bound_rule, 'tangent')
    % P onset and end where the tangents at the steepest rise and fall meet the baselines fitted on
    % either side of the P wave (the half-Gaussian levels)
    hg = half_gaussian_bounds(p_rms, fs, ppk, p_a, g_on, hg_opts, pol=+1, k=p.hg_k);
    lv0 = finite_or_empty(hg.level_left); lv1 = finite_or_empty(hg.level_right); ln0 = []; ln1 = [];
    if strcmp(p.tan_baseline, 'reference')
        lv0 = 0.0; lv1 = 0.0;
    elseif strcmp(p.tan_baseline, 'segment_line')
        if ~isempty(pon), ln0 = segment_line(p_rms, p_a, pon); end
        if ~isempty(poff), ln1 = segment_line(p_rms, poff, g_on); end
    end
    cv0 = []; cv1 = [];
    if strcmp(p.tan_slope, 'half_gaussian')
        cv0 = model_curve(p_rms, numel(p_rms), hg=hg, side='left');
        cv1 = model_curve(p_rms, numel(p_rms), hg=hg, side='right');
    elseif strcmp(p.tan_slope, 'poly3')
        if ~isempty(pon), cv0 = model_curve(p_rms, numel(p_rms), poly=[pon, ppk, 3]); end
        if ~isempty(poff), cv1 = model_curve(p_rms, numel(p_rms), poly=[ppk, poff, 3]); end
    end
    l0 = tangent_baseline_bound(p_rms, fs, ppk, p_a, g_on, pol=+1, side='left', level=lv0, line=ln0, curve=cv0);
    l1 = tangent_baseline_bound(p_rms, fs, ppk, p_a, g_on, pol=+1, side='right', level=lv1, line=ln1, curve=cv1);
    % clipped to the search, and at least one sample from the peak
    pon = round_idx(l0, @(v) min(ppk - 1, max(p_a, v)));
    poff = round_idx(l1, @(v) max(ppk + 1, min(g_on, v)));
end
if any(strcmp(p.p_bound_rule, {'level', 'both'}))
    [lon, loff] = level_bounds(p_rms, p_a, ppk, g_on, p.p_level_frac);
    if strcmp(p.p_bound_rule, 'level')
        pon = lon; poff = loff;
    else
        % 'both': the bound closer to the peak of the two
        pon = combine(pon, lon, @max);
        poff = combine(poff, loff, @min);
    end
end
% Tighten on the slope curve: a bound only moves toward the peak.
if ~isempty(p.p_slope_frac)
    [son, soff] = slope_bounds(p_slope, p_a, ppk, g_on, p.p_slope_frac, ms(p.p_slope_search_ms));
    if any(strcmp(p.p_slope_sides, {'both', 'onset'}))
        pon = combine(pon, son, @max);
    end
    if any(strcmp(p.p_slope_sides, {'both', 'end'}))
        poff = combine(poff, soff, @min);
    end
end
% A P end at the end of the search (p_b or later) is no bound: the edge rule replaces it.
if ~isempty(p.p_end_edge_rule) && ~isempty(poff) && poff >= p_b && p_b - ppk >= 2
    % the last p_gap_ms before the QRS onset hold the reference level (the curve is forced to zero
    % there), so the P curve is read up to p_b, where the P-peak search also stops
    if strcmp(p.p_end_edge_rule, 'knee')
        t_ = ppk : p_b;
        chord = p_rms(ppk) + (p_rms(p_b) - p_rms(ppk)) * (t_ - ppk) / (p_b - ppk);
        below = chord - p_rms(ppk : p_b);
        [bm, i] = max(below);
        if bm > 0
            poff = ppk + i - 1;
        end
    elseif strcmp(p.p_end_edge_rule, 'slope_min')
        % the least slope between the steepest P downstroke and p_b
        hi = min(p_b, ppk + ms(p.p_slope_search_ms));
        if hi > ppk
            [~, i] = max(p_slope(ppk : hi - 1)); idn = ppk + i - 1;
        else
            idn = ppk;
        end
        if p_b - idn >= 2  % a least-slope point needs three samples, as slope_bounds' guard
            [~, i] = min(p_slope(idn : p_b)); poff = idn + i - 1;
        end
    end
end
% A P onset at the start of its search is no bound either.
if ~isempty(p.p_onset_edge_rule) && ~isempty(pon) && pon <= on_a && ppk - on_a >= 2
    if strcmp(p.p_onset_edge_rule, 'knee')
        % the corner below the chord, mirrored from the P end: where the TP line meets the rising wave
        t_ = on_a : ppk;
        chord = p_rms(on_a) + (p_rms(ppk) - p_rms(on_a)) * (t_ - on_a) / (ppk - on_a);
        below = chord - p_rms(on_a : ppk);
        [bm, i] = max(below);
        if bm > 0
            pon = on_a + i - 1;
        end
    elseif strcmp(p.p_onset_edge_rule, 'not_found')
        return
    else
        error('ecg_delineate_avg_beat:p_onset_edge_rule', 'unknown p_onset_edge_rule ''%s''', p.p_onset_edge_rule);
    end
end
% A P wave needs both bounds, in order, ending by the QRS onset.
if ~isempty(pon) && ~isempty(poff) && pon < ppk && ppk < poff && poff <= g_on
    gp = struct('p_onset', pon, 'p_peak', ppk, 'p_offset', poff);
end
end

function ends = lead_t_ends(leads, t_idx, y, p, t_big)
% The T ends of the T curve's leads whose T wave is delineated and not low (t_lead_low_frac of the largest
% t_big), latest first.
ends = [];
for l = t_idx
    te_l = getpt(leads{l}, 't_offset'); tp_l = getpt(leads{l}, 't_peak');
    if ~isempty(te_l) && ~isempty(tp_l) && ...
            ~(truthy(p.t_lead_low_frac) && abs(y(l, tp_l)) < p.t_lead_low_frac * t_big)
        ends(end + 1) = te_l; %#ok<AGROW>
    end
end
ends = sort(ends, 'descend');
end

function v = combine(a, b, fn)
% The bound a, or b when a is missing, or fn(a, b) of the two ([] when both are missing).
if isempty(a)
    v = b;
elseif isempty(b)
    v = a;
else
    v = fn(a, b);
end
end

function c = across_leads(v, rows, stat)
% The curve over leads rows of v (leads x samples): RMS, or the standard deviation across the leads.
if ~strcmp(stat, 'rms') && numel(rows) < 2     % the SD across one lead is zero
    error('ecg_delineate_avg_beat:curve_leads', 'curve_stat ''std'' / ''std_signal'' needs at least two curve leads');
end
if strcmp(stat, 'rms')
    c = sqrt(mean(v(rows, :) .^ 2, 1));
else
    c = std(v(rows, :), 1, 1);     % numpy std: normalized by the number of leads
end
end

function loc = local_max(seg)
% The interior samples j (1-based in seg) with seg(j) >= both neighbors.
L = numel(seg);
if L < 3
    loc = zeros(1, 0);
    return
end
j = 2 : L - 1;
loc = j(seg(j) >= seg(j - 1) & seg(j) >= seg(j + 1));
end

function v = getpt(pt, k)
% The point k of a point struct, or [] when the field is left out (not delineated) or [] (absent).
v = [];
if isfield(pt, k) && ~isempty(pt.(k))
    v = pt.(k);
end
end

function tf = truthy(v)
% A number that is given and not zero (an option off when [] or 0).
tf = ~isempty(v) && v ~= 0;
end

function c = first_set(c, d)
% c unless it is missing ([] or NaN), else the default d (a sample index 1 is a set index).
if isempty(c) || isnan(c)
    c = d;
end
end

function v = finite_or_empty(v)
% A fit field of half_gaussian_bounds (NaN when the side is not fitted) as a number, or [] when missing.
if isempty(v) || ~isfinite(v)
    v = [];
end
end

function r = round_idx(v, clip)
% The rounded, clipped 1-based fractional index v; [] when v is missing ([] or NaN).
if isempty(v) || isnan(v)
    r = [];
    return
end
r = np_round(clip(v) - 1) + 1;     % numpy rounding (half to even) of the 0-based index
end

function g = gradient_samples(x)
% numpy.gradient along the samples (axis 1) of a leads x samples matrix; zeros below 2 samples.
if size(x, 2) < 2
    g = zeros(size(x));
else
    g = np_gradient(x, 2);
end
end
