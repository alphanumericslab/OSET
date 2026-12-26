function out = delineate_12lead_run(ecg, fs, leads, p, fallback)
% delineate_12lead_run - Private chain of the 12-lead delineation
%   (ecg_delineate_12lead and its stages).
%
%   The stages: pace spikes are removed, the leads are filtered (diagnostic
%   high-pass and mains notch, or an OSET baseline), R peaks are detected on all
%   leads together and refined, beats are grouped by QRS shape, the dominant beats
%   are averaged (median beat), and the median beat is delineated per lead and
%   globally. The global points are then taken from the beats one by one (the
%   per-beat median), from an external per-beat delineator, or from the Bayesian
%   fusion of several delineators. Last, every beat gets its own points by template
%   matching with its cluster's median beat, and QRS onsets that precede a removed
%   pace spike are moved to the spike.
%
%   The chain works on a params struct with internal names (delineator is the
%   public delineator_params) and on the point structs of the average-beat
%   delineator: names p_onset ... t_offset, [] for an absent wave, a field left out
%   for a point not delineated. Sample indices are 1-based. The public interface,
%   with units and defaults, is ecg_delineate_12lead. The local functions below
%   implement the stages of the chain and their small helpers.
%
% Syntax:
%   out = delineate_12lead_run(ecg, fs, leads, p)
%   out = delineate_12lead_run(ecg, fs, leads, p, fallback)
%
% Inputs:
%   ecg: The ECG, leads x samples (uV), finite, no flat lead
%   fs: Sampling frequency (Hz)
%   leads: Cell array of the lead names (standard spelling), one per row
%   p: Struct of the full parameters (delineate_12lead_defaults names)
%   fallback: The params that made the default fusion fall back (cell array), or
%       [] (default)
%
% Outputs:
%   out: Struct of the results in the delineator's naming (see ecg_delineate_12lead
%       for the public layout): fs, leads, signals, r_peaks, params, filters,
%       filter_info, pace_spikes, pace_spike_ends, failure, bayes, fallback,
%       partial_window, per_beat_failed, per_beat_points; with R peaks also avg, avg_center,
%       avg_points, global_points, own_points, avg_beats_used, labels, lags,
%       cluster_corr, rr_ms, rr_next_ms, p_sync, global_multilead,
%       global_extremes, sv_leads, curves, beats, clusters, beat_corr,
%       beat_p_corr, paced_onsets. With no R peak, only the filtering results and
%       failure 'no R peak found'.
%
%   Errors: ecg_delineate_12lead:param for a parameter that is not valid (the only
%   error of a Bayesian-fusion component that is re-raised; any other error of a
%   component is a failure of that method on the record's data).
%
% References:
%   Li Q, Barnett K, Xue J, et al. Fusion-based QT interval estimation for enhanced
%   long QT detection on a South African population using mobile ECG. Physiol Meas
%   2026;47:025011. doi:10.1088/1361-6579/ae3fe4 (the median of per-beat estimates)
%   Rautaharju PM, Surawicz B, Gettes LS, et al. AHA/ACCF/HRS recommendations for
%   the standardization and interpretation of the electrocardiogram: part IV.
%   Circulation 2009;119:e241-e250. doi:10.1161/CIRCULATIONAHA.108.191096 (a lead's
%   QT more than 40 ms from the others' may be in error)
%   de Chazal P, O'Dwyer M, Reilly RB. Automatic classification of heartbeats
%   using ECG morphology and heartbeat interval features. IEEE Trans Biomed Eng
%   2004;51(7):1196-1206. doi:10.1109/TBME.2004.827359 (the 200 ms and 600 ms
%   cascaded-median baseline)
%   Further references: see ecg_delineate_12lead.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Average-beat window after the R peak capped by the following RR
%       (avg_post_rr_margin_ms) and floored at the delineator's
%       qrs_peak_search_ms; the extra pace-spike search margin is the parameter
%       paced_spike_extra_ms (default unchanged)
%   2026: wavedet ('required' or 'exclude') checked; 'exclude' with
%       fiducial_source 'wavedet' is an ecg_delineate_12lead:param error
%   2026 (v5.1.0): cluster_exclude_incomplete (default true): a beat the record does not wholly contain gets no
%         cluster (label 0), is not dominant, enters no average beat and gets no points; the results carry
%         incomplete (logical per beat). When no beat is complete, every beat is clustered as before
%   2026 (v5.1.0): bayes_gate_ms is checked at the start
%       (ecg_delineate_12lead:param naming it); a per-beat delineation that
%       raises counts as a beat without the waves in the majority rule of the
%       per-beat median (it was left out of the count); rr_ms passed to
%       ecg_delineate_avg_beat by position
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5, fallback = []; end
[~, c] = delineate_12lead_defaults();
% Check the params that are read only later.
if ~any(strcmp(p.global_points, {'multilead', 'extremes'}))
    error('ecg_delineate_12lead:param', 'global_points: %s is not ''multilead'' or ''extremes''', ...
        py_repr(p.global_points));
end
if isstruct(p.wavedet_params) && isempty(fieldnames(p.wavedet_params))   % no wavedet params is []
    p.wavedet_params = [];
end
fs = double(fs);
raw = double(ecg);
leads = cellstr(leads);
leads = leads(:).';
if ischar(p.wavedet_slr_leads) && strcmp(p.wavedet_slr_leads, 'independent')
    if isempty(p.wavedet_params), p.wavedet_params = struct(); end
    p.wavedet_params.slr_leads = lead_rows(leads, c.sv_leads);
elseif ~isempty(p.wavedet_slr_leads)
    error('ecg_delineate_12lead:param', 'wavedet_slr_leads: %s is not None or ''independent''', ...
        py_repr(p.wavedet_slr_leads));
end
if ~any(strcmp(p.t_end_global, {'per_beat', 'leads'}))
    error('ecg_delineate_12lead:param', 't_end_global: %s is not ''per_beat'' or ''leads''', py_repr(p.t_end_global));
end
if ~(ischar(p.wavedet) && any(strcmp(p.wavedet, {'required', 'exclude'})))
    error('ecg_delineate_12lead:param', 'wavedet: %s is not ''required'' or ''exclude''', py_repr(p.wavedet));
end
if strcmp(p.wavedet, 'exclude') && strcmp(p.fiducial_source, 'wavedet')
    error('ecg_delineate_12lead:param', ['wavedet ''exclude'' with fiducial_source ''wavedet'': the wavedet marks ' ...
        'cannot be excluded']);
end
% The fusion's outlier gate (ms), named as the caller passed it (fusion_blue would name its own gate).
g = p.bayes_gate_ms;
if ~(isnumeric(g) && isempty(g)) && ~(isnumeric(g) && isreal(g) && isscalar(g) && isfinite(g) && g > 0)
    error('ecg_delineate_12lead:param', 'bayes_gate_ms: %s is not None or a finite number > 0 (ms)', py_repr(g));
end
n = size(raw, 2);
% Pace spikes, detected on the independent leads, are removed before filtering (12SL removes them too, GE 12SL
% Physician's Guide, p. 22); their ends are kept for the paced-onset clamp.
spikes = zeros(1, 0);
extent = zeros(2, 0);
x_in = raw;
if p.remove_pace_spikes
    ind = lead_rows(leads, c.sv_leads);
    if isempty(ind), ind = 1 : numel(leads); end
    [spikes, ~, extent] = pace_spike_detect(raw(ind, :), fs);
    extent = reshape(double(extent), 2, []);
    if ~isempty(spikes)
        x_in = pace_spike_remove(raw, spikes, fs, half_width_ms=p.pace_spike_half_width_ms, extent=extent);
    end
end
% Diagnostic filtering: zero-phase high-pass and mains notch, or the notch and an OSET baseline subtracted.
bm = p.baseline_method;
hp = [];
if strcmp(bm, 'highpass'), hp = p.hp_cutoff_hz; end
[x, finfo] = ecg_prefilter_diagnostic(x_in, fs, hp_cutoff=hp, mains=p.mains);
if ~strcmp(bm, 'highpass')
    x = x - baseline(x, fs, bm, p);
    finfo.text = sprintf('baseline: %s (OSET); %s', bm, finfo.text);
end
if ~isempty(spikes)
    finfo.text = sprintf('%d pace spike(s) removed (oset.ecg.pacing.pace_spike_remove, %s%g ms); %s', ...
        numel(spikes), char(177), p.pace_spike_half_width_ms, finfo.text);
end

% R peaks; without any, the record has no beats and no points.
r = detect_r_peaks(x, fs, p, c);
out = struct('fs', fs, 'leads', {leads}, 'signals', x, 'r_peaks', r, 'params', p, 'filters', finfo.text, ...
    'filter_info', finfo, 'pace_spikes', double(spikes(:).'), 'pace_spike_ends', zeros(1, 0), 'failure', [], ...
    'bayes', [], 'fallback', {fallback}, 'partial_window', [], 'per_beat_failed', [], ...
    'per_beat_points', []);
if ~isempty(spikes)
    out.pace_spike_ends = double(extent(2, :));
end
if isempty(r)
    out.failure = 'no R peak found';
    return
end

% Beats grouped by QRS shape; cluster 1 is the dominant shape. A beat's alignment sample is its R peak moved by
% its template lag.
% A beat the record does not wholly contain (its window leaves the record or enters a flat run of all recorded
% leads at the record's edge; the run is looked for on the recorded ECG, since the filters turn it into a
% transient) is incomplete: no cluster (label 0), not dominant, no points. When no beat is complete, every beat is
% clustered (a record of edge beats only is still delineated); incomplete reports the beats either way.
ckw = {'corr_threshold', p.cluster_corr, 'amp_ratio', p.cluster_amp_ratio, ...
    'width_tol_ms', p.cluster_width_tol_ms, 'tie_beats', p.cluster_tie_beats, 'edge_signal', raw};
[labels, lags, corr, incomplete] = beat_clustering_correlation(x, fs, r, ...
    'exclude_incomplete', logical(p.cluster_exclude_incomplete), ckw{:});
if ~any(labels == 1)
    [labels, lags, corr, incomplete] = beat_clustering_correlation(x, fs, r, 'exclude_incomplete', false, ckw{:});
end
normal = labels == 1;
pos = r + lags;
sv = curve_leads(leads, p, c);
[rr, rr_next] = rr_ms(r, normal, fs, c);

% The dominant beats' average beat, delineated per lead and globally.
[avg, center, used, partial] = average(x, fs, pos(normal), p, n, rr_next);
dl = avg_beat(avg, fs, center, rr, p.delineator, sv, rr_next);
beat_fails = {};
% The points of the average beat are replaced by medians over the dominant beats, delineated one by one by ours
% or by an external delineator ('bayes' starts from ours).
fsrc = p.fiducial_source;
switch fsrc
    case 'average'
    case {'per_beat_median', 'bayes'}
        [outs, beat_fails, idx] = delineate_12lead_per_beat_outs(x, fs, pos(normal), size(avg, 2), center, rr, ...
            rr_next, p.delineator, sv);
        % The beats' own points are kept as they enter the merge (info.per_beat_points).
        dominant = find(normal);
        out.per_beat_points = delineate_12lead_per_beat_points(dl, outs, numel(beat_fails), dominant(idx));
        dl = delineate_12lead_merge_beat_points(dl, outs, numel(beat_fails));
    case {'wavedet', 'lsim'}
        dl = delineate_12lead_merge_beat_points(dl, external_outs(x, fs, pos(normal), center, size(avg, 2), p, ...
            fsrc, pos, c));
    otherwise
        error('ecg_delineate_12lead:param', 'fiducial_source: unknown %s', py_repr(fsrc));
end
if strcmp(p.t_end_global, 'leads')
    dl = global_t_end_from_leads(dl, p, fs);
end
% P synchrony: the average beat's P wave is dropped when the dominant beats' P segments do not match it.
p_sync = NaN;
if isfield(dl, 'own_global_points'), gm = dl.own_global_points; else, gm = dl.global_points; end
if ~isempty(delineate_12lead_get(gm, 'p_onset')) && ~isempty(p.p_sync_min)
    p_sync = wave_synchrony_index(x, pos(normal), avg, center, gm.p_onset, delineate_12lead_get(gm, 'p_offset'));
    if ~isfinite(p_sync), p_sync = NaN; end
    if ~isnan(p_sync) && p_sync < p.p_sync_min
        names = {'global_points', 'global_extremes', 'own_global_points', 'own_global_extremes'};
        for i = 1 : numel(names)
            if isfield(dl, names{i}), dl.(names{i}) = clear_p(dl.(names{i})); end
        end
        for i = 1 : numel(dl.leads)
            dl.leads{i} = clear_p(dl.leads{i});
        end
    end
end
if strcmp(p.global_points, 'multilead'), gkey = 'global_points'; else, gkey = 'global_extremes'; end
ends = out.pace_spike_ends;
avg_beats_used = find(normal & ismember(pos, used));
if strcmp(fsrc, 'bayes')
    % Last, the fusion replaces the final global points. Ours enters it as in the calibration, which took our
    % final points: after the P-synchrony check above and with the paced-onset clamp applied to a copy (the
    % clamp of the fused points follows, in paced_onsets).
    ours = dl.(gkey);
    if ~isempty(ends) && p.paced_onset_at_spike
        lim = p.paced_onset_max_ms * fs / 1000.0;
        s_end = paced_avg_spike(ends, r(avg_beats_used), pos(avg_beats_used), center, lim, fs, ...
            p.paced_spike_extra_ms);
        if ~isempty(s_end)
            ours = clamp_onset(ours, s_end, lim);
        end
    end
    [out.bayes, dl] = delineate_12lead_bayes_points(dl, raw, fs, leads, p, center, size(avg, 2), ours);
end
out.avg = avg;
out.avg_center = center;
out.avg_points = dl.leads;
out.global_points = dl.(gkey);
if isfield(dl, ['own_' gkey]), out.own_points = dl.(['own_' gkey]); else, out.own_points = []; end
out.avg_beats_used = avg_beats_used;
out.labels = labels;
out.lags = lags;
out.cluster_corr = corr;
out.incomplete = incomplete;
out.rr_ms = rr;
out.rr_next_ms = rr_next;
out.p_sync = p_sync;
out.global_multilead = dl.global_points;
out.global_extremes = dl.global_extremes;
if isempty(sv), out.sv_leads = leads; else, out.sv_leads = leads(sv); end
out.curves = dl.curves;

% Points of every beat: each cluster's median beat is delineated (the dominant one is the average beat above)
% and matched to the cluster's beats by template correlation.
nb = numel(r);
beats = struct('r_peak', num2cell(r), 'normal', num2cell(normal), 'points', {struct()}, ...
    'template', num2cell(labels));
ks = unique(labels(labels >= 1));    % an incomplete beat (label 0) has no cluster and gets no points
clusters = struct('n', cell(1, max(ks)), 'points', [], 'p_note', []);
beat_corr = repmat({struct()}, 1, nb);
beat_p_corr = NaN(1, nb);
g0 = dl.global_points;
t_end_rel = [];
if ~isempty(delineate_12lead_get(g0, 't_offset')), t_end_rel = g0.t_offset - center; end
for k = ks
    members = find(labels == k);
    p_note = [];
    if k == 1
        tpl = avg; cc = center; tp = dl.global_points;
    else
        % The RR that follows the cluster's beats bounds its window and its T search.
        fol = (r(members(members < nb) + 1) - r(members(members < nb))) * 1000.0 / fs;
        if isempty(fol), rn = rr_next; else, rn = np_percentile(fol, c.rr_next_percentile); end
        [tpl, cc] = average(x, fs, pos(members), p, n, rn);
        d = avg_beat(tpl, fs, cc, rr, p.delineator, sv, rn);
        tp = d.global_points;
        % A non-dominant cluster's P wave that starts before the preceding beat's T end (the median preceding RR
        % before the cluster's R peak, plus the dominant T end) is not delineated.
        prev = r(members(members > 1)) - r(members(members > 1) - 1);
        if ~isempty(delineate_12lead_get(tp, 'p_onset')) && ~isempty(t_end_rel) && ~isempty(prev)
            prev_t_end = preceding_t_end(cc, prev, t_end_rel);
            if tp.p_onset <= prev_t_end
                tp = remove_fields(tp, {'p_onset', 'p_peak', 'p_offset'});
                p_note = 'P wave of the cluster''s median beat before the preceding T end: not delineated';
            end
        end
    end
    [pts, cors] = ecg_beat_points_template(x, fs, pos(members), tpl, cc, tp, lag_ms=p.beat_lag_ms, ...
        min_corr=p.beat_min_corr);
    for j = 1 : numel(members)
        i = members(j);
        q = pts{j};
        % A non-dominant beat's P points need a close P match (beat_p_min_corr_other).
        w = fieldnames(cors{j});
        bc = struct();
        for m = 1 : numel(w)
            v = cors{j}.(w{m});
            if ~isfinite(v), v = []; end
            bc.(w{m}) = v;
        end
        beat_corr{i} = bc;
        if isfield(bc, 'p') && ~isempty(bc.p), beat_p_corr(i) = bc.p; end
        if k ~= 1 && ~isempty(delineate_12lead_get(q, 'p_onset')) && ...
                (isnan(beat_p_corr(i)) || beat_p_corr(i) < p.beat_p_min_corr_other)
            q = remove_fields(q, {'p_onset', 'p_peak', 'p_offset'});
        end
        beats(i).points = beat_order(q);
    end
    clusters(k).n = numel(members);
    clusters(k).points = tp;
    clusters(k).p_note = p_note;
end
% Count the per-beat delineations that raised, by reason (in the order of their first occurrence).
[texts, ~, grp] = unique(beat_fails, 'stable');
reasons = struct('text', texts(:).', 'count', num2cell(accumarray(grp(:), 1, [numel(texts), 1]).'));
out.beats = beats;
out.clusters = clusters;
out.beat_corr = beat_corr;
out.beat_p_corr = beat_p_corr;
out.paced_onsets = [];
out.partial_window = partial;
out.per_beat_failed = struct('n', numel(beat_fails), 'reasons', reasons);
% Paced beats: QRS onsets before a removed spike move to the spike.
if ~isempty(spikes) && p.paced_onset_at_spike
    out.global_multilead = dl.global_points;
    out.global_extremes = dl.global_extremes;
    out = paced_onsets(out, ends, pos, center, p, fs);
end
end

function rows = lead_rows(leads, names)
% The rows (1-based) of the leads names present, in the order of names.
rows = [];
for i = 1 : numel(names)
    k = find(strcmp(leads, names{i}), 1);
    if ~isempty(k), rows(end + 1) = k; end %#ok<AGROW>
end
end

function sv = curve_leads(leads, p, c)
% The rows of the global (multilead) curves: the 8 independent leads ('independent', default) or every lead
% ('all'); [] when fewer than two are present (then the delineator uses all).
if strcmp(p.global_curve_leads, 'all')
    if numel(leads) >= 2, sv = 1 : numel(leads); else, sv = []; end
    return
end
if ~strcmp(p.global_curve_leads, 'independent')
    error('ecg_delineate_12lead:param', 'global_curve_leads: %s is not ''independent'' or ''all''', ...
        py_repr(p.global_curve_leads));
end
sv = lead_rows(leads, c.sv_leads);
if numel(sv) < 2, sv = []; end
end

function b = baseline(x, fs, method, p)
% Baseline wander of x (leads x samples, uV), to be subtracted; same shape and unit as x.
%
% 'lp': a zero-phase low-pass at baseline_lp_hz; 'median_200_600': two cascaded medians of baseline_median_ms
% and baseline_median2_ms (de Chazal et al. 2004); 'mdmn': a median then a moving mean; 'md_md_mn': the two
% medians then a moving mean of baseline_median_ms. Window lengths are odd sample counts so that the median is
% centered. ecg_delineate_12lead:param for another method.
n = @(ms) max(1, bitor(np_round(ms * fs / 1000.0), 1));     % odd window lengths (samples)
w1 = p.baseline_median_ms; w2 = p.baseline_median2_ms;
switch method
    case 'lp'
        b = lp_filter_zero_phase(x, p.baseline_lp_hz / fs);
    case 'median_200_600'
        b = baseline_sliding_window(baseline_sliding_window(x, n(w1), 'md'), n(w2), 'md');
    case 'mdmn'
        b = baseline_sliding_window(baseline_sliding_window(x, n(w1), 'md'), n(w2), 'mn');
    case 'md_md_mn'
        b = baseline_sliding_window(baseline_sliding_window(x, n(w1), 'md'), n(w2), 'md');
        b = baseline_sliding_window(b, n(w1), 'mn');
    otherwise
        error('ecg_delineate_12lead:param', 'baseline_method: unknown method %s', py_repr(method));
end
end

function r = detect_r_peaks(x, fs, p, c)
% R peaks (1-based samples) of the filtered leads x (leads x samples).
%
% The likelihood-based detector runs on all usable leads together (its long-record version beyond
% long_record_s); its candidates are refined across leads to the main QRS peak (one fiducial per beat),
% candidates of low QRS-band energy are rejected (T or P waves taken for beats), and long RR gaps are searched
% again for missed beats. Returns an empty row when no lead is usable.
x_all = x;
% The detector fails on flat or non-finite leads: it sees only the usable ones.
ok = all(isfinite(x), 2) & (max(x, [], 2) - min(x, [], 2) > 0);
if ~any(ok)
    r = zeros(1, 0);
    return
end
x = x(ok, :);
ws = warning('off', 'all');
restore = onCleanup(@() warning(ws));
if size(x, 2) / fs > c.long_record_s
    [~, ~, cand] = peak_det_likelihood_long_recs(x, fs);
else
    [~, ~, cand] = peak_det_likelihood(x, fs);
end
clear restore
cand = double(cand(:).');
% Refinement, rejection and gap search work on all leads.
x = x_all;
r = peak_det_refine_multilead(x, fs, cand, search_ms=p.rpeak_search_ms, refractory_ms=p.rpeak_refractory_ms);
if p.rpeak_min_energy_frac
    r = peak_det_reject_low_energy(x, fs, r, energy_frac=p.rpeak_min_energy_frac);
end
if p.rpeak_gap_factor
    [r2, added] = peak_det_gap_search(x, fs, r, gap_factor=p.rpeak_gap_factor);
    % Beats found in a gap are refined with the others (the refractory period applies to the new set).
    if ~isempty(added)
        r = peak_det_refine_multilead(x, fs, r2, search_ms=p.rpeak_search_ms, refractory_ms=p.rpeak_refractory_ms);
    end
end
r = double(r(:).');
end

function [pre, post] = avg_window(fs, p, rr_next)
% The samples of the average-beat window before and after the alignment sample.
%
% pre is avg_pre_ms. post is avg_post_ms, capped at rr_next - avg_post_rr_margin_ms when the RR that follows the
% averaged beats (rr_next, ms) is known: above about 86 bpm a fixed 700 ms reaches the next beat, whose QRS would
% enter the average beat (smeared by the beat-to-beat RR changes) and every beat's own window. With fewer than two
% beats there is no RR (rr_next []), and post stays avg_post_ms. The R peaks are at least the refractory period
% (rpeak_refractory_ms, 200 ms by default) apart, so a capped post is still longer than the QRS after the R peak.
% The cap never takes post below the average-beat delineator's R-peak search half-width (qrs_peak_search_ms of
% delineator, 60 ms by default): a margin set at or above the RR (or a lowered refractory period) would leave post
% at or below zero, and the average beat would not hold the QRS its delineator looks for. The defaults never reach
% this floor (post >= 200 - 60 = 140 ms). pre is not capped: the delineator searches nothing before the P search,
% which starts at most p_rr_frac of the RR before the QRS onset, after the previous beat's QRS; samples before it
% enter only the curves' percentile floors.
pre = np_round(p.avg_pre_ms * fs / 1000.0);
post_ms = p.avg_post_ms;
if ~isempty(rr_next) && ~isempty(p.avg_post_rr_margin_ms)
    % ms: the R-peak search half-width of the average-beat delineator, the floor of the capped window
    if isstruct(p.delineator) && isfield(p.delineator, 'qrs_peak_search_ms')
        floor_ms = p.delineator.qrs_peak_search_ms;
    else
        d = avg_beat_defaults();
        floor_ms = d.qrs_peak_search_ms;
    end
    post_ms = min(post_ms, max(rr_next - p.avg_post_rr_margin_ms, floor_ms));
end
post = round(post_ms * fs / 1000.0);      % rr_next may fall between samples: half away from zero
end

function [avg, center, use, partial] = average(x, fs, pos, p, n, rr_next)
% Average beat (avg_kind) of the beats at pos (alignment samples), all leads on one time axis.
%
% The window is avg_window(fs, p, rr_next): avg_pre_ms before the alignment sample, and avg_post_ms after it, capped
% by the RR that follows the averaged beats (rr_next, ms; []: not capped). Only the beats whose full window lies
% in the record are averaged, so that every sample of the average has the same beats; when none does, every beat
% is averaged on its partial window (partial true). The window is then cut to the samples covered by at least one
% beat. Returns avg leads x samples (uV), center the alignment sample on the average-beat axis (1-based) and the
% positions used.
[pre, post] = avg_window(fs, p, rr_next);
% Prefer the beats whose full window lies in the record, so that every sample averages the same beats.
full = pos(pos - pre >= 1 & pos + post <= n);
partial = isempty(full);
if partial, use = pos; else, use = full; end
[avg, cover] = avg_beat_multilead(x, use, pre, post, method=p.avg_kind);
% Cut the window to the samples covered by at least one beat.
ok = find(cover > 0);
a = ok(1); b = ok(end);
avg = avg(:, a : b);
center = pre + 2 - a;            % the R peak (sample pre + 1) moves by the samples cut at the start
end

function dl = avg_beat(avg, fs, center, rr, delineator, sv, rr_next)
% ecg_delineate_avg_beat, its global extremes in the chain's convention ([] where no lead has the point).
dl = ecg_delineate_avg_beat(avg, fs, center, rr, delineator, sv_leads=sv, next_ms=rr_next);
f = fieldnames(dl.global_extremes);
for i = 1 : numel(f)
    v = dl.global_extremes.(f{i});
    if ~isempty(v) && isnan(v), dl.global_extremes.(f{i}) = []; end
end
end

function outs = external_outs(x, fs, pos, center, width, p, method, pos_all, c)
% The points of every beat of pos from an external per-beat delineator ('wavedet' or 'lsim'), in the layout of
% delineate_12lead_per_beat_outs.
%
% The delineator runs once on the whole record, given our R peaks (pos_all, all beats, so that it sees every
% beat's context), and its marks are moved to each beat's average-beat axis; a point outside the window counts as
% not found. Wavedet gives multilead (global) marks of its own; LSIM is single-lead, so a beat's global point is
% the median of its lead points (rounded to a sample).
outs = {};
pos = double(pos(:).');
if isempty(pos)
    return
end
[nl, n] = size(x);
per_lead = cell(1, nl);
glob = [];
if isempty(pos_all), pos_all = pos; end
% The delineator's R peaks: every beat inside the record, once; idx_of maps each beat of pos to its column.
src = unique(double(pos_all));
src = src(src >= 1 & src <= n);
[~, idx_of] = ismember(pos, src);    % 0 where a beat is not among the delineator's R peaks
if isempty(src)
    return
end
% Run the delineator on the record, with every R peak.
switch method
    case 'wavedet'
        res = ecg_delineate_wavedet(x, fs, src, p.wavedet_params);
        per_lead = res.per_lead;
        glob = res;
    case 'lsim'
        for lead = 1 : nl
            try
                ws = warning('off', 'all');
                restore = onCleanup(@() warning(ws));
                per_lead{lead} = ecg_delineate_lsim(x(lead, :), fs, src);
                clear restore
            catch
                % a lead the method cannot delineate gives no points
                per_lead{lead} = [];
            end
        end
    otherwise
        error('ecg_delineate_12lead:param', 'unknown fiducial_source %s', py_repr(method));
end

% Each beat's marks on its average-beat axis; LSIM's global point is the median of its lead points.
outs = cell(1, numel(pos));
for j = 1 : numel(pos)
    lp = cell(1, nl);
    for lead = 1 : nl
        pt = struct();
        for e = 1 : size(c.ext_names, 1)
            pt.(c.ext_names{e, 2}) = mark_at(per_lead{lead}, c.ext_names{e, 1}, idx_of(j), pos(j), center, width);
        end
        lp{lead} = pt;
    end
    g = struct();
    for e = 1 : size(c.ext_names, 1)
        ours = c.ext_names{e, 2};
        if ~isempty(glob)
            g.(ours) = mark_at(glob, c.ext_names{e, 1}, idx_of(j), pos(j), center, width);
        else
            v = cellfun(@(q) q.(ours), lp, 'UniformOutput', false);
            v = [v{:}];
            if isempty(v), g.(ours) = []; else, g.(ours) = np_round(median(v) - 1) + 1; end
        end
    end
    outs{j} = struct('global_points', g, 'leads', {lp});
end
end

function k = mark_at(d, name, i, q, center, width)
% Mark name of the beat at column i of the delineator's output d (the beat's alignment sample q), on the
% average-beat axis ([] when missing or outside the window).
k = [];
if isempty(d) || ~isfield(d, name) || i == 0
    return
end
v = double(d.(name));
if i > numel(v) || ~isfinite(v(i))
    return
end
k = np_round(v(i) - 1) + 1 - q + center;     % half to even on the 0-based sample (Python round)
if ~(k >= 1 && k <= width), k = []; end
end

function dl = global_t_end_from_leads(dl, p, fs)
% t_end_global 'leads': the global T end is the latest of the merged lead T ends.
%
% A lead whose T end lies more than t_off_lead_outlier_ms (40 ms by default) after the next latest is stepped
% past, as each beat's rule does: a QT measured in one lead that differs by more than 40 ms from the other leads
% may be in error (AHA/ACCF/HRS recommendations, part IV, p. 5). The global T end is kept when the result does
% not lie after the T peak.
dd = avg_beat_defaults();
guard = dd.t_off_lead_outlier_ms;
if isstruct(p.delineator) && isfield(p.delineator, 't_off_lead_outlier_ms')
    guard = p.delineator.t_off_lead_outlier_ms;
end
v = cellfun(@(ld) delineate_12lead_get(ld, 't_offset'), dl.leads, 'UniformOutput', false);
v = sort([v{:}], 'descend');
if isempty(v)
    return
end
% Step past the latest lead T end while it lies more than the guard after the next latest.
k = fs * guard / 1000.0;
while numel(v) > 1 && v(1) - v(2) > k
    v(1) = [];
end
t_peak = delineate_12lead_get(dl.global_points, 't_peak');
if ~isempty(t_peak) && v(1) <= t_peak
    return
end
dl.global_points.t_offset = v(1);
end

function [rr, rr_next] = rr_ms(r, normal, fs, c)
% (median RR between consecutive dominant beats, 25th percentile of the RR that follows a dominant beat), ms.
%
% The first bounds the delineator's search windows; the second, the shortest usual RR after a beat, bounds the
% T-wave search before the next beat. Falls back to all RRs when no pair of dominant beats exists; ([], []) with
% fewer than two beats.
if numel(r) < 2
    rr = []; rr_next = [];
    return
end
% RRs between two dominant beats (nn) and RRs that follow a dominant beat (after).
d = diff(r) * 1000.0 / fs;
nn = d(normal(2 : end) & normal(1 : end - 1));
after = d(normal(1 : end - 1));
if isempty(nn), nn = d; end
if isempty(after), after = d; end
rr = median(nn);
rr_next = np_percentile(after, c.rr_next_percentile);
end

function pts = beat_order(pts)
% Drop the waves of one beat that are out of order with its QRS (left out: not delineated).
%
% A QRS that ends before it starts is dropped; then a P wave ending after the QRS onset and a T wave starting
% before the QRS end are dropped.
on = delineate_12lead_get(pts, 'qrs_onset'); off = delineate_12lead_get(pts, 'qrs_offset');
if ~isempty(on) && ~isempty(off) && off <= on
    pts = remove_fields(pts, {'qrs_onset', 'qrs_offset'});
    on = []; off = [];
end
po = delineate_12lead_get(pts, 'p_offset');
if ~isempty(on) && ~isempty(po) && po > on
    pts = remove_fields(pts, {'p_onset', 'p_peak', 'p_offset'});
end
to = delineate_12lead_get(pts, 't_onset');
if ~isempty(off) && ~isempty(to) && to < off
    pts = remove_fields(pts, {'t_onset', 't_peak', 't_offset'});
end
end

function q = preceding_t_end(center, prev_rr, t_end_rel)
% Sample, on a cluster's median-beat axis with its R peak at center, of the T end of the beat before: the median
% preceding RR (samples) before the R peak, plus the dominant beat's T end relative to its R peak (t_end_rel,
% samples). A half sample (even count of RRs) is rounded half away from zero (MATLAB round).
q = round(center - median(prev_rr) + t_end_rel);
end

function [pts, moved] = clamp_onset(pts, s_end, lim)
% Move a QRS onset lying at most lim samples before s_end (a pace spike's last sample) to s_end; a P wave ending
% after the new onset is left out. moved: true when moved.
moved = false;
q = delineate_12lead_get(pts, 'qrs_onset');
% Only an onset before the spike end, at most lim samples before it, and a spike that does not reach the QRS end.
if isempty(q) || ~(q < s_end && s_end <= q + lim)
    return
end
off = delineate_12lead_get(pts, 'qrs_offset');
if ~isempty(off) && s_end >= off
    return
end
pts.qrs_onset = s_end;
po = delineate_12lead_get(pts, 'p_offset');
if ~isempty(po) && po > s_end
    pts = remove_fields(pts, {'p_onset', 'p_peak', 'p_offset'});
end
moved = true;
end

function s_end = paced_avg_spike(ends, r_peaks, pos, center, lim, fs, extra_ms)
% Position of the pace spike on an average-beat axis, or [].
%
% For each averaged beat, the last spike end within 2 x lim (samples) + extra_ms (ms) before its R peak, relative
% to the beat's alignment sample; the position is center plus the median of these offsets when spikes precede at
% least half the beats. Half is the majority rule: a paced rhythm, not an occasional spike, and the breakdown
% point of the median taken over these beats. A half sample (even count) is rounded half away from zero (MATLAB
% round).
rel = [];
for i = 1 : numel(r_peaks)
    a = ends(ends <= r_peaks(i) & ends >= r_peaks(i) - 2 * lim - extra_ms / 1000.0 * fs);
    if ~isempty(a)
        rel(end + 1) = a(end) - pos(i); %#ok<AGROW>
    end
end
% Spikes must precede at least half of the averaged beats (majority rule).
if isempty(r_peaks) || numel(rel) < 0.5 * numel(r_peaks)
    s_end = [];
    return
end
s_end = round(center + median(rel));
end

function out = paced_onsets(out, ends, pos, center, p, fs)
% Move QRS onsets that lie before a removed pace spike to the spike's last sample: each beat's onset (spike
% between the onset and the R peak, at most paced_onset_max_ms after the onset) and the average beat's global,
% own and lead onsets (spike position from paced_avg_spike). out.paced_onsets: struct beats (count moved),
% avg_spike_ms (spike position in ms from the R peak, or NaN).
lim = p.paced_onset_max_ms * fs / 1000.0;
moved = 0;
for i = 1 : numel(out.beats)
    q = delineate_12lead_get(out.beats(i).points, 'qrs_onset');
    if isempty(q)
        continue
    end
    % The last spike end after the onset, before the R peak and within lim of the onset.
    cand = ends(ends > q & ends <= min(out.beats(i).r_peak, q + lim));
    if ~isempty(cand)
        [out.beats(i).points, m] = clamp_onset(out.beats(i).points, cand(end), lim);
        moved = moved + m;
    end
end
used = out.avg_beats_used;
s_end = paced_avg_spike(ends, [out.beats(used).r_peak], pos(used), center, lim, fs, p.paced_spike_extra_ms);
avg_ms = NaN;
if ~isempty(s_end)
    names = {'global_points', 'global_multilead', 'global_extremes'};
    if ~isempty(out.own_points), names{end + 1} = 'own_points'; end
    for i = 1 : numel(names)
        [out.(names{i}), m] = clamp_onset(out.(names{i}), s_end, lim);
        if m, avg_ms = 1000.0 * (s_end - center) / fs; end
    end
    for i = 1 : numel(out.avg_points)
        [out.avg_points{i}, m] = clamp_onset(out.avg_points{i}, s_end, lim);
        if m, avg_ms = 1000.0 * (s_end - center) / fs; end
    end
end
out.paced_onsets = struct('beats', moved, 'avg_spike_ms', avg_ms);
end

function pts = clear_p(pts)
% The P wave of a point struct made absent ([]).
pts.p_onset = []; pts.p_peak = []; pts.p_offset = [];
end

function s = remove_fields(s, names)
% s without the fields names that it has (the points left out: not delineated).
s = rmfield(s, names(isfield(s, names)));
end

function s = py_repr(v)
% A value as Python's repr writes it in the error messages.
if isempty(v)
    s = 'None';
elseif ischar(v) || isstring(v)
    s = ['''' char(v) ''''];
elseif islogical(v) && isscalar(v)
    if v, s = 'True'; else, s = 'False'; end
else
    s = num2str(v);
end
end
