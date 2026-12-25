function [activity, cycle_ms, ev, mr] = atrial12_classify(v, a, merged, p, pacing)
% atrial12_classify - The type of atrial activity of atrial_activity_12lead (stage 4), its atrial cycle and the evidence behind it.
%
%   The types are tested in the order flutter (spectrum or rate, cycle
%   self-similarity, 2:1 half-cycle test), discrete P waves, fibrillation,
%   none; the first that holds is returned (MATLAB port of
%   atrial_activity_12lead._classify). cycle_ms is the atrial cycle of flutter (the PP
%   median or 1 / dominant frequency, or the half RR) and fibrillation (1 /
%   dominant frequency), NaN otherwise. The type is [] when the RR statistics
%   are undefined (fewer than two RR intervals) and no other type holds.
%   A missing (NaN) or zero organisation index or relative power of the
%   spectrum counts as 0 in the flutter tests only; ev.oi and ev.rel_power
%   keep the spectrum's values (NaN when missing). The marched rhythm is
%   evidence of discrete P waves when its cycle is at most
%   (1 + pp_constant_tol_pct/100) times the p.march_rr_stat ('median' or
%   'mean') of the RR intervals (at least as fast as the ventricles; looser
%   than the strictly-faster test of atrial12_select_p).
%
% Syntax:
%   [activity, cycle_ms, ev, march] = atrial12_classify(v, a, merged, p, pacing)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   a: The working analysis (atrial12_analysis)
%   merged: n x 3 [onset, corr, from_beat] candidate events (atrial12_merge_p)
%   p: The parameters of atrial_activity_12lead
%   pacing: The output of pacing_analysis_12lead, or []
%
% Outputs:
%   activity: 'flutter', 'discrete_p', 'fibrillation', 'none' or []
%   cycle_ms: The atrial cycle (ms), NaN when none
%   ev: Struct of the evidence (a missing number NaN, a missing flag [])
%   march: The output of atrial_rhythm_march on the candidate onsets, or []
%       (disabled or fewer than three events)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The march needs min_atrial_events events (a parameter; was a module constant)
%   2026: march_rr_stat ('median' default, or 'mean') is the RR statistic of both tests of a marched atrial rhythm
%         faster than the ventricles (the selection used the mean RR); evidence oi and rel_power hold the spectrum's
%         values (NaN when missing; the 0 that replaces a missing value stays inside the flutter test) (OSET review)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

k0 = atrial12_constants();
c = detections_12lead_constants();
fs = v.fs;
% Time domain: the P wave of the average beat is time-locked to the QRS (a P onset on the average beat and enough
% P-wave synchrony), and the rate and regularity of the candidate events.
spec = a.spectrum;
p_sync = v.p_sync;
locked = ~isnan(detections_12lead_number(v.detection_points, 'p_onset')) && (isnan(p_sync) || p_sync >= p.p_sync_min);
onsets = merged(:, 1).';
if numel(onsets) > 1
    pp = rr_interval_series(onsets, fs, 'kind', 'events');
else
    pp = zeros(1, 0);
end
if ~isempty(pp)
    pp_med = median(pp);
else
    pp_med = NaN;
end
pp_const = numel(pp) >= 2 && (max(pp) - min(pp)) <= p.pp_constant_tol_pct / 100.0 * mean(pp);
repeating = is_repeating(pp, p);
lo = p.flutter_rate_bpm(1);
hi = p.flutter_rate_bpm(2);
if ~isnan(pp_med) && pp_med ~= 0
    rate = k0.s_per_min * c.ms_per_s / pp_med;
else
    rate = NaN;
end
% Frequency domain: an organised residual whose dominant frequency lies in the flutter band and that carries enough
% of the ECG band power.
df = spec.df_hz;
% a missing or zero organisation index or relative power counts as 0 in the flutter tests only; the evidence keeps
% the spectrum's values (NaN when missing)
oi = spec.oi;
if isnan(oi) || oi == 0                          % no spectrum: organisation index 0
    oi = 0.0;
end
relp = spec.rel_power;
if isnan(relp) || relp == 0
    relp = 0.0;
end
spec_flutter = ~isnan(df) && lo / k0.s_per_min <= df && df <= hi / k0.s_per_min && oi >= p.flutter_oi_min ...
    && relp >= p.flutter_rel_power_min;
peak_flutter = ~isnan(rate) && lo <= rate && rate <= hi && pp_const && numel(onsets) >= p.peak_flutter_min_waves;
% One P morphology: most events match the average beat's P template (or, without one, the self template).
corr = merged(:, 2).';
if ~isempty(a.tpl)
    th = p.p_consistent_corr;
    sh = p.p_consistent_share;
else
    th = p.p_self_consistent_corr;
    sh = p.p_self_consistent_share;
end
consistent = numel(corr) >= p.discrete_min_p && all(isfinite(corr)) && mean(corr >= th) >= sh;
mr = march_p(v, merged, p);
% The marched rhythm is evidence of discrete atrial activity only at least as fast as the ventricles (AV block),
% within the constant-rate tolerance (looser than the selection's strictly faster test); RR statistic march_rr_stat.
rr_all = rr_interval_series(double([v.beats.r_peak]), fs);
marched = ~isempty(mr) && mr.accepted && ~isempty(rr_all) ...
    && mr.cycle_ms <= (1.0 + p.pp_constant_tol_pct / 100.0) * rr_stat(rr_all, p.march_rr_stat);
if marched && ~consistent
    % One morphology among the P waves on the marched rhythm (the off-rhythm events may be T residue), at the
    % correlation that keeps a candidate on it: a P wave on the T wave of a dissociated beat (complete AV block)
    % is distorted, and the constant atrial rate is itself the evidence.
    ch = corr(logical(mr.on_grid));
    if p.marched_consistent_rhythm_corr
        th_m = min(th, p.select_rhythm_corr_min);
    else
        th_m = th;
    end
    consistent = numel(ch) >= p.discrete_min_p && all(isfinite(ch)) && mean(ch >= th_m) >= sh;
end
% Ventricular irregularity, for fibrillation.
[rr_rng, nrmssd, patterned] = rr_stats(v, p, pacing);
ev = struct('locked', locked, 'p_sync', p_sync, 'pp_constant', pp_const, 'repeating', repeating, ...
    'atrial_rate_bpm', rate, 'spec_flutter', spec_flutter, 'peak_flutter', peak_flutter, 'consistent', consistent, ...
    'rr_range_ms', rr_rng, 'rr_nrmssd', nrmssd, 'rr_patterned', patterned, 'df_hz', df, 'oi', spec.oi, ...
    'rel_power', spec.rel_power, 'marched', marched, 'march_cycle_ms', NaN, 'half_cycle_corr', NaN, ...
    'cycle_self_corr', NaN, 'flutter_cycle', false, 'flutter_2_to_1', false, 'coupled_share', NaN, ...
    'locked_overridden', false);
if marched
    ev.march_cycle_ms = mr.cycle_ms;
end
[hc, hc_ms] = half_cycle_flutter(v, a, p);
ev.half_cycle_corr = hc;
cc = cycle_self_corr(v, a, p);
ev.cycle_self_corr = cc;
% Flutter from the spectrum or the rate of the events; with a time-locked P wave the spectrum needs a higher OI
% (sinus P trains, whose harmonics also concentrate) or an event rate in the band.
if (spec_flutter && (~locked || oi >= p.flutter_oi_locked_min || (~isnan(rate) && rate >= lo))) ...
        || (peak_flutter && ~locked)
    if peak_flutter
        cycle_ms = pp_med;
    else
        cycle_ms = c.ms_per_s / df;
    end
    activity = 'flutter';
    return
end
% Flutter with block (cycle self-similarity) and 2:1 flutter (half-cycle test), not when the organised residual
% runs at the ventricular rate itself (1:1 atrial activity, e.g. retrograde P waves of a re-entrant
% tachycardia): 2:1 flutter puts the atrial rate at twice the ventricular rate.
r_ = double([v.beats.r_peak]);
if numel(r_) > 1
    hr = k0.s_per_min * fs / median(diff(r_));
else
    hr = NaN;
end
one_to_one = ~isnan(df) && ~isnan(hr) && abs(df * k0.s_per_min - hr) <= p.pp_constant_tol_pct / 100.0 * hr ...
    && oi >= p.flutter_oi_min;
if ~isnan(cc) && ~isempty(p.flutter_cycle_corr_min) && cc >= p.flutter_cycle_corr_min && ~one_to_one
    ev.flutter_cycle = true;
    activity = 'flutter';
    cycle_ms = c.ms_per_s / df;
    return
end
if ~isnan(hc) && hc >= p.flutter_half_corr_min && ~one_to_one
    ev.flutter_2_to_1 = true;
    activity = 'flutter';
    cycle_ms = hc_ms;
    return
end
% AF-irregular RR intervals: a wide range, large successive differences and no repeating pattern.
irregular = ~isnan(rr_rng) && rr_rng > p.rr_irregular_tol_ms && nrmssd >= p.af_nrmssd_min && ~patterned;
% With AF-irregular RR intervals a time-locked P wave counts only when most dominant beats have one at a fixed PR
% (an average beat can keep a P-like wave from a fraction of the beats).
coupled = coupled_share(v, merged, p);
ev.coupled_share = coupled;
if irregular && locked && coupled < p.af_coupled_share_max
    locked = false;
    ev.locked_overridden = true;
end
% Discrete P waves: time-locked, or enough P waves of one morphology at a constant, repeating or marched rate
% below the flutter band.
enough = numel(onsets) >= max(p.discrete_min_p, p.discrete_min_p_share * numel(v.beats));
if locked || (enough && consistent && (pp_const || repeating || marched) && (isnan(rate) || rate < lo))
    activity = 'discrete_p';
    cycle_ms = NaN;
    return
end
% No distinct P waves: fibrillation with irregular RR intervals, else no atrial activity ([] when the RR
% irregularity cannot be judged).
if irregular || ~p.fib_requires_irregular_rr
    activity = 'fibrillation';
    if ~isnan(df) && df ~= 0
        cycle_ms = c.ms_per_s / df;
    else
        cycle_ms = NaN;
    end
    return
end
cycle_ms = NaN;
if isnan(rr_rng)
    activity = [];
    return
end
activity = 'none';
end

function r = rr_stat(rr, stat)
% rr_stat - The RR statistic stat ('median' or 'mean') of the RR intervals rr (ms), the ventricular cycle the
% marched atrial cycle is compared with.
if strcmp(stat, 'mean')
    r = mean(rr);
else
    r = median(rr);
end
end

function tf = is_repeating(pp, p)
% is_repeating - Repeating P waves at one rate, robust to a missed P wave (hidden in a QRS) and a spurious one: at least
% repeat_share of the PP intervals (ms) lie within repeat_tol_pct of the cycle (the median of the PP intervals below
% repeat_base_ratio times their median, so that the doubled intervals of missed P waves do not bias it) or of twice
% it (a missed P wave). False with fewer than discrete_min_p intervals or fewer than two below the base limit.
tf = false;
if numel(pp) < p.discrete_min_p
    return
end
med = median(pp);
base = pp(pp < p.repeat_base_ratio * med);
if numel(base) < 2
    return
end
cy = median(base);
tol = p.repeat_tol_pct / 100.0;
hit = (abs(pp - cy) <= tol * cy) | (abs(pp - 2 * cy) <= tol * 2 * cy);
tf = mean(hit) >= p.repeat_share;
end

function share = coupled_share(v, merged, p)
% coupled_share - Share of the dominant beats whose latest atrial event before the QRS onset (after the previous QRS onset) lies at
% a PR within af_coupled_tol_ms of the median of those PR intervals (a PR above 0 and at most
% af_coupled_pr_max_ms). A conducted P wave keeps a fixed PR; atrial events that fall by chance before an irregular
% QRS (fibrillation) do not. 0 without such a beat.
c = detections_12lead_constants();
on = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats);
po = merged(:, 1).';
pr = zeros(1, 0);
for i = 1 : numel(v.beats)
    if ~v.beats(i).normal || isnan(on(i))
        continue
    end
    if i > 1 && ~isnan(on(i - 1))
        lo = on(i - 1);
    else
        lo = -Inf;
    end
    j = find(po > lo & po < on(i));
    if ~isempty(j)
        val = (on(i) - po(j(end))) * c.ms_per_s / v.fs;
        if 0 < val && val <= p.af_coupled_pr_max_ms
            pr(end + 1) = val; %#ok<AGROW>
        end
    end
end
ndom = sum([v.beats.normal]);
if isempty(pr) || ~ndom
    share = 0.0;
    return
end
med = median(pr);
share = sum(abs(pr - med) <= p.af_coupled_tol_ms) / ndom;
end

function [rng, nrmssd, patterned] = rr_stats(v, p, pacing)
% rr_stats - (RR range ms, normalised RMSSD, patterned) of the RR intervals between dominant beats (all RR intervals between
% unpaced beats when fewer than rr_min_nn, e.g. AF with frequent PVCs, or all RR intervals without a pacing
% result). The normalised RMSSD (RMS of successive RR differences over the mean RR; cf. the RMSSD measure of Dash
% et al. 2009) and the pattern are taken on all RR intervals. (NaN, NaN, []) with fewer than two intervals.
c = detections_12lead_constants();
r = double([v.beats.r_peak]);
nb = numel(r);
all_rr = rr_interval_series(r, v.fs);
nrm = [v.beats.normal];
keep = nrm(2 : end) & nrm(1 : end - 1);
rr = all_rr(keep);
if numel(rr) < p.rr_min_nn
    paced = [];
    if isstruct(pacing) && isfield(pacing, 'examined') && isequal(pacing.examined, true) && isfield(pacing, 'beat_paced')
        paced = pacing.beat_paced;
    end
    if ~isempty(paced) && numel(paced) == nb
        if ~iscell(paced)
            paced = cellstr(string(paced));
        end
        pc = cellfun(@(k) ischar(k) && any(strcmp(k, c.paced_kinds)), paced);
        rr = all_rr(~pc(2 : end) & ~pc(1 : end - 1));
    else
        rr = all_rr;
    end
end
if numel(rr) < 2
    rng = NaN;
    nrmssd = NaN;
    patterned = [];
    return
end
% Successive differences are large in fibrillation; a repeating pattern (bigeminy) is 'regularly irregular'.
d = diff(all_rr);
if ~isempty(d)
    nrmssd = sqrt(mean(d .* d)) / mean(all_rr);
else
    nrmssd = 0.0;
end
rng = max(rr) - min(rr);
patterned = detections_12lead_rr_patterned(all_rr, p.rr_cluster_gap_ms, p.rr_max_clusters, p.rr_pattern_min_rr, ...
    p.rr_pattern_min_share, p.rr_pattern_share);
end

function [corr, half_ms] = half_cycle_flutter(v, a, p)
% half_cycle_flutter - (correlation, half cycle ms) of the 2:1 flutter test, or (NaN, NaN) when it does not apply: fewer than
% flutter_half_min_beats beats, an RR range above rr_irregular_tol_ms, twice the ventricular rate outside
% flutter_rate_bpm, or no finite correlation.
%
% In 2:1 flutter one F wave lies in every ST-T, where the QRS-T cancellation removes it, and the average beat keeps
% a P-like wave. The atrial leads (QRS masked, T waves left in, flutter_half_band_hz) then correlate with themselves
% at half the RR interval (masked_lag_correlation); a sinus rhythm does not, since its P wave appears once per cycle.
k0 = atrial12_constants();
c = detections_12lead_constants();
corr = NaN;
half_ms = NaN;
r = double([v.beats.r_peak]);
if numel(r) < p.flutter_half_min_beats
    return
end
% Only a regular ventricular rhythm whose double rate lies in the flutter band.
rr = diff(r);
if (max(rr) - min(rr)) * c.ms_per_s / v.fs > p.rr_irregular_tol_ms
    return
end
RR = median(rr);
x = 2.0 * k0.s_per_min * v.fs / RR;
if ~(p.flutter_rate_bpm(1) <= x && x <= p.flutter_rate_bpm(2))
    return
end
[cr, lag] = masked_lag_correlation(v.signals(a.rows, :), v.fs, RR / 2.0, 'mask', a.mask, ...
    'band_hz', p.flutter_half_band_hz);
if ~isfinite(cr(1))
    return
end
corr = cr(1);
half_ms = lag(1) * c.ms_per_s / v.fs;
end

function corr = cycle_self_corr(v, a, p)
% cycle_self_corr - Self-similarity of the QRS-T residual at one atrial cycle: the masked multilead correlation at the lag 1 /
% dominant frequency (flutter_half_band_hz), or NaN when the dominant frequency is not in flutter_rate_bpm or the
% correlation is not finite. Flutter waves repeat through the whole cycle whatever the conduction ratio, also when
% the F wave before each QRS is time-locked to it (fixed or variable block); a sinus P wave appears once per cycle,
% so the residual shifted by a fraction of the RR interval puts it over the TP segment.
k0 = atrial12_constants();
corr = NaN;
df = a.spectrum.df_hz;
if isnan(df) || ~(p.flutter_rate_bpm(1) / k0.s_per_min <= df && df <= p.flutter_rate_bpm(2) / k0.s_per_min)
    return
end
cr = masked_lag_correlation(a.residual, v.fs, v.fs / df, 'mask', a.mask, 'band_hz', p.flutter_half_band_hz);
if isfinite(cr(1))
    corr = cr(1);
end
end

function mr = march_p(v, merged, p)
% march_p - atrial_rhythm_march on the onsets of the atrial events ([] when disabled or with too few events): the regular
% atrial rhythm marched out through them, a P wave allowed hidden in a QRS-T (atrial12_hidden_mask; 'The hidden P
% waves can be found by measuring the regularity of the atrial rhythm (the P-P interval)', Emory report). The
% fewest events is min_atrial_events.
mr = [];
if ~p.march || size(merged, 1) < p.min_atrial_events
    return
end
mr = atrial_rhythm_march(merged(:, 1).', v.fs, size(v.signals, 2), 'hidden', atrial12_hidden_mask(v, p), ...
    'pp_range_ms', p.march_pp_range_ms, 'tol_pct', p.pp_constant_tol_pct);
end
