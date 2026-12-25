function tests = test_ecg_delineate_avg_beat
% ecg_delineate_avg_beat and ecg_beat_points_template (ecg-diagnosis delineation ports)
tests = functiontests(localfunctions);
end

function [avg, r, tru] = synth_beat(fs, p_amp, t_amp)
% three-lead Gaussian-sum average beat (uV), R peak at 0.35 s
n = round(1.0 * fs); t = (0 : n - 1) / fs; r0 = 0.35;
% centre (s), width (s), amplitude (uV) of P, Q, R, S, T; per-lead gains
w = [-0.17 0.022 120; -0.025 0.008 -120; 0 0.010 1100; 0.025 0.008 -250; 0.28 0.040 300];
g = [1 1 1 1 1; 0.7 0.5 0.8 0.6 0.8; 0.5 1.2 -0.6 1.0 -0.6];
g(:, 1) = g(:, 1) * p_amp; g(:, 5) = g(:, 5) .* t_amp(:);
avg = zeros(3, n);
for l = 1 : 3
    for k = 1 : 5
        avg(l, :) = avg(l, :) + g(l, k) * w(k, 3) * exp(-0.5 * ((t - r0 - w(k, 1)) / w(k, 2)) .^ 2);
    end
end
r = round(r0 * fs) + 1;
tru = struct('p_peak', r + round(w(1, 1) * fs), 't_peak', r + round(w(5, 1) * fs));
end

function test_avg_beat_points_of_a_synthetic_beat(tc)
fs = 500;
[avg, r, tru] = synth_beat(fs, 1, [1 1 1]);
out = ecg_delineate_avg_beat(avg, fs, r, rr_ms=900);
g = out.global_points;
tc.verifyTrue(all(isfield(g, {'p_onset', 'p_peak', 'p_offset', 'qrs_onset', 'qrs_offset', 't_onset', 't_peak', 't_offset'})));
tc.verifyLessThan(abs(g.p_peak - tru.p_peak), 3);
tc.verifyLessThan(abs(g.t_peak - tru.t_peak), 5);
tc.verifyTrue(g.p_onset < g.p_peak && g.p_peak < g.p_offset && g.p_offset <= g.qrs_onset);
tc.verifyTrue(g.qrs_onset < r && r < g.qrs_offset && g.qrs_offset <= g.t_onset && g.t_peak < g.t_offset);
% the QRS (Q to S, about +/- 3 widths) lasts about 80 ms
tc.verifyGreaterThan(g.qrs_offset - g.qrs_onset, 0.05 * fs);
tc.verifyLessThan(g.qrs_offset - g.qrs_onset, 0.12 * fs);
tc.verifySize(out.leads, [1 3]);
tc.verifySize(out.curves.sv, [1 size(avg, 2)]);
tc.verifyEqual(out.global_extremes.qrs_onset, min(cellfun(@(s) s.qrs_onset, out.leads)));
for l = 1 : 3
    pt = out.leads{l};
    tc.verifyTrue(pt.qrs_onset >= g.qrs_onset && pt.qrs_offset <= g.qrs_offset);
end
% the values of the Python reference (0-based + 1) on the same beat
tc.verifyEqual([g.qrs_onset, g.qrs_offset, g.t_onset, g.t_peak, g.t_offset, g.p_onset, g.p_peak, g.p_offset], ...
    [152, 200, 270, 316, 365, 64, 91, 114]);
end

function test_avg_beat_fixed_outer_fields(tc)
% item 22: the outer field set and the global_extremes fields are fixed (NaN when no lead has the point)
fs = 500;
avg = synth_beat(fs, 0, [1 1 1]);
[~, r] = synth_beat(fs, 0, [1 1 1]);
out = ecg_delineate_avg_beat(avg, fs, r, rr_ms=900);
tc.verifyEqual(sort(fieldnames(out)), sort({'global_points'; 'global_extremes'; 'leads'; 'curves'}));
tc.verifyEqual(sort(fieldnames(out.global_extremes)), sort({'qrs_onset'; 'qrs_offset'; 'p_onset'; 'p_offset'; 't_offset'}));
tc.verifyTrue(isnan(out.global_extremes.p_onset) && isnan(out.global_extremes.p_offset));
tc.verifyEqual(sort(fieldnames(out.curves)), sort({'sv'; 't_rms'; 'p_rms'; 't_search_end'}));
end

function test_avg_beat_non_integer_fs_and_orientation(tc)
fs = 360.5;
[avg, r] = synth_beat(fs, 1, [1 1 1]);
out = ecg_delineate_avg_beat(avg, fs, r, rr_ms=850);
tc.verifyTrue(isfield(out.global_points, 't_offset') && ~isempty(out.global_points.t_offset));
% a single lead in either orientation gives the same points and row curves
o1 = ecg_delineate_avg_beat(avg(1, :), fs, r, rr_ms=850);
o2 = ecg_delineate_avg_beat(avg(1, :).', fs, r, rr_ms=850);
tc.verifyEqual(o2, o1);
tc.verifySize(o2.curves.t_rms, [1 size(avg, 2)]);
tc.verifySize(o2.leads, [1 1]);
end

function test_avg_beat_absent_waves(tc)
% RQ-943: an absent wave keeps its fields, with the value []
fs = 500;
% no P wave: all P points [] (absent); a flat T wave in lead 3: its T and U points []
[avg, r] = synth_beat(fs, 0, [1 1 0]);
out = ecg_delineate_avg_beat(avg, fs, r, rr_ms=900);
g = out.global_points;
tc.verifyTrue(all(isfield(g, {'p_onset', 'p_peak', 'p_offset'})));
tc.verifyTrue(isempty(g.p_onset) && isempty(g.p_peak) && isempty(g.p_offset));
tc.verifyTrue(all(cellfun(@(s) isfield(s, 'p_peak') && isempty(s.p_peak), out.leads)));
l3 = out.leads{3};
tc.verifyTrue(all(isfield(l3, {'t_onset', 't_peak', 't_offset', 'u_onset', 'u_peak', 'u_offset'})));
tc.verifyTrue(isempty(l3.t_peak) && isempty(l3.t_offset) && isempty(l3.u_peak));
tc.verifyEqual(out.leads{1}.t_peak, 316);
tc.verifyTrue(isnan(out.global_extremes.p_onset));
tc.verifyEqual(out.global_extremes.t_offset, 365);
end

function test_avg_beat_not_delineated_waves(tc)
% RQ-943: a wave that is not delineated has its fields left out (here: no room for the U search before the next
% P wave at a short RR)
fs = 500;
[avg, r] = synth_beat(fs, 1, [1 1 1]);
out = ecg_delineate_avg_beat(avg, fs, r, rr_ms=600);
for l = 1 : 3
    tc.verifyFalse(any(isfield(out.leads{l}, {'u_onset', 'u_peak', 'u_offset'})));
    tc.verifyTrue(isfield(out.leads{l}, 't_offset') && ~isempty(out.leads{l}.t_offset));
end
end

function test_avg_beat_sample_index_1_is_set(tc)
% item 18: an envelope-polynomial P centre at sample 1 (0-based 0) is used, not replaced by the P peak. A large
% decaying tail at the beat start puts the polynomial's maximum there; the half-Gaussians centred at sample 1 then
% find no P wave (as the Python reference does), while the detected P peak finds one.
fs = 500;
[avg, r] = synth_beat(fs, 1, [1 1 1]);
avg = avg + 150 * exp(-(0 : size(avg, 2) - 1) / fs / 0.04) .* [1; 0.8; 0.6];
prm = struct('p_bound_rule', 'half_gaussian', 'hg_p_half_ms', 400, 'p_hump_frac', 0.2, 'p_search_ms', 400);
det = ecg_delineate_avg_beat(avg, fs, r, prm, rr_ms=900);
prm.hg_peak_rule = 'envelope_poly';
env = ecg_delineate_avg_beat(avg, fs, r, prm, rr_ms=900);
tc.verifyEqual([det.global_points.p_onset, det.global_points.p_peak, det.global_points.p_offset], [69, 91, 119]);
tc.verifyTrue(isfield(env.global_points, 'p_peak') && isempty(env.global_points.p_peak));
end

function test_avg_beat_t_off_lead_k_after_aha4(tc)
% item 19: the k-th latest lead T end is compared with the current global T end (after the aha4 rule), so with
% k = 1 the global T end is the latest T end of the leads whose T wave is not low
fs = 500;
[avg, r] = synth_beat(fs, 1, [1 0.3 1]);
out = ecg_delineate_avg_beat(avg, fs, r, struct('t_off_lead_k', 1, 't_lead_low_frac', []), rr_ms=900);
ends = cellfun(@(s) s.t_offset, out.leads);
tc.verifyEqual(out.global_points.t_offset, max(ends));
base = ecg_delineate_avg_beat(avg, fs, r, rr_ms=900);
tc.verifyGreaterThanOrEqual(out.global_points.t_offset, base.global_points.t_offset);
end

function test_avg_beat_parameters(tc)
fs = 500;
[avg, r] = synth_beat(fs, 1, [1 1 1]);
base = ecg_delineate_avg_beat(avg, fs, r, rr_ms=900);
alt = ecg_delineate_avg_beat(avg, fs, r, struct('t_end_rule', 'zhang', 'curve_stat', 'std'), rr_ms=900, sv_leads=[1 2 3]);
tc.verifyLessThan(abs(alt.global_points.t_peak - base.global_points.t_peak), 5);
tc.verifyError(@() ecg_delineate_avg_beat(avg, fs, r, struct('curve_stat', 'max'), rr_ms=900), ...
    'ecg_delineate_avg_beat:curve_stat');
tc.verifyError(@() ecg_delineate_avg_beat(avg(1, :), fs, r, struct('curve_stat', 'std'), rr_ms=900), ...
    'ecg_delineate_avg_beat:curve_leads');
tc.verifyError(@() ecg_delineate_avg_beat(avg, fs, r, struct('t_lead_edge_rule', 'edge'), rr_ms=900), ...
    'ecg_delineate_avg_beat:t_lead_edge_rule');
tc.verifyError(@() ecg_delineate_avg_beat(avg, fs, r, struct('p_onset_edge_rule', 'edge', 'p_search_ms', 150), ...
    rr_ms=900), 'ecg_delineate_avg_beat:p_onset_edge_rule');
end

function test_avg_beat_rq949_defaults(tc)
% ecg-diagnosis RQ-949: qrs_peak_search_ms (60 ms) and next_qrs_skip_ms (100 ms) in the defaults (formerly inline);
% the defaults give the same result. With a premature QRS in lead 1 440 ms after the R peak, the T search ends
% before it and the points are those of the beat alone; a next-QRS search that starts past it (next_qrs_skip_ms
% 600) lets the T search run into it, and no T wave is delineated. A search for the QRS velocity peak within one
% sample of the R peak still finds the QRS
NEXT_QRS_S = 0.44;            % s after the R peak
fs = 500;
[avg, r] = synth_beat(fs, 1, [1 1 1]);
base = ecg_delineate_avg_beat(avg, fs, r, rr_ms=900);
same = ecg_delineate_avg_beat(avg, fs, r, struct('qrs_peak_search_ms', 60, 'next_qrs_skip_ms', 100), rr_ms=900);
tc.verifyEqual(same, base);
t = (0 : size(avg, 2) - 1) / fs;
tn = (r - 1) / fs + NEXT_QRS_S;
nxt = avg;
for l = 1 : 3
    nxt(l, :) = nxt(l, :) + (l == 1) * 1100 * exp(-0.5 * ((t - tn) / 0.010) .^ 2) ...
        - (l == 1) * 250 * exp(-0.5 * ((t - tn - 0.025) / 0.008) .^ 2);
end
n100 = ecg_delineate_avg_beat(nxt, fs, r, rr_ms=900);
n600 = ecg_delineate_avg_beat(nxt, fs, r, struct('next_qrs_skip_ms', 600), rr_ms=900);
tc.verifyEqual(n100.global_points, base.global_points);
tc.verifyFalse(any(isfield(n600.global_points, {'t_onset', 't_peak', 't_offset'})));
tc.verifyEqual(n600.global_points.qrs_offset, base.global_points.qrs_offset);
narrow = ecg_delineate_avg_beat(avg, fs, r, struct('qrs_peak_search_ms', 2), rr_ms=900);
tc.verifyTrue(narrow.global_points.qrs_onset < r && r < narrow.global_points.qrs_offset);
end

function test_template_points_follow_shifted_beats(tc)
fs = 500;
[tpl, c] = synth_beat(fs, 1, [1 1 1]);
tp = struct('p_onset', 70, 'p_peak', 91, 'p_offset', 110, 'qrs_onset', 158, 'qrs_offset', 194, ...
    't_onset', 230, 't_peak', 316, 't_offset', 370);
% a record of three copies of the template, the T wave of the second one 20 ms late
x = [tpl, tpl, tpl];
L = size(tpl, 2);
late = tpl; tw = 250 : L; late(:, tw) = [late(:, tw(1)) * ones(1, 10), late(:, tw(1 : end - 10))];
x(:, L + 1 : 2 * L) = late;
pos = [c, c + L, c + 2 * L];
[pts, cc] = ecg_beat_points_template(x, fs, pos, tpl, c, tp);
tc.verifySize(pts, [1 3]); tc.verifySize(cc, [1 3]);
tc.verifyEqual(pts{1}.qrs_onset, tp.qrs_onset);
tc.verifyEqual(pts{3}.t_peak, tp.t_peak + 2 * L);
tc.verifyEqual(cc{1}.qrs, 1, 'AbsTol', 1e-12);
tc.verifyEqual(pts{2}.t_peak, tp.t_peak + L + 10);
tc.verifyEqual(pts{2}.p_peak, tp.p_peak + L);
end

function test_template_absent_unmatched_and_edges(tc)
fs = 500;
[tpl, c] = synth_beat(fs, 1, [1 1 1]);
% RQ-943: a wave absent from the template ([]) is absent ([]) in every beat; NaN is read as absent too
tp = struct('p_onset', [], 'p_peak', [], 'p_offset', [], 'qrs_onset', 158, 'qrs_offset', 194);
rng(3); x = [tpl, 200 * randn(3, 600)];
% beat 2 on noise (no match), beat 3 too close to the record end (no lag fits)
[pts, cc] = ecg_beat_points_template(x, fs, [c; size(tpl, 2) + 300; size(x, 2) - 2], tpl, c, tp, lag_ms=struct('qrs', 4), margin_ms=10, min_corr=0.9);
tc.verifyTrue(isfield(pts{1}, 'p_peak') && isempty(pts{1}.p_peak) && isempty(pts{2}.p_onset));
tc.verifyFalse(isfield(cc{1}, 'p'));
tc.verifyEqual(pts{1}.qrs_offset, 194);
tc.verifyFalse(isfield(pts{2}, 'qrs_onset'));
tc.verifyLessThan(cc{2}.qrs, 0.9);
tc.verifyEqual(cc{3}.qrs, -Inf);
tc.verifyFalse(isfield(pts{3}, 'qrs_onset'));
tpn = struct('p_onset', NaN, 'p_peak', NaN, 'p_offset', NaN, 'qrs_onset', 158, 'qrs_offset', 194);
pn = ecg_beat_points_template(x, fs, c, tpl, c, tpn);
tc.verifyTrue(isempty(pn{1}.p_peak) && pn{1}.qrs_onset == 158);
end

function test_template_no_lag_fits_is_not_matched(tc)
% item 20: a wave for which no lag fits in the record is not matched, whatever min_corr (even -Inf)
fs = 500;
rng(0); x = randn(1, 200);
% template of 100 samples aligned at sample 51, the beat at sample 46: the QRS segment starts before the record
[pts, cc] = ecg_beat_points_template(x, fs, 46, x(:, 1 : 100), 51, struct('qrs_onset', 11, 'qrs_offset', 21), ...
    lag_ms=struct('qrs', 2), min_corr=-Inf);
tc.verifyFalse(isfield(pts{1}, 'qrs_onset') || isfield(pts{1}, 'qrs_offset'));
tc.verifyEqual(cc{1}.qrs, -Inf);
end
