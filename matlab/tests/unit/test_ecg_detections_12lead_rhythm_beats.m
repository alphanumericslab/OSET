function tests = test_ecg_detections_12lead_rhythm_beats
% The 12-lead beat classifier and rhythm analysis (beat_classify_12lead, rhythm_analysis_12lead) on the
% delineation of synthetic 12-lead records (ecg_delineate_12lead, pacing_analysis_12lead, sqi_ecg_12lead,
% atrial_activity_12lead): ventricular bigeminy, 2:1 AV block, complete AV block, bidirectional ventricular runs,
% flutter-like atrial activity, blocked premature atrial beats, no atrial analysis, a lead subset, no beats. The
% expected values are the Python reference's (oset.ecg.beats.beat_classify_12lead,
% oset.ecg.rhythm.rhythm_analysis_12lead on the Python chain of the same records; floats within 1e-10 of the
% largest magnitude, indexes +1).
% Skipped when wavedet (third_party/wavedet, used by the default fusion) is not on the path.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
tc.assumeTrue(exist('atrial_activity_12lead', 'file') == 2, 'atrial_activity_12lead is not on the path');
L = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.L = L;
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
recs = {'bigeminy', 257.3, ev_pattern({'n', 0.7; 'v', 1.3}); ...
    'block21', 500, ev_block21(); ...
    'complete', 257.3, [ev_at(0.4 + (0 : 12) * 0.7, 'p'); ev_at(0.75 + (0 : 6) * 1.35, 'j')]; ...
    'bidir', 257.3, ev_pattern({'n', 1; 'n', 0.55; 'v', 0.45; 'w', 0.45; 'v', 0.45; 'w', 0.45; 'v', 1.6; 'n', 1}); ...
    'af', 257.3, ev_at([0.4, 1.3686808580648022, 2.099911012112701, 3.0868450502519384, 3.5813048633945197, ...
        4.365350570991786, 5.022418192399286, 5.91346385624148, 6.459454155120695, 7.388853555923906, ...
        8.13802132634383, 9.084239620187624], 'j'); ...
    'blocked_pac', 257.3, ev_pattern({'n', 1; 'n', 1; 'n', 0.45; 'p', 1.15; 'n', 1})};
for k = 1 : size(recs, 1)
    fs = recs{k, 2};
    x = synth(fs, recs{k, 3});
    if strcmp(recs{k, 1}, 'af')
        t = (0 : size(x, 2) - 1) / fs;
        x = x + (40 * sin(2 * pi * 6.3 * t + 0.8 * sin(2 * pi * 0.7 * t))) .* gains(1);
    end
    r = struct('x', x, 'fs', fs, 'd', ecg_delineate_12lead(x, fs, L));
    r.pacing = pacing_analysis_12lead(x, fs, r.d, L);
    r.quality = sqi_ecg_12lead(x, fs, r.d, L, pacing=r.pacing);
    r.atrial = atrial_activity_12lead(r.d, fs, pacing=r.pacing);
    r.beats = beat_classify_12lead(x, fs, r.d, L, atrial=r.atrial, pacing=r.pacing, quality=r.quality);
    r.rhythm = rhythm_analysis_12lead(r.d, fs, atrial=r.atrial, beats=r.beats);
    tc.TestData.(recs{k, 1}) = r;
end
end

function verifyClose(tc, a, e)
% floats within 1e-10 of the largest magnitude of the expected values (NaN where NaN)
tc.verifyEqual(numel(a), numel(e));
a = reshape(double(a), size(e));
scale = max([reshape(abs(e(isfinite(e))), 1, []), 0]);
tc.verifyTrue(all(abs(a - e) <= 1e-10 * scale | (isnan(a) & isnan(e)), 'all'), ...
    sprintf('max difference %g (scale %g)', max(abs(a - e), [], 'all'), scale));
end

function verifyDetections(tc, r, e)
% the detections listed in e (a cell array of name, value pairs); [] is Python None
for k = 1 : 2 : numel(e)
    a = r.(e{k});
    if isempty(e{k + 1})
        tc.verifyEmpty(a, e{k});
    elseif ischar(e{k + 1})
        tc.verifyEqual(a, e{k + 1}, e{k});
    elseif isnan(e{k + 1})
        tc.verifyTrue(isnan(a), e{k});
    else
        tc.verifyEqual(double(a), double(e{k + 1}), e{k});
    end
end
end

function test_bigeminy(tc)
r = tc.TestData.bigeminy;
b = r.beats;
tc.verifyEqual(b.beat_class, [repmat({'dominant', 'ventricular_premature'}, 1, 5), {'dominant', 'unclassified'}]);
tc.verifyEqual(b.usable, true(1, 12));
tc.verifyEqual(b.qrs_onset, [122, 258, 533, 669, 945, 1081, 1357, 1493, 1768, 1904, 2180, 2316]);
verifyClose(tc, b.qrs_ms, repmat([81.61678973960358, 159.34706568208316], 1, 6));
verifyClose(tc, b.pr_ms, repmat([128.25495530509133, NaN], 1, 6));
verifyClose(tc, b.p_corr, [0.9953006616617162, NaN, 0.9984175968027768, NaN, 0.9990436957463158, NaN, ...
    0.9953224436559528, NaN, 0.997745984048036, NaN, 0.9993077658016644, NaN]);
tc.verifyEqual(b.p_clear, repmat([false, true], 1, 6));
tc.verifyEmpty(b.premature_p_found);
h = r.rhythm;
tc.verifyTrue(h.examined);
verifyDetections(tc, h, {'rhythm', 'ectopic_atrial', 'sinus_origin', false, 'sinus_rhythm', false, ...
    'sinus_P_wave', false, 'av_conduction', 'other', 'AV_dissociation', false, 'AV_conduction_ratio', 'other', ...
    'P_before_dominant', true, 'P_coupled_to_QRS', true, 'blocked_P_in_median', [], 'capture_beats', 0, ...
    'dropped_QRS', false, 'PR_before_drop', 'none', 'PP_shortening_before_pause', false, 'RR_clustered', true, ...
    'RR_irregular', false, 'RR_regular', false, 'paroxysmal_onset_or_termination', false, ...
    'PVC_morphology', 'unifocal', 'V_run_morphology', 'none', 'short_coupled_PVC', false, ...
    'chaotic_deflections', false, 'chaotic_ventricular_activity', false, 'T_wave_alternans', [], ...
    'blocked_APC_count', 0, 'marched_p', false});
verifyClose(tc, [h.p_polarity.areas.I, h.p_polarity.areas.II, h.p_polarity.areas.aVF], ...
    [-2.6709799058468344, -3.2201428128135303, -2.1422734944470165]);
tc.verifyEqual(h.p_polarity.source, 'average beat');
tc.verifyEqual(h.av.p_of_beat, [1, NaN, 2, NaN, 3, NaN, 4, NaN, 5, NaN, 6, NaN]);
tc.verifyEmpty(h.av.blocked_p);
end

function test_block_2_to_1_on_marched_p_waves(tc)
r = tc.TestData.block21;
b = r.beats;
tc.verifyEqual(b.beat_class, repmat({'dominant'}, 1, 8));
tc.verifyEqual(b.qrs_onset, 315 : 600 : 4515);
verifyClose(tc, b.qrs_ms, 80 * ones(1, 8));
verifyClose(tc, b.pr_ms, 174 * ones(1, 8));
tc.verifyEqual(b.p_clear, [false, true(1, 7)]);
h = r.rhythm;
verifyDetections(tc, h, {'rhythm', 'sinus', 'sinus_origin', true, 'av_conduction', 'other', ...
    'AV_conduction_ratio', '2:1', 'blocked_P_in_median', true, 'dropped_QRS', true, 'PR_before_drop', 'constant', ...
    'RR_regular', true, 'T_wave_alternans', false, 'marched_p', true});
tc.verifyEqual(h.av.p_of_beat, 1 : 2 : 15);
tc.verifyEqual(h.av.blocked_p, 2 : 2 : 14);
verifyClose(tc, [h.p_polarity.areas.I, h.p_polarity.areas.II, h.p_polarity.areas.aVF], ...
    [6.829254797320772, 8.068456158071871, 5.415524949778849]);
end

function test_complete_block_residual_polarity(tc)
r = tc.TestData.complete;
b = r.beats;
tc.verifyEqual(b.qrs_onset, [186, 533, 881, 1228, 1575, 1923, 2270]);
verifyClose(tc, b.pr_ms, [516.9063350174893, 462.4951418577536, 415.8569762922658, 365.3322969296541, ...
    314.80761756704237, 264.2829382044306, 213.75825884181887]);
h = r.rhythm;
verifyDetections(tc, h, {'rhythm', 'other', 'sinus_origin', true, 'sinus_rhythm', false, 'sinus_P_wave', [], ...
    'av_conduction', 'complete_block', 'AV_dissociation', true, 'AV_conduction_ratio', '2:1', ...
    'P_coupled_to_QRS', false, 'blocked_P_in_median', false, 'capture_beats', 0, 'dropped_QRS', true, ...
    'PR_before_drop', 'increasing', 'marched_p', true});
% P waves not locked to the QRS: the polarity is read on the mean QRS-T residual over the P waves
tc.verifyEqual(h.p_polarity.source, 'residual');
verifyClose(tc, [h.p_polarity.areas.I, h.p_polarity.areas.II, h.p_polarity.areas.aVF], ...
    [4.757547629102357, 6.416410852952383, 4.215367858657195]);
tc.verifyEqual(h.av.p_of_beat, [NaN, NaN, NaN, 7, 9, 11, 13]);
tc.verifyEqual(h.av.blocked_p, [2, 3, 4, 5, 6, 8, 10, 12]);
end

function test_bidirectional_runs(tc)
r = tc.TestData.bidir;
b = r.beats;
v = {'ventricular_premature'};
tc.verifyEqual(b.beat_class, [{'dominant', 'dominant'}, repmat(v, 1, 5), {'dominant', 'dominant', 'dominant'}, ...
    repmat(v, 1, 5), {'dominant'}]);
tc.verifyEqual(b.qrs_onset, [121, 327, 433, 526, 618, 711, 803, 1140, 1346, 1552, 1657, 1751, 1843, 1936, 2028, 2365]);
h = r.rhythm;
verifyDetections(tc, h, {'rhythm', 'sinus', 'PVC_morphology', 'multifocal', 'V_run_morphology', 'bidirectional', ...
    'paroxysmal_onset_or_termination', true, 'RR_irregular', true, 'chaotic_deflections', [], ...
    'chaotic_ventricular_activity', [], 'short_coupled_PVC', false, 'T_wave_alternans', []});
end

function test_flutter(tc)
h = tc.TestData.af.rhythm;
verifyDetections(tc, h, {'rhythm', 'atrial_flutter', 'sinus_origin', false, 'sinus_P_wave', false, ...
    'av_conduction', [], 'AV_dissociation', [], 'AV_conduction_ratio', 'other', 'P_before_dominant', false, ...
    'blocked_P_in_median', false, 'capture_beats', NaN, 'dropped_QRS', false, 'PR_before_drop', [], ...
    'PP_shortening_before_pause', false, 'RR_irregular', true, 'blocked_APC_count', 0});
tc.verifyEqual(h.av.blocked_p, [4, 11]);
tc.verifyEqual(tc.TestData.af.beats.p_clear, logical([0 0 0 1 0 0 1 0 1 0 1 1]));
end

function test_blocked_premature_atrial_beats(tc)
r = tc.TestData.blocked_pac;
tc.verifyEqual(r.beats.beat_class, repmat({'dominant'}, 1, 11));
verifyDetections(tc, r.rhythm, {'rhythm', 'sinus', 'av_conduction', 'other', 'blocked_P_in_median', [], ...
    'blocked_APC_count', 2});
tc.verifyEqual(r.rhythm.av.blocked_p, [4, 9]);
end

function test_without_atrial_analysis(tc)
r = tc.TestData.bigeminy;
b = beat_classify_12lead(r.x, r.fs, r.d, tc.TestData.L);
% Without P-wave data the post-pause sinus beats of the bigeminy are 'dominant': the long RR interval after a
% premature beat is its compensatory pause, not a late escape (2026-12-22 review item 177; it was 'junctional_escape').
tc.verifyEqual(b.beat_class, [{'dominant'}, repmat({'ventricular_premature', 'dominant'}, 1, 5), {'unclassified'}]);
tc.verifyEqual(b.pr_ms, nan(1, 12));
h = rhythm_analysis_12lead(r.d, r.fs, beats=b);
tc.verifyTrue(h.examined);
verifyDetections(tc, h, {'rhythm', [], 'sinus_origin', [], 'av_conduction', [], 'P_before_dominant', [], ...
    'dropped_QRS', [], 'capture_beats', NaN, 'RR_clustered', true, 'RR_irregular', false, ...
    'PVC_morphology', 'unifocal', 'V_run_morphology', 'none', 'short_coupled_PVC', false, ...
    'chaotic_deflections', false, 'blocked_APC_count', NaN, 'marched_p', false});
tc.verifyEmpty(h.av);
verifyClose(tc, [h.p_polarity.areas.I, h.p_polarity.areas.II, h.p_polarity.areas.aVF], ...
    [-2.6709799058468344, -3.2201428128135303, -2.1422734944470165]);
end

function test_lead_subset_without_names(tc)
% ecg rows in the delineation's order when no lead names are given
r = tc.TestData.bigeminy;
sel = [1, 2, 7, 8];
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
d = ecg_delineate_12lead(r.x(sel, :), r.fs, tc.TestData.L(sel));
b = beat_classify_12lead(r.x(sel, :), r.fs, d);
tc.verifyEqual(b.qrs_onset, [121, 258, 532, 669, 944, 1081, 1356, 1493, 1767, 1904, 2179, 2316]);
tc.verifyEqual(b.usable, true(1, 12));
tc.verifyError(@() beat_classify_12lead(r.x, r.fs, d), 'detections_12lead_raw_rows:input');
end

function test_key_sets_and_not_examined(tc)
r = tc.TestData.bigeminy;
tc.verifyEqual(fieldnames(r.beats)', {'beat_class', 'usable', 'qrs_onset', 'qrs_offset', 'qrs_ms', 'pr_ms', ...
    'p_corr', 'p_clear', 'premature_p_found', 'info'});
keys = {'examined', 'rhythm', 'sinus_origin', 'sinus_rhythm', 'sinus_P_wave', 'av_conduction', ...
    'AV_dissociation', 'AV_conduction_ratio', 'P_before_dominant', 'P_coupled_to_QRS', 'blocked_P_in_median', ...
    'capture_beats', 'dropped_QRS', 'PR_before_drop', 'PP_shortening_before_pause', 'RR_clustered', ...
    'RR_irregular', 'RR_regular', 'paroxysmal_onset_or_termination', 'PVC_morphology', 'V_run_morphology', ...
    'short_coupled_PVC', 'chaotic_deflections', 'chaotic_ventricular_activity', 'T_wave_alternans', ...
    'blocked_APC_count', 'av', 'p_polarity', 'marched_p'};
tc.verifyEqual(fieldnames(r.rhythm)', keys);
% without beat classes, or with classes of another delineation: not examined, every detection [] (counts NaN)
for h = {rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial), ...
        rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=tc.TestData.block21.beats)}
    n = h{1};
    tc.verifyEqual(fieldnames(n)', keys);
    tc.verifyFalse(n.examined);
    tc.verifyEmpty(n.rhythm); tc.verifyEmpty(n.RR_regular); tc.verifyEmpty(n.av);
    tc.verifyTrue(isnan(n.capture_beats) && isnan(n.blocked_APC_count));
    tc.verifyEqual(n.p_polarity.areas, struct('I', NaN, 'II', NaN, 'aVF', NaN));
    tc.verifyEmpty(n.p_polarity.source);
    tc.verifyFalse(n.marched_p);
end
% no beat points (a failed delineation): the empty result with the classifier's fixed details
d = r.d;
d.named_points = struct();
b = beat_classify_12lead(r.x, r.fs, d, tc.TestData.L, atrial=r.atrial);
tc.verifyEmpty(b.beat_class); tc.verifyEmpty(b.usable); tc.verifyEmpty(b.premature_p_found);
tc.verifyClass(b.p_clear, 'logical');
tc.verifyTrue(all(isfield(b.info, {'rr_ratio', 'has_p', 'dominant_qrs_ms'})));
tc.verifyFalse(rhythm_analysis_12lead(d, r.fs, atrial=r.atrial, beats=b).examined);
end

function test_options_and_errors(tc)
r = tc.TestData.bigeminy;
L = tc.TestData.L;
% no premature beat classed junctional here: the second look changes nothing
b = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, pacing=r.pacing, quality=r.quality, ...
    premature_p_search=false);
tc.verifyEqual(b, r.beats);
% a usable beat needs a cluster correlation of at least usable_min_corr
b = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, usable_min_corr=1.1);
tc.verifyEqual(b.usable, false(1, 12));
h = rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, sinus_arrhythmia_rule="both", ...
    sinus_p_positive_leads="aVR");
tc.verifyTrue(h.examined);
tc.verifyError(@() rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, sinus_arrhythmia_rule='any'), ...
    'rhythm_analysis_12lead:sinus_arrhythmia_rule');
tc.verifyError(@() beat_classify_12lead(r.x, r.fs, r.d, L, stroke_counts_as='stroke'), ...
    'detections_12lead_artifact_windows:stroke_counts_as');
end

% ------------------------------------------------------------------------------------------------- records
function G = gains(col)
% per lead: P, QRS (R), S, T gains
G = [1.0, 1.0, 0.2, 1.0; 1.2, 1.3, 0.3, 1.1; 0.3, 0.4, 0.2, 0.2; -1.0, -1.1, -0.1, -0.9; ...
    0.5, 0.4, 0.1, 0.4; 0.8, 0.9, 0.3, 0.7; 0.6, -0.5, 1.5, -0.3; 0.7, 0.3, 2.0, 0.8; ...
    0.8, 0.8, 1.5, 1.0; 0.9, 1.4, 0.8, 1.2; 0.9, 1.5, 0.4, 1.1; 0.8, 1.3, 0.2, 0.9];
G = G(:, col);
end

function x = synth(fs, events)
% 12 leads x samples (uV) of Gaussian waves per event {time_s, kind}: 'n' sinus beat, 'v' / 'w' wide ventricular
% beats of opposite polarity, 'p' a P wave alone, 'j' a QRS-T without P wave (the formula of the Python
% generator of the expected values)
GV = [-0.8, 0.9; 0.6, 1.2; 1.0, 0.8; 0.2, -1.0; -0.9, 0.3; 0.8, 0.6; 1.4, -1.0; 1.2, -0.8; 0.5, 0.9; ...
    -0.6, 1.1; -0.9, 1.0; -1.0, 0.9];
n = floor(10 * fs + 1e-9);
t = (0 : n - 1) / fs;
g = @(c, w) exp(-0.5 * ((t - c) / w) .^ 2);
x = zeros(12, n);
for k = 1 : size(events, 1)
    tb = events{k, 1};
    switch events{k, 2}
        case {'n', 'j'}
            if strcmp(events{k, 2}, 'n')
                x = x + gains(1) * 150 .* g(tb - 0.16, 0.02);
            end
            q = -100 * g(tb - 0.02, 0.007) + 1200 * g(tb, 0.010);
            x = x + (gains(2) .* q + gains(3) .* (-300 * g(tb + 0.022, 0.009)) + gains(4) * 300 .* g(tb + 0.26, 0.05));
        case 'w'
            x = x + (-GV(:, 1) * 1600 .* g(tb, 0.02) + GV(:, 1) * 500 .* g(tb + 0.045, 0.02) + ...
                GV(:, 2) * 350 .* g(tb + 0.3, 0.06));
        case 'v'
            x = x + (GV(:, 1) * 1600 .* g(tb, 0.02) + GV(:, 1) * (-500) .* g(tb + 0.045, 0.02) + ...
                GV(:, 2) * (-350) .* g(tb + 0.3, 0.06));
        case 'p'
            x = x + gains(1) * 150 .* g(tb - 0.16, 0.02);
    end
end
x = x + 3.0 * sin(2 * pi * 7.31 * t + (0 : 11)') + 2.0 * sin(2 * pi * 31.7 * t);
end

function ev = ev_at(times, kind)
ev = [num2cell(times(:)), repmat({kind}, numel(times), 1)];
end

function ev = ev_pattern(seq)
% beats of the kinds of seq in turn, each followed by its RR (times 0.8 s), from 0.5 s to 9.5 s
ev = cell(0, 2);
tb = 0.5;
i = 0;
while tb < 9.5
    k = mod(i, size(seq, 1)) + 1;
    ev(end + 1, :) = {tb, seq{k, 1}}; %#ok<AGROW>
    tb = tb + seq{k, 2} * 0.8;
    i = i + 1;
end
end

function ev = ev_block21()
% P waves every 0.6 s, every other one not conducted (2:1 AV block)
ev = cell(0, 2);
tp = 0.5 + (0 : 14) * 0.6;
for i = 1 : numel(tp)
    if mod(i - 1, 2) == 0, k = 'n'; else, k = 'p'; end
    ev(end + 1, :) = {tp(i) + 0.16, k}; %#ok<AGROW>
end
end

function test_rhythm_slices_clipped_at_start(tc)
% 165: the sample slices of rhythm_analysis_12lead start no earlier than sample 1: a QRS wholly before the record
% has no axis and no amplitude; a P wave across the start of the average beat is measured from sample 1 (the
% Python reference's values)
tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture( ...
    fullfile(fileparts(which('rhythm_analysis_12lead')), 'private')));
x = linspace(-100, 300, 400);
sig = struct('I', x, 'aVF', 2 * x);
v = struct('leads', {{'I', 'aVF'}}, 'signals', [sig.I; sig.aVF], 'fs', 500.0, 'lead', @(name) sig.(name));
before = [-29, -11];                         % 1-based (Python -30, -12)
tc.verifyEmpty(rhythm12_frontal_axis(v, before(1), before(2)));
on = [before(1), repmat(101, 1, 5)];         % 1-based (Python 100, 140)
off = [before(2), repmat(141, 1, 5)];
tc.verifyFalse(rhythm12_twisting(v, 1 : 6, on, off, struct('tdp_min_beats', 5, 'tdp_modulation', 2.0)));
across = struct('p_onset', -4, 'p_offset', 21);   % 1-based (Python -5, 20)
va = v;
va.leads = {'aVF'};
va.avg = x;
va.detection_points = across;
s = x(1 : 21) - x(1);
tc.verifyEqual(rhythm12_p_amplitude_avf(va), [max(s), -min(s)]);
vp = v;
vp.leads = {'I', 'II', 'aVF'};
vp.avg = [x; 2 * x; -x];
vp.detection_points = across;
[pol, how] = rhythm12_p_polarity(vp, [], struct('min_p_events', 3, 'p_residual_window_ms', 100.0));
verifyClose(tc, [pol.I, pol.II, pol.aVF], [0.4210526315789474, 0.8421052631578948, -0.4210526315789474]);
tc.verifyEqual(how, 'average beat');
end

function test_beat_classify_p_search_before_start(tc)
% 165: the local P-wave search of beat_classify_12lead keeps its window inside the record: a window before sample
% 1 finds nothing (NaN)
n = 400;
a = struct('params', struct('local_p_noise_k', 1.0, 'local_p_mask_guard_s', 0.0, 'abs_th_uv', 0.0, ...
    'local_p_onset_frac', 0.5, 'local_p_onset_max_s', 0.1), ...
    'info', struct('envelope', abs(sin(0 : n - 1)), 'noise', 0.0), 'mask', false(1, n));
tc.verifyTrue(isnan(detections_12lead_local_p_search(a, -29, -11, 500.0)));
end

function test_no_independent_lead_present_share_over_present_leads(tc)
% RQ-955 (c): with leads present but none of the independent ones (I, II, V1-V6), the artifact share is taken over
% the present leads, derived ones included. A 30 Hz, 500 uV sine (above the 16 strokes/s of 100 uV of the artifact
% test) on every lead makes no beat usable with only aVR, aVL, aVF present; on the derived leads only, adding lead I
% to the present leads leaves the share over lead I alone, as before (mirrors the Python test)
r = tc.TestData.bigeminy;
L = tc.TestData.L;
t = (0 : size(r.x, 2) - 1)/r.fs;
sine = 500*sin(2*pi*30*t);
derived = ismember(L, {'aVR', 'aVL', 'aVF'});
augmented = struct('present', derived);
nb = numel(r.beats.usable);
kw = {'atrial', r.atrial, 'pacing', r.pacing};
b = beat_classify_12lead(r.x + sine, r.fs, r.d, L, kw{:}, 'quality', augmented);
tc.verifyEqual(b.usable, false(1, nb));
xd = r.x + double(derived(:))*sine;
with_i = struct('present', derived | strcmp(L, 'I'));
b = beat_classify_12lead(xd, r.fs, r.d, L, kw{:}, 'quality', with_i);
b0 = beat_classify_12lead(r.x, r.fs, r.d, L, kw{:}, 'quality', with_i);
tc.verifyEqual(b.usable, b0.usable);
tc.verifyTrue(any(b0.usable));
b = beat_classify_12lead(xd, r.fs, r.d, L, kw{:}, 'quality', augmented);
tc.verifyEqual(b.usable, false(1, nb));
end

function test_no_lead_present_no_beat_usable(tc)
% RQ-953: a quality that marks no lead present makes every beat unusable; without quality every lead counts as
% present (as with a quality that marks them all present)
r = tc.TestData.bigeminy;
L = tc.TestData.L;
q = r.quality;
q.present = false(size(q.present));
b = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, pacing=r.pacing, quality=q);
tc.verifyEqual(b.usable, false(1, numel(r.beats.usable)));
tc.verifyEqual(b.beat_class, r.beats.beat_class);
b0 = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, pacing=r.pacing);
q.present = true(size(q.present));
b1 = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, pacing=r.pacing, quality=q);
tc.verifyEqual(b0.usable, b1.usable);
tc.verifyTrue(any(b0.usable));
end

function test_rhythm_rq949_parameters(tc)
% ecg-diagnosis RQ-949: blocked_min_beats, p_residual_window_ms and min_p_events of rhythm_analysis_12lead (the
% former constants BLOCKED_APC_MIN_BEATS, P_RESIDUAL_WINDOW_S and MIN_P_EVENTS); the defaults give the same result
r = tc.TestData.complete;
h = rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, blocked_min_beats=4, ...
    p_residual_window_ms=100, min_p_events=3);
tc.verifyEqual(h, r.rhythm);
% P waves not locked to the QRS: the net P areas average the residual over p_residual_window_ms from each P onset
h = rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, p_residual_window_ms=60);
tc.verifyEqual(h.p_polarity.source, 'residual');
a0 = [r.rhythm.p_polarity.areas.I, r.rhythm.p_polarity.areas.II, r.rhythm.p_polarity.areas.aVF];
a1 = [h.p_polarity.areas.I, h.p_polarity.areas.II, h.p_polarity.areas.aVF];
tc.verifyTrue(all(isfinite(a1)) && all(abs(a1) < abs(a0)));
% fewer detected P waves than min_p_events: no residual P wave, no polarity
h = rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, min_p_events=numel(r.atrial.p_waves) + 1);
tc.verifyEmpty(h.p_polarity.source);
tc.verifyEqual(h.p_polarity.areas, struct('I', NaN, 'II', NaN, 'aVF', NaN));
% fewer beats than blocked_min_beats: the blocked premature atrial beats are not examined
r = tc.TestData.blocked_pac;
nb = numel(r.beats.beat_class);
h = rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, blocked_min_beats=nb);
tc.verifyEqual(h.blocked_APC_count, 2);
h = rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, blocked_min_beats=nb + 1);
tc.verifyTrue(isnan(h.blocked_APC_count));
tc.verifyError(@() rhythm_analysis_12lead(r.d, r.fs, atrial=r.atrial, beats=r.beats, min_p_events=[3, 4]), ...
    'MATLAB:validation:IncompatibleSize');
end

function test_beat_classify_p_corr_lag_ms(tc)
% ecg-diagnosis RQ-949: p_corr_lag_ms of beat_classify_12lead (the former constant CORR_LAG_MS), the lag range of
% the template correlation of a P wave found by the second look (detections_12lead_corr_at, whose lag dependence
% test_corr_at of test_ecg_detections_12lead_helpers checks); the default gives the same result
r = tc.TestData.bigeminy;
L = tc.TestData.L;
b = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, pacing=r.pacing, quality=r.quality, p_corr_lag_ms=20);
tc.verifyEqual(b, r.beats);
b = beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, pacing=r.pacing, quality=r.quality, p_corr_lag_ms=0);
tc.verifyEqual(b.beat_class, r.beats.beat_class);
tc.verifyError(@() beat_classify_12lead(r.x, r.fs, r.d, L, atrial=r.atrial, p_corr_lag_ms=[10, 20]), ...
    'MATLAB:validation:IncompatibleSize');
end
