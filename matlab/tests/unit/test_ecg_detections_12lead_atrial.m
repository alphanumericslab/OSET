function tests = test_ecg_detections_12lead_atrial
% The 12-lead atrial detector (atrial_activity_12lead) on the delineation of synthetic 12-lead records
% (ecg_delineate_12lead): sinus rhythm, atrial fibrillation, 2:1 atrial flutter, 2:1 AV block, complete AV block,
% no P waves, inverted P waves, a first beat whose P wave is before the record, one beat, a failed delineation. The
% expected values are the Python reference's (oset.ecg.rhythm.atrial_activity_12lead, run on the Python delineation
% of the same records; floats within 1e-10 of the largest magnitude, indexes +1).
% Skipped when wavedet (third_party/wavedet, used by the default fusion) is not on the path.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
L = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.L = L;
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
recs = {'sinus_500', 500, 'sinus'; 'af_500', 500, 'af'; 'flutter_257p3', 257.3, 'flutter'; ...
    'avb21_1000', 1000, 'avb21'; 'chb_500', 500, 'chb'; 'nop_500', 500, 'nop'; 'invp_500', 500, 'invp'; ...
    'early_500', 500, 'early'};
for k = 1 : size(recs, 1)
    x = synth(recs{k, 2}, recs{k, 3}, 10);
    tc.TestData.(recs{k, 1}) = struct('x', x, 'fs', recs{k, 2}, 'd', ecg_delineate_12lead(x, recs{k, 2}, L));
end
end

function verifyClose(tc, a, e)
% floats within 1e-10 of the largest magnitude of the expected values (NaN where NaN)
tc.verifySize(a, size(e));
scale = max([reshape(abs(e(isfinite(e))), 1, []), 0]);
tc.verifyTrue(all(abs(a - e) <= 1e-10 * scale | (isnan(a) & isnan(e)), 'all'), ...
    sprintf('max difference %g (scale %g)', max(abs(a - e), [], 'all'), scale));
end

function test_key_sets(tc)
r = tc.TestData.sinus_500;
a = atrial_activity_12lead(r.d, r.fs);
keys = {'examined', 'p_waves', 'atrial_activity', 'atrial_cycle_ms', 'flutter_waves', ...
    'flutter_fib_indicator_count', 'organized_atrial_activity', 'atrial_activity_irregular', ...
    'consistent_p_morphology', 'p_axis_varies', 'P_waves', 'edge_beat_p_unobserved', 'events', 'candidates', ...
    'beat_p', 'evidence', 'spectrum', 'march', 'selection', 'analysis', 'params'};
tc.verifyEqual(sort(fieldnames(a))', sort(keys));
tc.verifyEqual(fieldnames(a.evidence)', {'locked', 'p_sync', 'pp_constant', 'repeating', 'atrial_rate_bpm', ...
    'spec_flutter', 'peak_flutter', 'consistent', 'rr_range_ms', 'rr_nrmssd', 'rr_patterned', 'df_hz', 'oi', ...
    'rel_power', 'marched', 'march_cycle_ms', 'half_cycle_corr', 'cycle_self_corr', 'flutter_cycle', ...
    'flutter_2_to_1', 'coupled_share', 'locked_overridden'});
tc.verifyEqual(fieldnames(a.analysis)', {'leads', 'rows', 'residual', 'mask', 'peaks', 'info', 'template', ...
    'template_points'});
tc.verifyEqual(fieldnames(a.events)', {'onset', 'corr', 'from_beat'});
tc.verifyEqual(fieldnames(a.beat_p)', {'beat', 'onset', 'peak'});
tc.verifyEqual(fieldnames(a.spectrum)', {'df_hz', 'oi', 'rel_power', 'lead', 'per_lead'});
tc.verifyEqual(numel(fieldnames(a.params)), 69);
tc.verifyEmpty(a.params.select_corr_min);
tc.verifyEmpty(a.params.p_notch_params);
end

function test_sinus(tc)
r = tc.TestData.sinus_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyTrue(a.examined);
tc.verifyEqual(a.atrial_activity, 'discrete_p');
tc.verifyEqual(a.p_waves, [147, 548, 948, 1348, 1748, 2148, 2548, 2948, 3348, 3748, 4148, 4548]);
tc.verifyTrue(isnan(a.atrial_cycle_ms));
tc.verifyEqual([a.flutter_waves, a.organized_atrial_activity, a.atrial_activity_irregular, ...
    a.consistent_p_morphology, a.p_axis_varies, a.edge_beat_p_unobserved], [false, true, false, true, false, false]);
tc.verifyEqual(a.flutter_fib_indicator_count, 0);
tc.verifyEqual(a.P_waves, 'normal');
tc.verifyEqual(a.selection, repmat({'beat'}, 1, 12));
tc.verifyEqual(a.events.onset, a.p_waves);
tc.verifyTrue(all(a.events.from_beat));
tc.verifyEqual(a.beat_p.beat, 1 : 12);
tc.verifyEqual(a.analysis.leads, {'II', 'III', 'aVF', 'V1', 'V2'});
tc.verifyEqual(a.analysis.rows, [2, 3, 6, 7, 8]);
tc.verifyEqual(a.analysis.template_points, [145, 171, 193]);
tc.verifySize(a.analysis.residual, [5, size(r.x, 2)]);
tc.verifySize(a.analysis.template, [5, size(r.d.avg_beat, 2)]);
verifyClose(tc, [a.evidence.df_hz, a.evidence.oi, a.evidence.rr_range_ms, a.evidence.rr_nrmssd], ...
    [3.753662109375, 0.4894385799995648, 0, 0]);
tc.verifyEqual(a.spectrum.df_hz, a.evidence.df_hz);
tc.verifySize(a.spectrum.per_lead.V1, [1, 3]);
% every candidate is an event without the selection
b = atrial_activity_12lead(r.d, r.fs, select_p=false);
tc.verifyEmpty(b.selection);
tc.verifyEqual(b.p_waves, a.p_waves);
end

function test_atrial_state(tc)
% the working form that beat_classify_12lead and rhythm_analysis_12lead read
r = tc.TestData.sinus_500;
a = atrial_activity_12lead(r.d, r.fs);
s = detections_12lead_atrial_state(a);
tc.verifyEqual(s.rows, [2, 3, 6, 7, 8]);
tc.verifyEqual(s.tp, [145, 171, 193]);
tc.verifyEqual(s.activity, 'discrete_p');
tc.verifyEqual(s.merged(:, 1).', a.p_waves);
tc.verifyEqual(s.core_p(:, 1).', 1 : 12);
tc.verifyEqual(s.params.local_p_noise_k, 1.5);
% the local P search and the template correlation of the shared helpers run on it
tc.verifyGreaterThan(detections_12lead_corr_at(s, a.p_waves(3), r.fs, s.params.p_corr_lag_ms), 0.8);
tc.verifyEmpty(detections_12lead_atrial_state(atrial_activity_12lead(failed(r.d), r.fs)));
end

function test_fibrillation(tc)
% The fibrillation and flutter values follow the average beat's window capped by the RR (ecg-diagnosis RQ-949
% U107): the Python reference's on the same records.
r = tc.TestData.af_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.atrial_activity, 'fibrillation');
tc.verifyEqual(a.atrial_cycle_ms, 140.0);
tc.verifyEqual(a.p_waves, [789, 2028, 2117, 2381, 2482, 3506, 4004, 4345, 4766, 4927]);
tc.verifyEqual(a.flutter_fib_indicator_count, 10);
tc.verifyEqual([a.atrial_activity_irregular, a.consistent_p_morphology, a.organized_atrial_activity], ...
    [true, false, false]);
tc.verifyEqual(a.P_waves, 'none');
tc.verifyEmpty(a.selection);
tc.verifyEmpty(a.analysis.template);
tc.verifyEmpty(a.beat_p.beat);
verifyClose(tc, [a.evidence.df_hz, a.evidence.oi, a.evidence.rr_range_ms, a.evidence.rr_nrmssd], ...
    [7.14111328125, 0.30461470537062313, 456.0, 0.34291010716352915]);
end

function test_flutter_2_to_1(tc)
r = tc.TestData.flutter_257p3;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.atrial_activity, 'flutter');
tc.verifyEqual(a.atrial_cycle_ms, 200.2);
tc.verifyEqual(a.p_waves, [42, 2459]);
tc.verifyTrue(a.flutter_waves);
tc.verifyEmpty(a.atrial_activity_irregular);              % fewer than three events
tc.verifyFalse(a.evidence.spec_flutter);
verifyClose(tc, [a.evidence.df_hz, a.evidence.oi], [4.9939819335937505, 0.6480794746361627]);
end

function test_av_block(tc)
% 2:1 AV block: the non-conducted P waves are on the marched atrial rhythm
r = tc.TestData.avb21_1000;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.atrial_activity, 'discrete_p');
tc.verifyEqual(a.p_waves, [294, 1089, 1895, 2690, 3495, 4289, 5095, 5889, 6695, 7490, 8295, 9090]);
tc.verifyEqual(a.selection, repmat({'beat', 'rhythm'}, 1, 6));
tc.verifyEqual(a.events.from_beat, repmat([true, false], 1, 6));
tc.verifyTrue(a.march.accepted);
tc.verifyEqual(a.analysis.template_points, [289, 341, 385]);
% complete AV block: dissociated P waves, the off-rhythm residue dropped
r = tc.TestData.chb_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.atrial_activity, 'discrete_p');
tc.verifyEqual(a.p_waves, [82, 782, 1133, 1483, 1833, 2182, 2532, 3232, 3933, 4278, 4633]);
tc.verifyEqual(a.selection, {'rhythm', 'residue', 'beat', 'rhythm', 'beat', 'rhythm', 'beat', 'rhythm', ...
    'rhythm', 'residue', 'rhythm', 'rhythm', 'rhythm'});
tc.verifyEmpty(a.P_waves);
tc.verifyEmpty(a.p_axis_varies);
end

function test_no_p_inverted_edge(tc)
r = tc.TestData.nop_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.atrial_activity, 'none');
tc.verifyEmpty(a.p_waves);
tc.verifyEqual(a.P_waves, 'none');
tc.verifyEqual(a.consistent_p_morphology, false);
r = tc.TestData.invp_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.P_waves, 'inverted');
tc.verifyEqual(a.analysis.template_points, [151, 171, 190]);
r = tc.TestData.early_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(a.edge_beat_p_unobserved, true);
tc.verifyEqual(a.beat_p.beat, 2 : 12);
tc.verifyEqual(a.p_waves(1), 358);
end

function test_not_examined(tc)
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
% one beat
x = synth(1000, 'sinus', 1.3);
d = ecg_delineate_12lead(x, 1000, tc.TestData.L);
a = atrial_activity_12lead(d, 1000);
tc.verifyFalse(a.examined);
tc.verifyEmpty(a.atrial_activity);
tc.verifyEmpty(a.edge_beat_p_unobserved);
tc.verifyEmpty(a.P_waves);
tc.verifyTrue(isnan(a.flutter_fib_indicator_count));
tc.verifyEmpty(a.analysis.residual);
tc.verifyEmpty(a.analysis.leads);
tc.verifyTrue(all(structfun(@(v) isempty(v) || (isnumeric(v) && isnan(v)), a.evidence)));
% a failed delineation
b = atrial_activity_12lead(failed(tc.TestData.sinus_500.d), 500);
tc.verifyFalse(b.examined);
tc.verifyEmpty(b.p_waves);
end

function test_selection_reasons_belong_to_the_candidates(tc)
% v5.1.0 (audit 03-04): with a selection, candidates is the list the selection judged, one reason per candidate
r = tc.TestData.sinus_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual(numel(a.selection), numel(a.candidates.onset));
% Beat 5 made non-dominant, its own P onset 150 ms early, where no candidate lies: the selection adds it
% (select_corr_min = -1 accepts any correlation there)
d = r.d;
d.dominant(5) = false;
if iscell(d.named_points.beats)
    own = d.named_points.beats{5}.p_onset - 0.150 * r.fs;
    d.named_points.beats{5}.p_onset = own;
else
    own = d.named_points.beats(5).p_onset - 0.150 * r.fs;
    d.named_points.beats(5).p_onset = own;
end
b = atrial_activity_12lead(d, r.fs, select_corr_min=-1);
tc.verifyEqual(numel(b.selection), numel(b.candidates.onset));
tc.verifyEqual(numel(b.candidates.corr), numel(b.candidates.onset));
i = find(b.candidates.onset == round(own), 1);
tc.verifyNotEmpty(i);
tc.verifyEqual(b.selection{i}, 'beat');
tc.verifyTrue(b.candidates.from_beat(i));
tc.verifyTrue(all(diff(b.candidates.onset) > 0));
% without a selection the candidates are the merged events and there are no reasons
c = atrial_activity_12lead(d, r.fs, select_p=false);
tc.verifyEmpty(c.selection);
tc.verifyFalse(any(c.candidates.onset == round(own)));
end

function test_options_and_errors(tc)
r = tc.TestData.af_500;
a = atrial_activity_12lead(r.d, r.fs, fib_requires_irregular_rr=false, flutter_cycle_corr_min=[]);
tc.verifyEqual(a.atrial_activity, 'fibrillation');
tc.verifyEmpty(a.params.flutter_cycle_corr_min);
tc.verifyError(@() atrial_activity_12lead(r.d, -1), 'MATLAB:validators:mustBePositive');
tc.verifyError(@() atrial_activity_12lead(r.d, r.fs, no_such_option=1), 'MATLAB:TooManyInputs');
end

function f = failed(d)
% A failed delineation (no R peak): the layout of ecg_delineate_12lead's failure result
f = d;
f.r_peaks = zeros(1, 0); f.beat_labels = zeros(1, 0); f.dominant = false(1, 0);
f.beat_lags = zeros(1, 0); f.cluster_corr = zeros(1, 0); f.named_points = struct();
f.avg_beat = zeros(numel(d.leads), 0);
f.info = struct('failure', 'no R peak found', 'p_sync', NaN);
end

function x = synth(fs, rhythm, dur_s)
% 12 leads x samples (uV): Gaussian P, Q, R, S, T waves and atrial F / f waves (the generator of the Python cases)
GAIN = [1.0, 1.0, 0.2, 1.0; 1.2, 1.3, 0.3, 1.1; 0.3, 0.4, 0.2, 0.2; -1.0, -1.1, -0.1, -0.9; ...
    0.5, 0.4, 0.1, 0.4; 0.8, 0.9, 0.3, 0.7; 0.6, -0.5, 1.5, -0.3; 0.7, 0.3, 2.0, 0.8; ...
    0.8, 0.8, 1.5, 1.0; 0.9, 1.4, 0.8, 1.2; 0.9, 1.5, 0.4, 1.1; 0.8, 1.3, 0.2, 0.9];
AGAIN = [0.3, 1.0, 0.9, -0.6, -0.2, 1.0, 1.2, 0.6, 0.3, 0.2, 0.1, 0.1].';
n = floor(dur_s * fs + 1e-9);
t = (0 : n - 1) / fs;
x = zeros(12, n);
qrst = @(tb) GAIN(:, 2) * (-100 * exp(-0.5 * ((t - tb + 0.02) / 0.007) .^ 2) + ...
    1200 * exp(-0.5 * ((t - tb) / 0.010) .^ 2)) + GAIN(:, 3) * (-300 * exp(-0.5 * ((t - tb - 0.022) / 0.009) .^ 2)) ...
    + GAIN(:, 4) * (300 * exp(-0.5 * ((t - tb - 0.26) / 0.05) .^ 2));
pwave = @(tp) GAIN(:, 1) * (150 * exp(-0.5 * ((t - tp) / 0.02) .^ 2));
arange = @(a, b, s) a + (0 : ceil((b - a) / s) - 1) * s;     % numpy arange
switch rhythm
    case {'sinus', 'nop', 'invp', 'early'}
        first = 0.5;
        if strcmp(rhythm, 'early'), first = 0.12; end
        pg = 1.0;
        if strcmp(rhythm, 'nop'), pg = 0.0; elseif strcmp(rhythm, 'invp'), pg = -1.0; end
        for tb = arange(first, dur_s - 0.5, 0.8)
            x = x + pg * pwave(tb - 0.16) + qrst(tb);
        end
    case 'af'
        % irregular RR (golden-ratio sequence), no P waves, f waves of several phase-modulated components
        tb = 0.45; k = 0;
        while tb < dur_s - 0.5
            x = x + qrst(tb);
            k = k + 1;
            tb = tb + 0.45 + 0.5 * mod(k * 0.6180339887, 1.0);
        end
        comp = [30, 4.7, 0.23, 0; 25, 5.9, 0.41, 1; 25, 7.1, 0.31, 2; 20, 8.3, 0.53, 3];
        f = zeros(1, n);
        for i = 1 : 4
            f = f + comp(i, 1) * sin(2 * pi * comp(i, 2) * t + 3 * sin(2 * pi * comp(i, 3) * t + comp(i, 4)));
        end
        x = x + AGAIN * f;
    case 'flutter'
        % 2:1 flutter: F waves at 300 per minute, QRS every 0.4 s
        x = x + AGAIN * (80 * sin(2 * pi * 5 * t) + 24 * sin(2 * pi * 10 * t + 0.5));
        for tb = arange(0.5, dur_s - 0.5, 0.4)
            x = x + qrst(tb);
        end
    case 'avb21'
        % P waves every 0.8 s, every other one conducted (PR 160 ms)
        tps = arange(0.34, dur_s - 0.5, 0.8);
        for i = 1 : numel(tps)
            x = x + pwave(tps(i));
            if mod(i - 1, 2) == 0
                x = x + qrst(tps(i) + 0.16);
            end
        end
    case 'chb'
        % complete heart block: P waves every 0.7 s, QRS every 1.3 s
        for tp = arange(0.2, dur_s - 0.3, 0.7)
            x = x + pwave(tp);
        end
        for tb = arange(0.6, dur_s - 0.5, 1.3)
            x = x + qrst(tb);
        end
end
x = x + (3.0 * sin(2 * pi * 7.31 * t + (0 : 11).') + 2.0 * sin(2 * pi * 31.7 * t));
end

function test_hidden_mask_negative_end(tc)
% 164: a beat at the record start without QRS onset or T offset can end before sample 1: it hides nothing (the
% negative end counted from the record's end and hid nearly all of it)
STUB_FS_HZ = 500.0;           % Hz
STUB_SAMPLES = 400;           % samples
EARLY_R_PEAK_SAMPLE = 11;     % 1-based (Python 10)
use_private_folder(tc);
v = struct('signals', zeros(1, STUB_SAMPLES), 'fs', STUB_FS_HZ, ...
    'beats', struct('r_peak', EARLY_R_PEAK_SAMPLE, 'points', struct()));
p = struct('hide_t_ms', 40.0, 'hide_lead_in_s', 0.1, 'hide_pre_ms', 0.0);
tc.verifyLessThan(EARLY_R_PEAK_SAMPLE - 1 - p.hide_lead_in_s * STUB_FS_HZ + p.hide_t_ms * STUB_FS_HZ / 1000, 0);
tc.verifyFalse(any(atrial12_hidden_mask(v, p)));
end

function test_atrial_slices_clipped_at_start(tc)
% 165: the P waves of atrial_activity_12lead start no earlier than sample 1: P waves wholly before the record give
% no P axis (they were read from the record's end in Python) and no P class; a P wave across the start of the
% average beat is measured from sample 1 (the Python reference's values)
use_private_folder(tc);
x = linspace(-100, 300, 400);
before = struct('p_onset', -29, 'p_offset', -11);      % 1-based (Python -30, -12)
beats = repmat(struct('r_peak', 1, 'points', before), 1, 3);
v = stub_view(x, struct('beats', beats));
tc.verifyEmpty(atrial12_p_axis_varies(v, 'discrete_p', ...
    struct('p_axis_vary_deg', 30.0, 'p_axis_percentiles', [10, 90], 'min_atrial_events', 3)));
t = 0 : 399;
for sig = {x, 80 * exp(-0.5 * ((t - 8) / 5) .^ 2)}
    va = struct('leads', {{'II'}}, 'avg', sig{1}, 'fs', 500.0, ...
        'detection_points', struct('p_onset', -4, 'p_offset', 21));      % 1-based (Python -5, 20)
    tc.verifyEqual(atrial12_p_class(va, 'discrete_p', struct('locked', true), 20.0, []), 'normal');
end
va.detection_points = before;
tc.verifyEmpty(atrial12_p_class(va, 'discrete_p', struct('locked', true), 20.0, []));
end

function test_atrial_rq949_parameters(tc)
% ecg-diagnosis RQ-949: p_axis_percentiles, p_corr_lag_ms and min_atrial_events of atrial_activity_12lead (the
% former constants P_AXIS_PERCENTILES, CORR_LAG_MS and MIN_EVENTS); the defaults give the same result
r = tc.TestData.sinus_500;
a = atrial_activity_12lead(r.d, r.fs);
tc.verifyEqual([a.params.p_axis_percentiles, a.params.p_corr_lag_ms, a.params.min_atrial_events], [10, 90, 20, 3]);
tc.verifyEqual(atrial_activity_12lead(r.d, r.fs, p_axis_percentiles=[10, 90], p_corr_lag_ms=20, ...
    min_atrial_events=3), a);
% more events needed than the record has: the irregularity flag, the P-axis test and edge_beat_p_unobserved are
% not judged
tc.verifyFalse(isempty(a.atrial_activity_irregular) || isempty(a.p_axis_varies) || isempty(a.edge_beat_p_unobserved));
m = atrial_activity_12lead(r.d, r.fs, min_atrial_events=numel(r.d.r_peaks) + 1);
tc.verifyEmpty(m.atrial_activity_irregular);
tc.verifyEmpty(m.p_axis_varies);
tc.verifyEmpty(m.edge_beat_p_unobserved);
tc.verifyEqual(m.atrial_activity, a.atrial_activity);
% the lag range of the template correlations: no lag gives other correlations of the candidate events
r = tc.TestData.chb_500;
a = atrial_activity_12lead(r.d, r.fs);
z = atrial_activity_12lead(r.d, r.fs, p_corr_lag_ms=0);
tc.verifyEqual(z.params.p_corr_lag_ms, 0);
tc.verifyNotEqual(z.candidates.corr, a.candidates.corr);
tc.verifyError(@() atrial_activity_12lead(r.d, r.fs, p_axis_percentiles=[10, 50, 90]), ...
    'MATLAB:validation:IncompatibleSize');
end

function test_p_axis_percentiles(tc)
% ecg-diagnosis RQ-949: the range of the per-beat P axes is taken between p_axis_percentiles: nine beats with an
% axis of 0 deg and one of 90 deg range over 9 deg between the 10th and 90th percentiles (the outlier dropped), over
% 90 deg between the 0th and 100th
BEATS = 10;                   % count
P_SAMPLES = 20;               % samples of a P wave
use_private_folder(tc);
x1 = zeros(1, BEATS * 100);
x2 = zeros(1, BEATS * 100);
beats = struct('r_peak', {}, 'points', {});
for k = 1 : BEATS
    on = (k - 1) * 100 + 11;
    ramp = linspace(0, 10, P_SAMPLES);
    if k < BEATS
        x1(on : on + P_SAMPLES - 1) = ramp;          % axis 0 deg (I only)
    else
        x2(on : on + P_SAMPLES - 1) = ramp;          % axis 90 deg (aVF only)
    end
    beats(k) = struct('r_peak', on + 60, 'points', struct('p_onset', on, 'p_offset', on + P_SAMPLES - 1));
end
sig = struct('I', x1, 'aVF', x2);
v = struct('leads', {{'I', 'aVF'}}, 'signals', [x1; x2], 'fs', 500.0, 'lead', @(name) sig.(name), 'beats', beats);
p = struct('p_axis_vary_deg', 60.0, 'p_axis_percentiles', [10, 90], 'min_atrial_events', 3);
tc.verifyFalse(atrial12_p_axis_varies(v, 'discrete_p', p));
p.p_axis_percentiles = [0, 100];
tc.verifyTrue(atrial12_p_axis_varies(v, 'discrete_p', p));
p.min_atrial_events = BEATS + 1;
tc.verifyEmpty(atrial12_p_axis_varies(v, 'discrete_p', p));
end

function use_private_folder(tc)
tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture( ...
    fullfile(fileparts(which('atrial_activity_12lead')), 'private')));
end

function v = stub_view(x, extra)
% a view of leads I and aVF (aVF = 2 I) at 500 Hz, with the fields of extra
sig = struct('I', x, 'aVF', 2 * x);
v = struct('leads', {{'I', 'aVF'}}, 'signals', [sig.I; sig.aVF], 'fs', 500.0, 'lead', @(name) sig.(name));
for f = fieldnames(extra).'
    v.(f{1}) = extra.(f{1});
end
end
