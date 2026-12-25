function tests = test_ecg_detections_12lead_pacing_sqi
% The 12-lead pacing and quality detectors (pacing_analysis_12lead, sqi_ecg_12lead) on the delineation of synthetic
% 12-lead records (ecg_delineate_12lead): paced, artifact, wander, flat stretch, all-NaN lead, few leads, one beat,
% a failed delineation. The expected values are the Python reference's (oset.ecg.pacing.pacing_analysis_12lead,
% oset.sqi.sqi_ecg_12lead, run on the Python delineation of the same records; floats within 1e-10 of the largest
% magnitude, indexes +1). The flat shares are those of the flatness on the mains-notched ECG (ecg-diagnosis
% RQ-949, U083; the Python reference recomputed on the same records).
% Skipped when wavedet (third_party/wavedet, used by the default fusion) is not on the path.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
L = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.L = L;
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
recs = {'paced_257p3', 257.3, 10, 0.5, 'paced'; 'artifact_500', 500, 10, 0.5, 'artifact'; ...
    'wander_500', 500, 10, 0.5, 'wander'; 'flat_partial_257p3', 257.3, 10, 0.5, 'flat_partial'; ...
    'nan_lead_500', 500, 10, 0.5, 'nan_lead'; 'one_beat_1000', 1000, 1.3, 0.6, 'normal'};
for k = 1 : size(recs, 1)
    x = synth12(recs{k, 2}, recs{k, 3}, 0.8, recs{k, 4}, recs{k, 5});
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

function test_pacing_paced_record(tc)
r = tc.TestData.paced_257p3;
p = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyTrue(p.examined);
tc.verifyEqual(p.pace_spikes, [114, 320, 526, 732, 938, 1143, 1349, 1555, 1761, 1967, 2173, 2378]);
tc.verifyEqual(p.spike_beat, 1 : 12);
tc.verifyEqual(p.spike_chamber, repmat({'ventricular'}, 1, 12));
tc.verifyEqual(p.beat_paced, repmat({'ventricular'}, 1, 12));
tc.verifyEqual(p.paced_class, repmat({'ventricular_paced'}, 1, 12));
tc.verifySize(p.spike_extent, [2, 12]);
tc.verifyEqual(p.pace_spike_count, 12 * ones(1, 12));
tc.verifyEqual(p.pace_spike_associated_count, 12);
tc.verifyEqual([p.RV_paced_rhythm, p.enough_unpaced, p.pace_spike_before_P, p.pace_spike_before_QRS], ...
    [false, false, false, true]);
% a looser QRS width, the QRS positive in I and II, and a share no dominant-beat count reaches below 0.9
q = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L, rv_min_qrs_ms=60, rv_positive_leads={'I', 'II'}, ...
    min_paced_share=1.1);
tc.verifyEqual(q.pace_spike_before_QRS, false);
tc.verifyClass(q.RV_paced_rhythm, 'logical');
% fewer independent leads than min_channels: not examined
n = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L, min_channels=9);
tc.verifyFalse(n.examined);
tc.verifyEqual(n.pace_spike_count, nan(1, 12));
tc.verifyEmpty(n.RV_paced_rhythm); tc.verifyEmpty(n.enough_unpaced);
tc.verifyEqual(n.beat_paced, cell(1, 12));
tc.verifyTrue(isnan(n.pace_spike_associated_count));
end

function test_pacing_unpaced_and_key_set(tc)
r = tc.TestData.artifact_500;
p = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L);
keys = {'examined', 'pace_spikes', 'spike_chamber', 'spike_extent', 'spike_beat', 'beat_paced', 'paced_class', ...
    'pace_spike_count', 'RV_paced_rhythm', 'enough_unpaced', 'pace_spike_before_P', 'pace_spike_before_QRS', ...
    'pace_spike_associated_count'};
tc.verifyEqual(fieldnames(p)', keys);
tc.verifyEmpty(p.pace_spikes); tc.verifySize(p.spike_extent, [2, 0]);
tc.verifyEqual(p.pace_spike_count, zeros(1, 12));
tc.verifyEqual([p.RV_paced_rhythm, p.enough_unpaced, p.pace_spike_before_P, p.pace_spike_before_QRS], ...
    [false, true, false, false]);
tc.verifyTrue(all(cellfun(@isempty, p.beat_paced)));
% ecg without lead names: one row per delineated lead (transposed input accepted)
tc.verifyEqual(pacing_analysis_12lead(r.x.', r.fs, r.d), p);
tc.verifyError(@() pacing_analysis_12lead(r.x(1 : 5, :), r.fs, r.d), 'detections_12lead_raw_rows:input');
end

function test_pacing_few_leads(tc)
% 5 leads, one of them independent (I): not examined
sel = [3 4 5 6 1];
x = synth12(500, 10, 0.8, 0.5, 'normal');
d = ecg_delineate_12lead(x(sel, :), 500, tc.TestData.L(sel));
p = pacing_analysis_12lead(x(sel, :), 500, d, tc.TestData.L(sel));
tc.verifyFalse(p.examined);
tc.verifyEqual(p.pace_spike_count, nan(1, 5));
q = sqi_ecg_12lead(x(sel, :), 500, d, tc.TestData.L(sel), pacing=p);
verifyClose(tc, q.signal_quality_index, [26.972978927006913, 29.086287506906416, 25.78895270092368, ...
    28.876956228597308, 28.3805032477806]);
tc.verifyEqual(q.technical_problem, 'none');
end

function test_pacing_failed_delineation(tc)
% a failed delineation (no R peak): no beats, the spikes attached to none
r = tc.TestData.paced_257p3;
d = failed(r.d);
p = pacing_analysis_12lead(r.x, r.fs, d, tc.TestData.L);
tc.verifyTrue(p.examined);
tc.verifyEqual(numel(p.pace_spikes), 12);
tc.verifyTrue(all(isnan(p.spike_beat)));
tc.verifyEqual(p.spike_chamber, repmat({'unknown'}, 1, 12));
tc.verifyEmpty(p.beat_paced);
tc.verifyEmpty(p.RV_paced_rhythm); tc.verifyEmpty(p.enough_unpaced);
tc.verifyEmpty(p.pace_spike_before_P); tc.verifyEmpty(p.pace_spike_before_QRS);
tc.verifyEqual(p.pace_spike_associated_count, 0);
q = sqi_ecg_12lead(r.x, r.fs, d, tc.TestData.L, pacing=p);
tc.verifyEqual(q.sqi_beats, 0);
tc.verifyEqual(q.signal_quality_index, nan(1, 12));
tc.verifyEqual(q.technical_problem, 'none');
end

function test_sqi_paced_record(tc)
r = tc.TestData.paced_257p3;
p = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L);
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, pacing=p);
keys = {'leads', 'present', 'partial', 'artifact_grade', 'wander_grade', 'flat_frac', 'artifact_frac', ...
    'max_strokes', 'max_baseline_slope_uv_s', 'signal_quality_index', 'sqi_beats', 'channels_1_2_3_identical', ...
    'technical_problem'};
tc.verifyEqual(fieldnames(q)', keys);
tc.verifyEqual(q.leads, tc.TestData.L);
tc.verifyEqual(q.present, true(1, 12));
tc.verifyEqual(q.partial, num2cell(false(1, 12)));
tc.verifyEqual(q.artifact_grade, repmat({'none'}, 1, 12));
tc.verifyEqual(q.sqi_beats, 12);
verifyClose(tc, q.signal_quality_index, [20.141415863010725, 20.134513405536765, 19.42417551885109, ...
    20.169927632193666, 19.38966584126359, 19.746671965538567, 22.814330622378378, 19.852435850368323, ...
    19.27195055219571, 19.80645196289822, 19.97517549316113, 20.026593723594985]);
verifyClose(tc, q.max_baseline_slope_uv_s, [10.187801136280418, 8.65910548964079, 2.744054904757972, ...
    12.164544692012127, 8.26178416599343, 10.40848966182127, 6.260450179123064, 4.479130408832997, ...
    6.4488162979798185, 9.681353209645486, 14.30484835455306, 12.991759665605898]);
tc.verifyEqual(q.max_strokes, [4, 4, 2, 4, 3, 4, 1, 4, 4, 4, 4, 4]);
% U083: with the mains notched no window is flat (aVL had one, 0.0303, on the recorded ECG)
verifyClose(tc, q.flat_frac, zeros(1, 12));
n = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, pacing=p, mains_hz=[]);
verifyClose(tc, n.flat_frac, [0, 0, 0, 0, 0.030303030303030304, 0, 0, 0, 0, 0, 0, 0]);
tc.verifyEqual(q.channels_1_2_3_identical, false);
tc.verifyEqual(q.technical_problem, 'none');
% the clip bounds of the SNR
c = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, pacing=p, sqi_clip_db=[-10, 20]);
tc.verifyEqual(c.signal_quality_index, min(q.signal_quality_index, 20));
tc.verifyError(@() sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, stroke_counts_as='half'), ...
    'detections_12lead_artifact_windows:stroke_counts_as');
end

function test_sqi_artifact(tc)
r = tc.TestData.artifact_500;
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, stroke_counts_as='excursion');
tc.verifyEqual(q.artifact_grade, [repmat({'none'}, 1, 9), repmat({'marked'}, 1, 3)]);
tc.verifyEqual(q.max_strokes, [9, 9, 4, 9, 7, 9, 3, 9, 9, 46, 46, 46]);
tc.verifyEqual(q.artifact_frac, [zeros(1, 9), ones(1, 3)]);
verifyClose(tc, q.signal_quality_index, [19.356928114310318, 19.247112719168193, 18.470916655815454, ...
    19.310208564160042, 18.90443072643276, 19.032045720445886, 22.10582328538251, 18.998789731534387, ...
    18.339117905188196, 1.2540146934162963, 1.776894042803856, 0.4518292424205773]);
tc.verifyEqual(q.technical_problem, 'interferes');     % marked artifact in 3 leads
q2 = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, stroke_counts_as='excursion', marked_leads_interfere=4);
tc.verifyEqual(q2.technical_problem, 'does_not_interfere');
end

function test_sqi_wander_and_flat(tc)
r = tc.TestData.wander_500;
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyEqual(q.wander_grade, [{'marked', 'moderate'}, repmat({'none'}, 1, 10)]);
verifyClose(tc, q.max_baseline_slope_uv_s(1 : 2), [3472.6249090773817, 1378.6452795600503]);
tc.verifyEqual(q.technical_problem, 'does_not_interfere');
r = tc.TestData.flat_partial_257p3;
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyEqual(q.partial, num2cell([false(1, 7), true, false(1, 4)]));
% U083: the notch rings at the steps into and out of the flat stretch (0.2424 of V2 on the recorded ECG)
verifyClose(tc, q.flat_frac, [0, 0, 0, 0, 0.030303030303030304, 0, 0, 0.21212121212121213, 0, 0, 0, 0]);
verifyClose(tc, q.signal_quality_index(8), 3.9402954844567892);
tc.verifyEqual(q.technical_problem, 'does_not_interfere');
% a lead taken as absent (absent_frac below its flat share), and three of them interfere
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, absent_frac=0.2);
tc.verifyEqual(q.present, [true(1, 7), false, true(1, 4)]);
tc.verifyEmpty(q.partial{8}); tc.verifyEmpty(q.artifact_grade{8}); tc.verifyEmpty(q.wander_grade{8});
tc.verifyTrue(isnan(q.flat_frac(8)) && isnan(q.signal_quality_index(8)));
tc.verifyEqual(q.technical_problem, 'does_not_interfere');
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L, absent_frac=0.2, missing_leads_interfere=1);
tc.verifyEqual(q.technical_problem, 'interferes');
end

function test_sqi_nan_lead_and_identical(tc)
% V3 all NaN: left out by the delineation; lead_names select the rows of the 11 others
r = tc.TestData.nan_lead_500;
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyEqual(q.leads, tc.TestData.L([1 : 8, 10 : 12]));
verifyClose(tc, q.signal_quality_index, [28.380155692107106, 29.25088810370778, 26.974402501372392, ...
    29.085890404384077, 25.789759934671995, 28.876765566615813, 30.29645086014472, 29.896140903085772, ...
    29.703474112175172, 29.967013293179324, 29.874244826904807]);
tc.verifyEqual(q.technical_problem, 'none');
p = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyEqual(p.pace_spike_count, zeros(1, 11));
% identical first three channels (the delineation of the record without them is reused: only the raw rows count)
x = r.x; x(9, :) = 0; x(2, :) = x(1, :); x(3, :) = x(1, :);
q = sqi_ecg_12lead(x, r.fs, r.d, tc.TestData.L);
tc.verifyTrue(q.channels_1_2_3_identical);
end

function test_one_beat(tc)
r = tc.TestData.one_beat_1000;
q = sqi_ecg_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyEqual(q.sqi_beats, 1);
tc.verifyEqual(q.signal_quality_index, nan(1, 12));   % fewer than 3 beats
% U083: with the mains notched V1 and V5 have no flat window (all 0.25 on the recorded ECG)
verifyClose(tc, q.flat_frac, [0.25 * ones(1, 6), 0, 0.25, 0.25, 0.25, 0, 0.25]);
tc.verifyEqual(q.max_strokes, [2, 2, 1, 2, 1, 2, 0, 2, 2, 2, 2, 2]);
p = pacing_analysis_12lead(r.x, r.fs, r.d, tc.TestData.L);
tc.verifyEqual([p.RV_paced_rhythm, p.enough_unpaced, p.pace_spike_before_P, p.pace_spike_before_QRS], ...
    [false, true, false, false]);
end

function f = failed(d)
% The delineation of a record without R peak (the layout of ecg_delineate_12lead's failure result)
f = d;
f.r_peaks = zeros(1, 0); f.beat_labels = zeros(1, 0); f.dominant = false(1, 0); f.beat_lags = zeros(1, 0);
f.cluster_corr = zeros(1, 0); f.named_points = struct(); f.avg_beat = zeros(numel(d.leads), 0);
f.info = struct('failure', 'no R peak found', 'p_sync', NaN);
end

function x = synth12(fs, dur_s, rr_s, first_s, variant)
% Synthetic 12-lead ECG (uV): Gaussian P, Q, R, S, T waves per beat and low-level sinusoids; the generator of the
% Python reference values below (same formulas)
GAIN = [1.0, 1.0, 0.2, 1.0; 1.2, 1.3, 0.3, 1.1; 0.3, 0.4, 0.2, 0.2; -1.0, -1.1, -0.1, -0.9; ...
    0.5, 0.4, 0.1, 0.4; 0.8, 0.9, 0.3, 0.7; 0.6, -0.5, 1.5, -0.3; 0.7, 0.3, 2.0, 0.8; ...
    0.8, 0.8, 1.5, 1.0; 0.9, 1.4, 0.8, 1.2; 0.9, 1.5, 0.4, 1.1; 0.8, 1.3, 0.2, 0.9];
n = floor(dur_s * fs + 1e-9);
t = (0 : n - 1) / fs;
x = zeros(12, n);
stop = dur_s - 0.5;
beats = first_s + (0 : ceil((stop - first_s) / rr_s) - 1) * rr_s;   % numpy arange
for tb = beats
    p = 150 * exp(-0.5 * ((t - tb + 0.16) / 0.02) .^ 2);
    q = -100 * exp(-0.5 * ((t - tb + 0.02) / 0.007) .^ 2);
    r = 1200 * exp(-0.5 * ((t - tb) / 0.010) .^ 2);
    s = -300 * exp(-0.5 * ((t - tb - 0.022) / 0.009) .^ 2);
    tw = 300 * exp(-0.5 * ((t - tb - 0.26) / 0.05) .^ 2);
    x = x + (GAIN(:, 1) * p + GAIN(:, 2) * (q + r) + GAIN(:, 3) * s + GAIN(:, 4) * tw);
end
x = x + (3.0 * sin(2 * pi * 7.31 * t + (0 : 11).') + 2.0 * sin(2 * pi * 31.7 * t));
switch variant
    case 'paced'
        sgn = ones(12, 1); sgn(2 : 2 : end) = -1;
        for tb = beats
            k = np_round((tb - 0.06) * fs) + 1;
            x(:, k) = x(:, k) + 2500.0 * sgn;
        end
    case 'artifact'
        x(10 : 12, :) = x(10 : 12, :) + 300.0 * sin(2 * pi * 23.0 * t);
    case 'wander'
        x(1, :) = x(1, :) + 1500.0 * cos(2 * pi * 0.5 * t);
        x(2, :) = x(2, :) + 600.0 * cos(2 * pi * 0.5 * t);
    case 'flat_partial'
        a = np_round(2 * fs) + 1; b = np_round(4.5 * fs);
        x(8, a : b) = x(8, a);
    case 'identical'
        x(2, :) = x(1, :); x(3, :) = x(1, :);
    case 'nan_lead'
        x(9, :) = NaN;
        x(2, [101, 102, 501]) = NaN;
end
end

function test_sqi_partial_flat_time_in_samples(tc)
% 161: the flat time of a lead is its flat windows times the window in whole samples: at 257.3 Hz a window of
% 300 ms is 77 samples, 299.26 ms, so three flat windows are 0.8978 s, below a partial_min_s of 0.8995 s (three
% nominal windows, 0.9 s, would reach it)
FLAT_WINDOW_MS = 300.0;     % ms
FLAT_WINDOW_SAMPLES = 77;   % samples: FLAT_WINDOW_MS at 257.3 Hz, rounded
FLAT_WINDOWS = 3;           % flat windows made in one lead
FLAT_FIRST_WINDOW = 4;      % the first of them (0-based window number)
PARTIAL_MIN_S = 0.8995;     % s: between 3 x 0.29926 s and 3 x 0.3 s
FLAT_LEVEL_UV = 40.0;       % uV: the level of the flat stretch
r = tc.TestData.paced_257p3;
fs = r.fs;
tc.verifyEqual(round(FLAT_WINDOW_MS * fs / 1000), FLAT_WINDOW_SAMPLES);
flat0 = sqi_flat_segments(r.x, fs, window_ms=FLAT_WINDOW_MS);
lead = find(~any(flat0, 2), 1);             % a lead without flat windows
xf = r.x;
lo = FLAT_FIRST_WINDOW * FLAT_WINDOW_SAMPLES;
xf(lead, lo + 1 : lo + FLAT_WINDOWS * FLAT_WINDOW_SAMPLES) = FLAT_LEVEL_UV;
flat = sqi_flat_segments(xf, fs, window_ms=FLAT_WINDOW_MS);
tc.verifyEqual(sum(flat(lead, :)), FLAT_WINDOWS);
tc.verifyTrue(FLAT_WINDOWS * FLAT_WINDOW_SAMPLES / fs < PARTIAL_MIN_S && PARTIAL_MIN_S <= FLAT_WINDOWS * FLAT_WINDOW_MS / 1000);
% no mains notch: the step into the flat stretch would make the notch ring over the first flat windows
q = sqi_ecg_12lead(xf, fs, r.d, tc.TestData.L, flat_window_ms=FLAT_WINDOW_MS, partial_min_s=PARTIAL_MIN_S, ...
    mains_hz=[]);
tc.verifyTrue(q.present(lead));
tc.verifyEqual(q.partial{lead}, false);
q = sqi_ecg_12lead(xf, fs, r.d, tc.TestData.L, flat_window_ms=FLAT_WINDOW_MS, ...
    partial_min_s=FLAT_WINDOWS * FLAT_WINDOW_SAMPLES / fs, mains_hz=[]);
tc.verifyEqual(q.partial{lead}, true);
end

function test_sqi_mains_only_lead_is_flat(tc)
% ecg-diagnosis RQ-949, U083: a disconnected lead that picks up only mains hum is flat (not present): flatness is
% measured with the mains notched. Without the notch (mains_hz=[]) the hum's range keeps every window from being
% flat. ecg_0006 with V3 replaced by a 50 Hz, 30 uV sine (mirrors the Python test; the stored case
% sqi_ecg_12lead/ecg_0006_mains_only_v3 of test_python_reference holds the Python outputs)
MAINS_LEAD = 'V3';            % the lead replaced by mains hum alone
MAINS_HZ = 50.0;              % Hz
MAINS_UV = 30.0;              % uV: hum amplitude, a 60 uV range (flat_range_uv is 10 uV)
MAINS_PHASE_RAD = 0.3;        % rad
L = tc.TestData.L;
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));     % the repository root
s = load(fullfile(root, 'datasets', 'sample-data', 'ecg_0006.mat'), 'data');
x = double(s.data);                                                             % uV
fs = 500;
d = ecg_delineate_12lead(x, fs, L);
k = find(strcmp(L, MAINS_LEAD));
t = (0 : size(x, 2) - 1) / fs;
x(k, :) = MAINS_UV * sin(2 * pi * MAINS_HZ * t + MAINS_PHASE_RAD);
q = sqi_ecg_12lead(x, fs, d, L);
tc.verifyFalse(q.present(k));
tc.verifyTrue(all(q.present(setdiff(1 : numel(L), k))));
q = sqi_ecg_12lead(x, fs, d, L, mains_hz=[]);
tc.verifyTrue(q.present(k));
tc.verifyEqual(q.flat_frac(k), 0.0);
end
