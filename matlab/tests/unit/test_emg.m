function tests = test_emg
% EMG, ERP and EEG connectivity tools (matlab/tools/emg)
tests = functiontests(localfunctions);
end

function f = bdf(k)
p = oset_ref.paths();
f = fullfile(p.inputs, sprintf('emg_trial_%d.bdf', k));
end

function test_eeg_read_bdf_header_and_samples(tc)
tc.assumeTrue(eeg_read_bdf_available(), 'the BDF reader (third_party/eeg-read-bdf) is not on the path');
[data, nchan, labels, txt, fs, gain, ~, dim] = eeg_read_bdf(bdf(1), 'all', 'n');
tc.verifyEqual([nchan fs size(data)], [6 2048 6 6*2048]);
tc.verifyEqual(labels', {'Fp1', 'C3', 'Cz', 'C4', 'EXG1', 'Status'});
tc.verifyEqual(dim, {'uV'});
tc.verifyTrue(endsWith(txt{1}, '01.01.1810.00.00'));
tc.verifyEqual(gain, 524287/16777215, 'RelTol', 1e-12);
tc.verifyEqual(size(eeg_read_bdf(bdf(1), 2.5, 'n'), 2), 3*2048);
end

function test_eeg_read_bdf_record_duration(tc)
% each record holds numSam samples per channel (the header field is per record),
% so fs = numSam/RecDur; RecDur*numSam was correct only for 1 s records
tc.assumeTrue(eeg_read_bdf_available(), 'the BDF reader (third_party/eeg-read-bdf) is not on the path');
num_sam = 4; num_rec = 3; num_chan = 2;
x = [(0 : num_rec*num_sam - 1) * 1000 - 5000; -(1 : num_rec*num_sam) * 37 + 8388000]; % 24-bit range
for rec_dur = [2 1]
    f = [tempname, '.bdf'];
    cleanup = onCleanup(@() delete(f));
    write_test_bdf(f, x, rec_dur, num_sam);
    [data, nchan, labels, ~, fs] = eeg_read_bdf(f, 'all', 'n');
    tc.verifyEqual(nchan, num_chan);
    tc.verifyEqual(labels', {'A1', 'A2'});
    tc.verifyEqual(fs, num_sam/rec_dur);
    tc.verifyEqual(data, x);
    % SecLoad: whole records of rec_dur seconds
    tc.verifyEqual(eeg_read_bdf(f, rec_dur, 'n'), x(:, 1 : num_sam));
    tc.verifyEqual(eeg_read_bdf(f, rec_dur + 0.5, 'n'), x(:, 1 : 2*num_sam));
    clear cleanup
end
end

function write_test_bdf(f, x, rec_dur, num_sam)
% minimal BioSemi BDF file: 256-byte header, 256 bytes per signal, 24-bit little-endian
% samples, each record holding num_sam samples of every channel in turn
[num_chan, n] = size(x);
num_rec = n / num_sam;
field = @(v, w) sprintf(['%-', num2str(w), 's'], v);
hdr = [char(255), field('BIOSEMI', 7), field('test patient', 80), field('test recording', 80), ...
    field('01.01.26', 8), field('00.00.00', 8), field(num2str(256*(num_chan + 1)), 8), ...
    field('24BIT', 44), field(num2str(num_rec), 8), field(num2str(rec_dur), 8), field(num2str(num_chan), 4)];
sig = {@(k) sprintf('A%d', k), @(k) 'electrode', @(k) 'uV', @(k) '-262144', @(k) '262143', ...
    @(k) '-8388608', @(k) '8388607', @(k) 'HP:DC', @(k) num2str(num_sam), @(k) ''};
widths = [16 80 8 8 8 8 8 80 8 32];
for j = 1 : numel(widths)
    for k = 1 : num_chan
        hdr = [hdr, field(sig{j}(k), widths(j))]; %#ok<AGROW>
    end
end
assert(numel(hdr) == 256*(num_chan + 1));
fid = fopen(f, 'w', 'ieee-le');
fwrite(fid, double(hdr), 'uint8');
for r = 1 : num_rec
    fwrite(fid, x(:, (r - 1)*num_sam + (1 : num_sam))', 'bit24');
end
fclose(fid);
end

function test_bdf2mat_main_detects_the_emg_bursts(tc)
tc.assumeTrue(eeg_read_bdf_available(), 'the BDF reader (third_party/eeg-read-bdf) is not on the path');
p = oset_ref.paths();
[eeg, ~, fs, onset, onset_time] = evalc_quiet(@() emg_trials_from_bdf(2, 4, 5, [2 4], fullfile(p.inputs, 'emg_trial_%d.bdf')));
tc.verifyEqual(fs, 2048);
tc.verifyEqual(size(eeg{1}), [2 6*2048]);
tc.verifyEqual(onset_time, [3.5 4.0], 'AbsTol', 0.35);
tc.verifyEqual(onset_time, onset/fs);
% 'nodrift': the same onsets, detected (and reported) once per trial
[txt, ~, ~, ~, onset_nd] = evalc('emg_trials_from_bdf(2, 4, 5, [2 4], fullfile(p.inputs, ''emg_trial_%d.bdf''), ''nodrift'', 1)');
tc.verifyEqual(onset_nd, onset);
tc.verifyEqual(numel(strfind(txt, 'Detected Movement Onset')), 2);
tc.verifySubstring(txt, 'Trial 2');
end

function varargout = evalc_quiet(f)
varargout = cell(1, nargout);
[~, varargout{:}] = evalc('f()');
end

function test_drift_removal_and_emg_onset(tc)
t = (0:3999)/1000;
x = sin(2*pi*20*t) + 5*t;
y = x - baseline_sliding_window_twice(x, 200, 200, 'mn'); % drift removal (was drift_reject)
tc.verifyLessThan(abs(mean(y(501:end-500))), 0.05);
rng(0);
emg = randn(1, 8000) .* (1 + 9*((1:8000) > 5000));
[s, tt] = evalc_quiet(@() emg_onset(emg, 1000, 20));
tc.verifyTrue(s > 4500 && s < 5500);
tc.verifyEqual(tt, s/1000);
end

function test_sig_trend_and_erp_quantification(tc)
x = sin(linspace(0, 20*pi, 2001)) + 3;
[tr, loc] = sig_trend(x);
tc.verifyEqual(tr, 3*ones(size(tr)), 'AbsTol', 1e-3);
tc.verifyEqual(x(loc), 2*ones(size(loc)), 'AbsTol', 1e-6);
p = oset_ref.paths();
s = load(fullfile(p.inputs, 'erp_curve.mat'));
[erd, ers, q] = erp_quantification(s.data, 512, 2);
tc.verifyGreaterThanOrEqual([numel(erd) numel(ers)], 1);
tc.verifyTrue(all([erd{:} ers{:}] > 0));
tc.verifyEqual(median(q(513:870)), 100, 'RelTol', 0.02);
end

function test_erp_quantification_events(tc)
% two ERS bumps (10 and 5 samples) and an ERD dip after the trigger (sample 200 at
% 100 Hz); the reference period [-1.25, -0.25] s starts at sample round(0.75 * fs) = 75
fs = 100; n = 0 : 499;
erp = 10 + 0.1 * (-1) .^ n;
erp(260:269) = erp(260:269) + 5;
erp(300:304) = erp(300:304) + 5;
erp(350:359) = erp(350:359) - 5;
[erd, ers, q] = erp_quantification(erp, fs, 2, [-1.25, -0.25], 3);
ref = erp(75:175);
ref_val = mean(ref); s = 3 * std(ref); % band mean +/- 3 sigma
tc.verifyEqual(erp(1) / q(1) * 100, ref_val, 'RelTol', 1e-12);
expected = {(sum(erp(260:269)) - (ref_val + s) * 10) / 11, (sum(erp(300:304)) - (ref_val + s) * 5) / 6};
tc.verifyEqual(ers, expected, 'RelTol', 1e-12); % no sample of the next event included
tc.verifyEqual(erd, {((ref_val - s) * 10 - sum(erp(350:359))) / 11}, 'RelTol', 1e-12);
[erd_c, ers_c] = erp_quantification(erp', fs, 2, [-1.25, -0.25], 3); % column vector
tc.verifyEqual([erd_c, ers_c], [erd, ers]);
flat = erp;
flat(350:359) = flat(350:359) + 5; % no ERD event: empty (was an error)
[erd, ers] = erp_quantification(flat, fs, 2, [-1.25, -0.25], 3);
tc.verifyEmpty(erd); tc.verifyEqual(numel(ers), 2);
end

function test_erp_quantification_band(tc)
% the band is mean +/- cof_intv*std (N - 1) of the reference period (was
% cof_intv*sqrt(std)); one-sample events 1 above the upper edge and 0.5 below the lower edge
% have areas (1 - 0)/2 and 0.5/2; a sample just inside the band is no event
fs = 100; n = 0 : 499;
erp = 10 + 0.1 * (-1) .^ n;
ref = erp(75:175);
m = mean(ref); sd = sqrt(sum((ref - m) .^ 2) / (numel(ref) - 1));
erp(260) = m + 3 * sd + 1;
erp(300) = m + 3 * sd - 1e-6;
erp(350) = m - 3 * sd - 0.5;
[erd, ers] = erp_quantification(erp, fs, 2, [-1.25, -0.25], 3);
tc.verifyEqual(ers, {0.5}, 'AbsTol', 1e-12);
tc.verifyEqual(erd, {0.25}, 'AbsTol', 1e-12);
end

function test_erp_quantification_scale_invariance(tc)
% scaling the ERP by c gives the same events and areas scaled by c (the old
% sqrt(std) band found no event at c = 1e-6 and one per sample of the ripple at c = 1e3)
fs = 100; n = 0 : 499;
erp = 10 + 0.1 * (-1) .^ n;
erp(260:269) = erp(260:269) + 5;
erp(300:304) = erp(300:304) + 5;
erp(350:359) = erp(350:359) - 5;
[erd, ers, q] = erp_quantification(erp, fs, 2, [-1.25, -0.25], 3);
for c = [1e-6, 1e3]
    [erd_c, ers_c, q_c] = erp_quantification(c * erp, fs, 2, [-1.25, -0.25], 3);
    tc.verifyEqual([numel(erd_c), numel(ers_c)], [1, 2]);
    tc.verifyEqual(cell2mat(erd_c), c * cell2mat(erd), 'RelTol', 1e-9);
    tc.verifyEqual(cell2mat(ers_c), c * cell2mat(ers), 'RelTol', 1e-9);
    tc.verifyEqual(q_c, q, 'RelTol', 1e-12);
end
end

function test_trigger_avg_erp_remove_mean(tc)
% a DC offset leaks through the band-pass start transient; remove_mean removes it, the default
% filters the trials as given
rng(7);
trials = {randn(1, 2000), randn(1, 2000), randn(1, 2000)}; % 4 s: the synchronized trials are whole
offset = cellfun(@(x) x + 100, trials, 'UniformOutput', false);
centred = cellfun(@(x) x - mean(x), offset, 'UniformOutput', false);
ref = trigger_avg_erp(centred, 500, 'alpha', [2 2 2], 2, []);
tc.verifyEqual(trigger_avg_erp(offset, 500, 'alpha', [2 2 2], 2, [], [], true), ref, 'RelTol', 1e-9, 'AbsTol', 1e-12);
raw = trigger_avg_erp(offset, 500, 'alpha', [2 2 2], 2, []);
tc.verifyGreaterThan(max(raw(1:250)), 100*max(ref(1:250))); % the transient of the offset, kept by default
tc.verifyEqual(trigger_avg_erp(offset, 500, 'alpha', [2 2 2], 2, [], [], false), raw);
end

function test_single_trial_sampling_rate_and_no_onset(tc)
% open items 30-32
% a single trial (or pertnum = 1) is averaged over trials, not over time
rng(4);
x = randn(1, 6000);
tc.verifyEqual(emg_quantification({x}, 1000, 2000, 1), emg_quantification({x, x}, 1000, [2000 2000], 1), 'AbsTol', 1e-12);
tc.verifyEqual(trigger_avg_erp({x}, 500, 'alpha', 4, 2, []), trigger_avg_erp({x, x}, 500, 'alpha', [4 4], 2, []), 'AbsTol', 1e-12);
t = (0:2499)/250;
rng(1); [~, f1] = phase_est(2*cos(2*pi*10*t), 250, 10, 4, 1);
tc.verifySize(f1, [1 2500]); tc.verifyEqual(median(f1(201:end-200)), 10, 'AbsTol', 0.1);
rng(1); [~, f2] = phase_est_tfp(2*cos(2*pi*10*t), 250, 10, 4, [], [], [], 1);
tc.verifySize(f2, [1 2500]);
tc.verifySize(tc_plv({randn(3, 4*2048)}, 2048, 2, [8 13], [-1 1], [1 2], 2), [1 2]);
% pw_coherence at 512 Hz (the fixed 1024-sample window errored below 1024 Hz)
eeg = {randn(3, 4*512)}; eeg{1}(2, :) = eeg{1}(1, :);
w = warning('off', 'all'); C = pw_coherence(eeg, 512, 2, [8 13], [-1 1], 'noplot'); warning(w);
tc.verifyEqual(diag(C{1}), ones(3, 1), 'AbsTol', 1e-12);
tc.verifyLessThan(C{1}(1, 3), 0.99); % several Welch segments: not the single-segment value 1
% windows scaled to fs (256 Hz trials) and NaN without onset (the trials are BDF files)
tc.assumeTrue(eeg_read_bdf_available(), 'the BDF reader (third_party/eeg-read-bdf) is not on the path');
p = oset_ref.paths();
[~, ~, fs, onset, onset_time] = evalc_quiet(@() emg_trials_from_bdf(2, 4, 5, [2 4], fullfile(p.inputs, 'emg_trial_256hz_%d.bdf')));
tc.verifyEqual(fs, 256); tc.verifyEqual(onset_time, [3.5 4.0], 'AbsTol', 0.35); tc.verifyEqual(onset_time, onset/fs);
flat = ones(1, 100) + 1e-3*randn(1, 100);
tc.verifyWarning(@() emg_onset(flat, 1000, 10, 1, 100), 'emg_onset:noOnset');
w = warning('off', 'emg_onset:noOnset'); [s, tt] = emg_onset(flat, 1000, 10, 1, 100); warning(w);
tc.verifyTrue(isnan(s) && isnan(tt));
end

function test_column_vectors_channels_and_nan_onsets(tc)
% matlab_issues items 118, 123, 125
% phase_est accepts a column vector (the result of the row); a matrix is rejected
t = (0:2499)/250; x = 2*cos(2*pi*10*t);
rng(1); [p_row, f_row] = phase_est(x, 250, 10, 4, 2);
rng(1); [p_col, f_col] = phase_est(x', 250, 10, 4, 2);
tc.verifyEqual(p_col, p_row); tc.verifyEqual(f_col, f_row);
tc.verifyError(@() phase_est([x; x], 250, 10, 4, 2), 'phase_est:signal');
tc.assumeTrue(eeg_read_bdf_available(), 'the BDF reader (third_party/eeg-read-bdf) is not on the path');
% emg_onset takes one channel; emg_trials_from_bdf with a vector emg_ch detects the onset
% on the first one
rng(0);
emg = randn(1, 8000) .* (1 + 9*((1:8000) > 5000));
tc.verifyError(@() emg_onset([emg; emg], 1000, 20), 'emg_onset:channels');
tc.verifyEqual(evalc_quiet(@() emg_onset(emg', 1000, 20)), evalc_quiet(@() emg_onset(emg, 1000, 20)));
p = oset_ref.paths(); f = fullfile(p.inputs, 'emg_trial_%d.bdf');
[~, emg2, fs, onset2] = evalc_quiet(@() emg_trials_from_bdf(2, 4, [5 1], 2, f));
[~, ~, ~, onset1] = evalc_quiet(@() emg_trials_from_bdf(2, 4, 5, 2, f));
tc.verifySize(emg2{1}, [2 6*fs]);
tc.verifyEqual(onset2, onset1);
% a trial with a NaN onset (from emg_onset) is skipped with a warning; none left: error
rng(4);
a = randn(1, 6000); b = randn(1, 6000); c = randn(1, 6000);
tc.verifyWarning(@() emg_quantification({a, b, c}, 1000, [2000 NaN 1800], 1), 'emg_quantification:nanOnset');
w = warning('off', 'emg_quantification:nanOnset');
[q3, s3, e3, t3] = emg_quantification({a, b, c}, 1000, [2000 NaN 1800], 1);
tc.verifyError(@() emg_quantification({a}, 1000, NaN, 1), 'emg_quantification:noOnset');
warning(w);
[q2, s2, e2, t2] = emg_quantification({a, c}, 1000, [2000 1800], 1);
tc.verifyEqual({q3, s3, t3}, {q2, s2, t2});
tc.verifyEqual(e3([1 3]), e2); tc.verifyNumElements(e3, 3);
tr = {a(1:3000), b(1:3000), c(1:3000)};
tc.verifyWarning(@() trigger_synch(tr, 500, [1 NaN 1.1], 2, tr), 'trigger_synch:nanOnset');
w = warning('off', 'trigger_synch:nanOnset');
out3 = cell(1, 5); [out3{:}] = trigger_synch(tr, 500, [1 NaN 1.1], 2, tr);
tc.verifyError(@() trigger_synch(tr(2), 500, NaN), 'trigger_synch:noOnset');
warning(w);
out2 = cell(1, 5); [out2{:}] = trigger_synch(tr([1 3]), 500, [1 1.1], 2, tr([1 3]));
tc.verifyEqual(out3, out2);
end

function test_phase_est_tracks_a_sinusoid(tc)
rng(1);
t = (0:2499)/250;
[~, freq, amp, z] = phase_est(2*cos(2*pi*10*t), 250, 10, 4, 4);
tc.verifyEqual(median(freq(201:end-200)), 10, 'AbsTol', 0.05);
tc.verifyEqual(median(amp(201:end-200)), 2, 'RelTol', 0.05);
tc.verifyFalse(isreal(z));
end

function test_plv_and_connectivity(tc)
rng(1);
p = cumsum(randn(3, 500), 2);
P = plv_phase_seq(p);
tc.verifyEqual(diag(P), ones(3, 1), 'AbsTol', 1e-12);
tc.verifyEqual(plv_phase_seq(p(1, :), p(1, :) + 0.7), 1, 'AbsTol', 1e-12);
tc.verifyError(@() plv_phase_seq(p(1, :)), ?MException);
eeg = {randn(3, 4*2048), randn(3, 4*2048)};
eeg{1}(2, :) = eeg{1}(1, :);
w = warning('off', 'all');
C = pw_coherence(eeg, 2048, 2, [8 13], [-1 1], 'noplot');
warning(w);
tc.verifyEqual(numel(C), 2);
tc.verifyEqual(diag(C{1}), ones(3, 1), 'AbsTol', 1e-12);
tc.verifyGreaterThan(C{1}(1, 2), C{1}(1, 3));
tcp = tc_plv(eeg, 2048, 2, [8 13], [-1 1], [1 2], 2);
tc.verifyEqual(size(tcp), [1 2]);
tc.verifyTrue(all(tcp > 0 & tcp <= 1));
end

function test_tc_plv_refchan(tc)
% the reference channel of pairofint = 'all' is an input (default 6)
rng(7);
eeg = {randn(7, 4*256), randn(7, 4*256)};
rng(2); tcp_default = tc_plv(eeg, 256, 2, [8 13], [-1 1], 'all', 2);
rng(2); tcp_6 = tc_plv(eeg, 256, 2, [8 13], [-1 1], 'all', 2, 6);
rng(2); tcp_old_call = tc_plv(eeg, 256, 2, [8 13], [-1 1], 'all', 2, []);
rng(2); tcp_1 = tc_plv(eeg, 256, 2, [8 13], [-1 1], 'all', 2, 1);
tc.verifyEqual(tcp_6, tcp_default);
tc.verifyEqual(tcp_old_call, tcp_default);
tc.verifySize(tcp_1, [7 2]);
tc.verifyEqual(tcp_default(6, :), ones(1, 2), 'AbsTol', 1e-12); % the reference with itself
tc.verifyEqual(tcp_1(1, :), ones(1, 2), 'AbsTol', 1e-12);
tc.verifyGreaterThan(max(abs(tcp_1(:) - tcp_default(:))), 0.01);
for bad = {0, 8, 2.5, [1 2], true}
    tc.verifyError(@() tc_plv(eeg, 256, 2, [8 13], [-1 1], 'all', 2, bad{1}), 'tc_plv:refchan');
end
end

function test_trigger_synch_and_tf_map(tc)
rng(3);
trials = {randn(1, 2000), randn(1, 2000), randn(1, 2000)}; % 4 s: the synchronized trials are whole
[ens, ~, trig, ~, semg] = trigger_synch(trials, 500, [1 1.2 1.1], 2, trials);
tc.verifyEqual(trig, 1);
tc.verifyEqual(size(ens), [3 1500]);
tc.verifyEqual(numel(semg), 3);
tc.verifyEqual(ens(2, :), trials{2}(101:1600));
[tf, ~, ~, ~, f] = trigger_avg_tf_erp(trials, 500, [1 1.2 1.1], 2, 'NBCH', []);
tc.verifyEqual(size(tf), [40 1500]);
tc.verifyEqual(f, 1:40);
tc.verifyError(@() trigger_avg_tf_erp(trials, 500, [1 1.2 1.1], 2, 'FFT', []), ?MException);
end

% window lengths in seconds, STFT power, CWT (analytic Morlet filterbank)
function x = burst58(fs, f, T, c, s)
% tone of f Hz with a Gaussian amplitude burst (x5 at c seconds), sampled at fs
if nargin < 3, T = 6; c = 3.5; s = 0.3; end
t = (0:round(T*fs)-1)/fs;
x = (1 + 4*exp(-((t - c)/s).^2/2)) .* cos(2*pi*f*t);
end

function test_item58_defaults_at_2048_hz_are_the_former_sample_counts(tc)
fs = 2048;
rng(58);
trials = {randn(1, 5*2048), randn(1, 5*2048), randn(1, 5*2048)};
onset = [1 1.2 1.1];
% trigger_avg_erp: the former 500-sample smoothing, bitwise
ens = trigger_synch(trials, fs, onset, 2, {});
env = mean(bp_filter_complex_ma(ens, 10/fs, 4/fs, 5).^2, 1);
tc.verifyEqual(trigger_avg_erp(trials, fs, 'alpha', onset, 2, []), baseline_sliding_window_twice(env, 500, 500, 'mn'));
% emg_quantification: the former 20/40 and 200/200 samples, bitwise
[b, a] = ellip(2, 0.1, 50, [1 30]/(fs/2), 'bandpass');
on = [3000 3500 3200];
synch = zeros(3, 3000 + 2048);
for k = 1:3
    p = trials{k} - baseline_sliding_window_twice(filtfilt(b, a, trials{k}), 20, 40, 'mn');
    synch(k, :) = p(on(k) - 2999 : on(k) + 2048);
end
tc.verifyEqual(emg_quantification(trials, fs, on, 1), baseline_sliding_window_twice(mean(abs(synch), 1), 200, 200, 'mn'));
% trigger_avg_tf_erp 'STFT': Hamming 1024, overlap 1020, 2048-point DFT (power average)
[tf, ~, ~, t, f] = trigger_avg_tf_erp(trials, fs, onset, 2, 'STFT', []);
P = 0;
for k = 1:3
    [S, f0, t0] = spectrogram(ens(k, :), hamming(1024), 1020, 2048, fs);
    P = P + abs(S).^2;
end
tc.verifyEqual(tf, P/3);
tc.verifyEqual([t(:); f(:)], [t0(:); f0(:)]);
end

function test_item58_windows_cover_the_same_duration_at_256_hz(tc)
% trigger_avg_erp at 256 Hz agrees with the 2048-Hz result at the same times (the former
% 500 samples smoothed over 1.95 s at 256 Hz: 52 % of the peak off)
[e2, ~, ~, t2] = trigger_avg_erp({burst58(2048, 10), burst58(2048, 10)}, 2048, 'alpha', [2 2], 3, []);
[e1, ~, ~, t1] = trigger_avg_erp({burst58(256, 10), burst58(256, 10)}, 256, 'alpha', [2 2], 3, []);
tc.verifyLessThan(max(abs(e1 - interp1(t2, e2, t1))), 0.02*max(e2));
% emg_quantification (interior; the former 200 samples: 26 % off)
[q2, ~, ~, t2] = emg_quantification({burst58(2048, 100), burst58(2048, 100)}, 2048, [4096 4096], 3);
[q1, ~, ~, t1] = emg_quantification({burst58(256, 100), burst58(256, 100)}, 256, [512 512], 3);
inner = t1 > 0.5 & t1 < t1(end) - 0.5;
d = abs(q1 - interp1(t2, q2, t1));
tc.verifyLessThan(max(d(inner)), 0.03*max(q2));
% STFT: a 0.5-s window (first center 0.25 s) and a 1-Hz DFT step at 256 Hz
[~, ~, ~, t, f] = trigger_avg_tf_erp({burst58(256, 10), burst58(256, 10)}, 256, [2 2], 3, 'STFT', []);
tc.verifyEqual([t(1) t(2) - t(1)], [0.25 1/256]);
tc.verifyEqual(diff(f), ones(numel(f) - 1, 1), 'AbsTol', 1e-12);
% explicit windows (seconds): the sample counts round(w*fs)
x = {burst58(256, 10), burst58(256, 10)};
tc.verifyEqual(trigger_avg_erp(x, 256, 'alpha', [2 2], 3, [], [63 63]/256), trigger_avg_erp(x, 256, 'alpha', [2 2], 3, []));
end

function test_item58_stft_averages_the_power_of_non_phase_locked_bursts(tc)
fs = 256;
rng(7);
t = (0:round(4*fs)-1)/fs;
env = exp(-((t - 2.5)/0.2).^2/2);
trials = cell(1, 40);
for k = 1:40
    trials{k} = env .* cos(2*pi*20*t + 2*pi*rand);
end
[tf, ~, ~, tv, fv] = trigger_avg_tf_erp(trials, fs, ones(1, 40), 3, 'STFT', []);
tc.verifyTrue(isreal(tf) && all(tf(:) >= 0));
[~, idx] = max(tf(:));
[i, j] = ind2sub(size(tf), idx);
tc.verifyEqual(fv(i), 20);
tc.verifyLessThan(abs(tv(j) - 2.5), 0.05); % the burst center (equal onsets: trial time)
% the former complex average (the evoked map) nearly cancels the burst
ens = trigger_synch(trials, fs, ones(1, 40), 3, {});
S = 0;
for k = 1:40
    S = S + spectrogram(ens(k, :), hamming(128), 127, 256, fs);
end
S = S/40;
tc.verifyEqual(size(S), size(tf));
tc.verifyLessThan(max(abs(S(:)).^2), 0.1*max(tf(:)));
end

function test_item58_cwt_tone_burst_peak_and_amplitude(tc)
fs = 256;
t = (0:round(6*fs)-1)/fs;
x = 3*exp(-((t - 3)/0.5).^2/2) .* cos(2*pi*12*t);
[tf, ~, ~, tv, fv] = trigger_avg_tf_erp({x, x}, fs, [1 1], 4, 'CWT', []);
tc.verifyEqual(size(tf), [numel(fv) numel(tv)]);
tc.verifyTrue(isreal(tf));
tc.verifyEqual(fv(1), 1);
tc.verifyLessThanOrEqual(fv(end), 40);
tc.verifyEqual(diff(log2(fv)), 0.1*ones(numel(fv) - 1, 1), 'AbsTol', 1e-12); % 10 voices per octave
[~, idx] = max(tf(:));
[i, j] = ind2sub(size(tf), idx);
tc.verifyLessThanOrEqual(abs(log2(fv(i)/12)), 0.05);
tc.verifyLessThan(abs(tv(j) - 3), 0.02); % the burst center (equal onsets: trial time)
% L1 normalization: a steady tone of amplitude A at a center frequency gives |W|^2 = A^2
y = 2*cos(2*pi*16*t);
tf = trigger_avg_tf_erp({y}, fs, 1, 4, 'CWT', [], [], [], [], [], [16 32], 1);
tc.verifyEqual(tf(1, round(2*fs) + 1), 4, 'AbsTol', 1e-6);
[~, ~, ~, ~, fv] = trigger_avg_tf_erp({y}, fs, 1, 4, 'CWT', [], [], [], [], [], [2 40], 4);
tc.verifyEqual(numel(fv), 18);
end

function test_item58_input_checks(tc)
x = {burst58(256, 10), burst58(256, 10)};
tc.verifyError(@() trigger_avg_erp(x, 256, 'alpha', [2 2], 3, [], 0.001), 'trigger_avg_erp:shortWindow');
tc.verifyError(@() trigger_avg_erp(x, 256, 'alpha', [2 2], 3, [], [0.1 Inf]), 'trigger_avg_erp:badWindow');
tc.verifyError(@() emg_quantification(x, 256, [512 512], 1, -0.1), 'emg_quantification:badWindow');
tc.verifyError(@() emg_quantification(x, 256, [512 512], 1, [], 0.002), 'emg_quantification:shortWindow');
tc.verifyError(@() trigger_avg_tf_erp(x, 256, [2 2], 3, 'STFT', [], 0.001), 'trigger_avg_tf_erp:shortWindow');
tc.verifyError(@() trigger_avg_tf_erp(x, 256, [2 2], 3, 'STFT', [], 0.5, 0.5), 'trigger_avg_tf_erp:badOverlap');
tc.verifyError(@() trigger_avg_tf_erp(x, 256, [2 2], 3, 'STFT', [], [], [], 0), 'trigger_avg_tf_erp:badFreqStep');
tc.verifyError(@() trigger_avg_tf_erp(x, 256, [2 2], 3, 'CWT', [], [], [], [], [], [1 200]), 'trigger_avg_tf_erp:badFreqLimits');
tc.verifyError(@() trigger_avg_tf_erp(x, 256, [2 2], 3, 'CWT', [], [], [], [], [], [], 2.5), 'trigger_avg_tf_erp:badVoices');
% a trial shorter than the STFT window: a clear error (spectrogram failed)
try
    trigger_avg_tf_erp(x, 256, [0.1 0.1], 0.25, 'STFT', []);
    tc.verifyFail('no error');
catch err
    tc.verifyEqual(err.identifier, 'trigger_avg_tf_erp:shortTrial');
    tc.verifyEqual(err.message, 'the synchronized trials (90 samples) are shorter than the STFT window (128 samples)');
end
try
    trigger_avg_erp(x, 256, 'alpha', [2 2], 3, [], 0.001);
catch err
    tc.verifyEqual(err.message, 'baseline_windows is shorter than one sample at fs = 256 Hz');
end
% cwt_freq_limits above fs/2 is only an error for 'CWT'
tc.verifyEqual(size(trigger_avg_tf_erp(x, 64, [1 1], 1, 'STFT', []), 1), 33);
end

function test_task_separator(tc)
folder = tempname; mkdir(folder);
old = cd(folder);
cleanup = onCleanup(@() cd(old));
data = {struct('dataname', 'rest.bdf', 'x', 0:2), struct('dataname', 'grip.bdf', 'x', 1:3)}; %#ok<NASGU>
save('session.mat', 'data');
names = evalc_quiet(@() task_separator('session'));
tc.verifyEqual(names, {'data_rest', 'data_grip'});
s = load('data_grip.mat');
tc.verifyEqual(s.task.x, 1:3);
tc.verifyTrue(isfile('session-filenames.mat'));
end

function test_item117_time_vec_common_with_the_onset_at_trigger_time_sec(tc)
% time_vec was the sample numbers of the last trial / fs (51:1550 here)
rng(3);
trials = {randn(1, 2000), randn(1, 2000), randn(1, 2000)}; % 4 s: the synchronized trials are whole
[ens, ~, trig, tv] = trigger_synch(trials, 500, [1 1.2 1.1], 2, []);
tc.verifyEqual(tv, (1:1500)/500);
tc.verifySize(tv, [1 size(ens, 2)]);
tc.verifyEqual(tv(round(trig*500)), trig); % the onsets sit at trigger_time_sec
[~, ~, ~, tv2] = trigger_synch(trials([2 3 1]), 500, [1.2 1.1 1], 2, []);
tc.verifyEqual(tv2, tv); % independent of the trial order
[~, ~, ~, tv3] = trigger_avg_erp(trials, 500, 'alpha', [1 1.2 1.1], 2, []);
tc.verifyEqual(tv3, tv);
[~, ~, ~, tv4] = trigger_avg_tf_erp(trials, 500, [1 1.2 1.1], 2, 'NBCH', []);
tc.verifyEqual(tv4, tv);
end

function test_item120_phase_est_scale_invariant(tc)
% the dither was absolute (1e-4): at a scale of 1e-5 the amplitude was 13 times too large
t = (0:2499)/250;
x = cos(2*pi*10*t) + 0.3*cos(2*pi*3*t);
rng(1); [p1, f1, a1] = phase_est(x, 250, 10, 4, 5);
rng(1); [q1, g1, b1] = phase_est_tfp(x, 250, 10, 4, [], [], [], 5);
for c = [1e-5 1e3]
    rng(1); [p, f, a] = phase_est(c*x, 250, 10, 4, 5);
    tc.verifyEqual(a/c, a1, 'RelTol', 1e-8);
    tc.verifyEqual(p, p1, 'AbsTol', 1e-8);
    tc.verifyEqual(f, f1, 'AbsTol', 1e-6);
    rng(1); [q, g, b] = phase_est_tfp(c*x, 250, 10, 4, [], [], [], 5);
    tc.verifyEqual(b/c, b1, 'RelTol', 1e-8);
    tc.verifyEqual(q, q1, 'AbsTol', 1e-8);
    tc.verifyEqual(g, g1, 'AbsTol', 1e-6);
end
rng(1); [p0, f0, a0] = phase_est(zeros(1, 500), 250, 10, 4, 2); % all-zero band signal: no dither
tc.verifyFalse(any(p0) || any(f0) || any(a0));
end

function test_item121_pw_coherence_bias_and_band_bins(tc)
% two Welch segments per step and the mean over all the bins (about 0.54 for
% independent noise, 0.80 for a coherent in-band sinusoid)
fs = 512; n = 6*fs; t = (0:n-1)/fs;
rng(121);
white = cell(1, 5); coherent = white; leak = white;
oob = sum(cos(2*pi*(45.3:12.7:250)'*t), 1); % outside [12, 32]
for k = 1:5
    white{k} = randn(2, n);
    s = sin(2*pi*20*t + 2*pi*rand);
    coherent{k} = [s; s] + 0.1*white{k};
    leak{k} = [10*oob; 10*oob] + white{k};
end
msc = @(C) mean(cellfun(@(c) c(1, 2), C));
w = warning('off', 'all');
% K = 9 segments of 0.2 s with 50% overlap in each 1-s step: about 1/K for (almost) white band
% signals, higher for the narrow default band (correlated segments), far below 0.5
K = floor((513 - 51)/(102 - 51));
tc.verifyEqual(K, 9);
wide = msc(pw_coherence(white, fs, 3, [20 230], [-2 2], 'noplot'));
tc.verifyGreaterThan(wide, 0.7/K); tc.verifyLessThan(wide, 1.5/K);
base = msc(pw_coherence(white, fs, 3, [12 32], [-2 2], 'noplot'));
tc.verifyGreaterThan(base, 0.7/K); tc.verifyLessThan(base, 0.3);
tc.verifyGreaterThan(msc(pw_coherence(coherent, fs, 3, [18 22], [-2 2], 'noplot')), 0.99);
% strong coherent components outside freq_rng do not enter the band average
tc.verifyEqual(msc(pw_coherence(leak, fs, 3, [12 32], [-2 2], 'noplot')), base, 'AbsTol', 0.01);
% fewer segments, more bias: seg_len and overlap are inputs
two = msc(pw_coherence(white, fs, 3, [12 32], [-2 2], 'noplot', 0.5, 0));
tc.verifyGreaterThan(two, base + 0.1);
tc.verifyError(@() pw_coherence(white, fs, 3, [20.1 20.2], [-2 2], 'noplot', 0.2, 0.5), 'pw_coherence:noBins');
tc.verifyError(@() pw_coherence(white, fs, 3, [12 32], [-2 2], 'noplot', 0.2, 1), 'pw_coherence:overlap');
tc.verifyError(@() pw_coherence(white, fs, 3, [12 32], [-2 2], 'noplot', 2, 0.5), 'pw_coherence:segLen');
warning(w);
end

function test_sig_trend_needs_three_samples(tc)
% audit 07-09 (v5.1.0): the help said two samples; a two-sample input stopped inside findpeaks
tc.verifyError(@() sig_trend([1 2]), 'sig_trend:length');
[tr, loc] = sig_trend([1 3 2]);
tc.verifyEmpty(tr); tc.verifyEmpty(loc);
[tr, loc] = sig_trend([1 3 2 4]');
tc.verifyEqual(tr(:)', 2.5); tc.verifyEqual(loc(:)', 3);
end
