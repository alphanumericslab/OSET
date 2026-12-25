function tests = test_ecg_delineation_helpers
% RR interval cleaning, QT/RR prior, PPG fiducials and interval features, trimmed filter and matched-filter detector
tests = functiontests(localfunctions);
end

function test_hr_smoother_conditional_z_score_replaces_outliers(tc)
r = cumsum(200 * ones(60, 1)); r(31) = r(31) + 120;
rr = hr_smoother_conditional_z_score(r);
tc.verifySize(rr, [59 1]); tc.verifyEqual(rr, 200 * ones(59, 1), 'AbsTol', 1e-9);
% open issue 16: three inputs (default max_lag), empty arguments, row vectors (row output)
tc.verifyEqual(hr_smoother_conditional_z_score(r, 0.5, 0.4), hr_smoother_conditional_z_score(r, 0.5, 0.4, 20));
tc.verifyEqual(hr_smoother_conditional_z_score(r, [], [], []), rr);
tc.verifyEqual(hr_smoother_conditional_z_score(r.'), rr.');
tc.verifyEqual(hr_smoother_conditional_z_score([zeros(59, 1), diff(r)]), rr); % [start, end] pairs
tc.verifyError(@() hr_smoother_conditional_z_score(ones(3, 3)), 'hr_smoother_conditional_z_score:input');
end

function test_trimmed_filter_modes(tc)
x = [5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7];
tc.verifyEqual(trimmed_filter(x, 'trmean', 5, 2), trimmed_filter(x, 'median', 5));
y = trimmed_filter(x, 'max', 3); tc.verifyEqual(y(6), 17);
y = trimmed_filter(x, 'min', 3); tc.verifyEqual(y(7), -1);
tc.verifyEqual(trimmed_filter(ones(1, 9), 'mean', 4), ones(1, 9), 'AbsTol', 1e-15);
tc.verifyError(@() trimmed_filter(x, 'mode', 3), ?MException);
% weighted median: the weights can be a row or a column (a column gave wrong values);
% a unit weight on the middle sorted sample is the median
tc.verifyEqual(trimmed_filter(x, 'wmedian', 3, 0, [0 1 0]), trimmed_filter(x, 'median', 3));
tc.verifyEqual(trimmed_filter(x, 'wmedian', 3, 0, [0 1 0]'), trimmed_filter(x, 'median', 3));
try, trimmed_filter(x, 'wmedian', 3); tc.verifyFail('no error'); catch err, tc.verifySubstring(err.message, 'weights'); end
try, trimmed_filter(x, 'trmean', 4, 2); tc.verifyFail('no error'); catch err, tc.verifySubstring(err.message, 'alpha'); end
end

function test_matched_filter_detector_finds_beats(tc)
fs = 250;
[x, r] = ecg_like(fs, 20, 1.25);
[corrected, ~, idx] = peak_det_matched_filter_pwr_env(x, hanning(9)', 'median', 10, 5, 20, 1.25, fs, 'NON-CAUSAL');
tc.verifyNumElements(idx, numel(r)); tc.verifyLessThanOrEqual(max(abs(idx - r)), 2);
tc.verifyEqual(corrected, fs / 1.25 * ones(size(corrected)), 'AbsTol', 2);
end

function test_ppg_fiducials_follow_the_pulse(tc)
fs = 250;
beats = cumsum(0.8 * fs * ones(1, 60));
t = 1 : beats(end) + fs; x = zeros(size(t));
for b = beats
    x = x + exp(-0.5 * ((t - b - 0.22*fs) / (0.05*fs)).^2) + 0.45 * exp(-0.5 * ((t - b - 0.47*fs) / (0.06*fs)).^2);
end
[pos, flag] = fiducial_det_ppg(x, beats, fs);
tc.verifyEqual(flag.status, 'succeeded');
tc.verifyEqual(median((pos.sys_peak - pos.R) / fs, 'omitnan'), 0.22, 'AbsTol', 0.04);
few = fiducial_det_ppg(x, beats(1:2), fs);
tc.verifyTrue(all(isnan(few.sys_peak)));
end

function test_ppg_notch_and_diastolic_peak_on_the_pulse_wave(tc)
% the notch and the diastolic peak were the extrema of high-passed copies of the PPG: on the synthetic
% pulse of example_ppg_fiducials the notch was 6 samples (24 ms) early and the diastolic peak 7 samples
% (28 ms) late; they are now refined on the PPG without high-pass (within two samples, 8 ms, of the true extrema)
fs = 250;
beats = fix(fs + 1 + cumsum(0.9 * fs * ones(1, 20) + 10 * sin(0 : 19))); % 1-based: the Python beats + 1
shapes = [0.35 0.06 0.4 0.6 0.08; 0.22 0.05 0.45 0.47 0.06; 0.30 0.06 0.3 0.55 0.07];
for s = 1 : size(shapes, 1)
    sh = shapes(s, :);
    t = 1 : fix(beats(end) - 1 + 1.5 * fs); x = zeros(size(t));
    for b = beats
        x = x + exp(-0.5 * ((t - b - sh(1)*fs) / (sh(2)*fs)).^2) + sh(3) * exp(-0.5 * ((t - b - sh(4)*fs) / (sh(5)*fs)).^2);
    end
    pos = fiducial_det_ppg(x, beats, fs);
    n_ok = 0;
    for k = 1 : numel(beats)
        b = beats(k); dn = pos.d_notch(k); dp = pos.dias_peak(k);
        if isnan(dn) || isnan(dp), continue; end
        [~, j] = max(x(b : b + fix(0.5*fs) - 1)); i_sys = b + j - 1;
        [~, j] = min(x(i_sys : b + fix(sh(4)*fs) - 1)); i_n = i_sys + j - 1;
        [~, j] = max(x(i_n : b + fix(0.8*fs) - 1)); i_d = i_n + j - 1;
        tc.verifyLessThanOrEqual(abs(dn - i_n), 2); % 8 ms: the shift of the 8 Hz low-pass
        tc.verifyLessThanOrEqual(abs(dp - i_d), 2);
        n_ok = n_ok + 1;
    end
    tc.verifyGreaterThanOrEqual(n_ok, 15);
end
end

function test_ppg_post_processing_offset(tc)
% matlab_issues item 119: the median u-peak-to-systolic-peak distance omits the NaN of the last
% beat; it was NaN, so the offset max(0, 0.1*fs - median) of the post-processing was always 0
fs = 250;
p = oset_ref.paths();
x = load(fullfile(p.inputs, 'ppg_250.mat')); x = x.data;
r = load(fullfile(p.inputs, 'ppg_rpeaks.mat')); r = r.data;
raw = fiducial_det_ppg(x, r, fs);
post = fiducial_det_ppg(x, r, fs, 1);
dur = raw.sys_peak(:) - raw.u_peak(:);
tc.verifyTrue(isnan(dur(end)));
shift = max(0, 0.1*fs - median(dur, 'omitnan'));
tc.verifyGreaterThan(shift, 0); % this record: the median distance is below 0.1 s
d = hr_smoother_conditional_z_score([zeros(length(dur), 1), dur + shift], 0.20, 0.15, 180);
bad = abs(d - movmedian(d, [120, 120]))/median(d) > 0.1;
d(bad) = median(d);
tc.verifyEqual(post.u_peak, raw.sys_peak(:)' - round(d(:)' - shift));
end

function test_ppg_filter_cut_offs_in_hz(tc)
% matlab_issues item 201: the cut-offs were passed as 2*f/fs to lp_filter_zero_phase (which takes
% f/fs), doubling them; f_hp is now the first value of 0.5:0.1:1.5 Hz meeting the documented test
% with the stated cut-offs, and the systolic peak of the synthetic pulse (R + 0.22 s) is found
fs = 250;
p = oset_ref.paths();
x = load(fullfile(p.inputs, 'ppg_250.mat')); x = x.data;
r = load(fullfile(p.inputs, 'ppg_rpeaks.mat')); r = r.data;
pos = fiducial_det_ppg(x, r, fs);
f_hp = pos.f_hp;
tc.verifyTrue(f_hp > 0.5 && f_hp < 1.5);
tc.verifyLessThan(f_hp_power_ratio(x, fs, f_hp), 0.25);
tc.verifyGreaterThanOrEqual(f_hp_power_ratio(x, fs, f_hp - 0.1), 0.25);
tc.verifyEqual(median(pos.sys_peak - pos.R, 'omitnan') / fs, 0.22, 'AbsTol', 1/fs + 1e-12);
end

function ratio = f_hp_power_ratio(x, fs, f_hp)
% Welch power below 2 Hz over power below 5 Hz after the documented pre-processing
% (8 Hz low-pass, high-pass by subtracting a low-pass at f_hp Hz; cut-offs in Hz / fs)
x = x(:);
ppg = x - movmean(movmedian(x, [floor(2*fs), floor(2*fs)]), [floor(fs), floor(fs)]);
den = lp_filter_zero_phase(ppg', 8/fs);
den = den - lp_filter_zero_phase(den, f_hp/fs);
den = den(:) ./ movstd(den(:), [floor(5*fs), floor(5*fs)]);
[a, b] = pwelch(den, round(4*fs), round(2*fs), round(4*fs), fs);
ratio = sum(a(b <= 2)) / sum(a(b <= 5));
end

function test_ppg_interval_features(tc)
% ppg_interval_features (from Sajjad Karimi's ppg_feature_extraction, staging branch)
fs = 250;
beats = cumsum(0.8 * fs * ones(1, 60));
t = 1 : beats(end) + fs; x = zeros(size(t));
for b = beats
    x = x + exp(-0.5 * ((t - b - 0.22*fs) / (0.05*fs)).^2) + 0.45 * exp(-0.5 * ((t - b - 0.47*fs) / (0.06*fs)).^2);
end
[f, info, pos] = ppg_interval_features(x, beats, fs);
tc.verifySize(f, [1 12]); tc.verifyEqual(numel(info.names), 12); tc.verifyEqual(info.units{1}, 'ms');
tc.verifyEqual(pos, fiducial_det_ppg(x, beats, fs));
% Regular pulses: pulse interval = RR (800 ms), no variability; systole + diastole = pulse interval
tc.verifyEqual(f(4), 800, 'AbsTol', 1000/fs); tc.verifyLessThanOrEqual(f([8 12]), 1000/fs); % to one sample (item 201 cut-offs)
tc.verifyEqual(f(2) + f(3), f(4), 'AbsTol', 0.1); % beat sets differ by one interval
tc.verifyGreaterThan(f(1), 0); tc.verifyLessThan(f(1), f(2));
% Real record with an excluded beat (NaN fiducials): statistics over the available intervals,
% RMSSD without differences across the missing beat
p = oset_ref.paths();
x = load(fullfile(p.inputs, 'ppg_250.mat')); x = x.data;
r = load(fullfile(p.inputs, 'ppg_rpeaks.mat')); r = r.data;
[f, ~, pos] = ppg_interval_features(x, r, fs, 1);
pi_ms = diff(pos.onset) * 1000 / fs;
tc.verifyTrue(any(isnan(pi_ms)));
tc.verifyEqual(f(4), mean(pi_ms, 'omitnan'), 'RelTol', 1e-12);
tc.verifyEqual(f(12), std(pi_ms, 'omitnan'), 'RelTol', 1e-12);
tc.verifyEqual(f(8), sqrt(mean(diff(pi_ms).^2, 'omitnan')), 'RelTol', 1e-12);
% Fewer than 3 R-peaks: no fiducial point, every feature NaN
tc.verifyTrue(all(isnan(ppg_interval_features(x, r(1:2), fs))));
end

function test_qt_rr_prior_two_clusters(tc)
fs = 500; nb = 60;
R = 251 + cumsum(400 * ones(1, nb));
t = 1 : R(end) + 250; ecg = zeros(size(t));
for k = R
    tau = (t - k) / fs;
    ecg = ecg + exp(-tau.^2 / (2*0.01^2)) + 0.3 * exp(-(tau - 0.22).^2 / (2*0.04^2));
end
q = 0.9 * ones(nb, 1); rr = 400 * ones(nb, 1);
clus = [(1 : nb-2)', 1 + mod(0 : nb-3, 2)'];
prior = compute_qt_rr_prior(ecg, R, R - 20, R + 20, q, rr, rr, clus, [1 2], fs, 10);
tc.verifyEqual([prior.cluster_id], [1 2]);
for c = 1 : 2
    tc.verifyGreaterThanOrEqual(prior(c).num_beats, 3);
    tc.verifyGreaterThan(prior(c).median_QT, 250); tc.verifyLessThan(prior(c).median_QT, 450);
    tc.verifyEqual(prior(c).median_RR, 800);
end
end

function test_matched_filter_non_causal_envelope_is_real_at_the_borders(tc)
% matlab_issues item 64: the filtfilt border extension made the smoothed power negative
x = zeros(1, 1000); x(6) = 1; x(101 : 200 : end) = 1;
[~, ~, ~, env] = peak_det_matched_filter_pwr_env(x, hanning(9)', 'median', 10, 5, 20, 1.0, 200.0, 'NON-CAUSAL');
tc.verifyTrue(isreal(env)); tc.verifyGreaterThanOrEqual(min(env), 0);
end
