function tests = test_resp_est_ecg
% Unit tests of resp_est_ecg (mirroring python/tests/unit/test_resp_est_ecg.py): the respiration of a synthetic ECG
% whose R-wave amplitude is modulated at a known rate, the output time grid and normalization, irregular and
% repeated R-peaks, a real multi-lead record (ecg_0009: the leads give the same respiratory rate), vectors of any
% orientation, an ECG without modulation, and input validation.
tests = functiontests(localfunctions);
end

function [ecg, peaks] = synthetic_ecg(rr, fs, dur_s)
% ECG-like train of R waves (10 ms wide) at the beat times of the RR series, amplitude 1 + 0.2 sin(2 pi 0.25 t)
t = 0 : 1/fs : dur_s - 1/fs;
centers = 0.5 + [0, cumsum(rr)];
peaks = round(centers(centers < dur_s - 0.5)*fs) + 1;
ecg = zeros(size(t));
for c = (peaks - 1)/fs
    ecg = ecg + (1 + 0.2*sin(2*pi*0.25*c))*exp(-(t - c).^2/(2*0.01^2));
end
end

function test_known_respiration(tc)
fs = 250;
[ecg, peaks] = synthetic_ecg(0.8*ones(1, 200), fs, 120);
[resp, time] = resp_est_ecg(ecg, fs, peaks);
tc.verifySize(resp, [1 1200]);
tc.verifyEqual(time, (0 : 1199)/10, 'AbsTol', 1e-12);
ref = sin(2*pi*0.25*time);
r = corrcoef(resp(51 : end - 50), ref(51 : end - 50));
tc.verifyGreaterThan(r(1, 2), 0.99);
% zero mean and unit variance between the first and last R-peaks
inside = time >= (peaks(1) - 1)/fs & time <= (peaks(end) - 1)/fs;
tc.verifyLessThan(abs(mean(resp(inside))), 1e-12);
tc.verifyEqual(std(resp(inside), 1), 1, 'AbsTol', 1e-12);
% the scale of the ECG and the depth of the modulation do not change the normalized output
resp2 = resp_est_ecg(3*ecg, fs, peaks);
tc.verifyEqual(resp2, resp, 'AbsTol', 1e-9);
end

function test_irregular_beats_and_other_rates(tc)
% RR intervals of 0.8 s modulated by +-10 % (respiratory sinus arrhythmia)
fs = 360.5;
rr = 0.8*(1 + 0.1*sin(2*pi*0.25*0.8*(0 : 199)));
[ecg, peaks] = synthetic_ecg(rr, fs, 120);
[resp, time] = resp_est_ecg(ecg, fs, peaks, [0.1 0.5], 8, 2);
tc.verifyEqual(time(2), 1/8, 'AbsTol', 1e-12);
tc.verifyTrue(time(end) <= (numel(ecg) - 1)/fs && (numel(ecg) - 1)/fs < time(end) + 1/8);
ref = sin(2*pi*0.25*time);
r = corrcoef(resp(41 : end - 40), ref(41 : end - 40));
tc.verifyGreaterThan(r(1, 2), 0.97);
end

function test_peak_order_duplicates_and_orientation(tc)
fs = 250;
[ecg, peaks] = synthetic_ecg(0.8*ones(1, 200), fs, 60);
resp = resp_est_ecg(ecg, fs, peaks);
tc.verifyEqual(resp_est_ecg(ecg, fs, [fliplr(peaks), peaks(1 : 5)]), resp);
[out, time] = resp_est_ecg(ecg', fs, peaks');
tc.verifySize(out, [1 numel(resp)]);
tc.verifySize(time, [1 numel(resp)]);
tc.verifyEqual(out, resp);
end

function test_leads_of_a_real_record_agree(tc)
% ecg_0009 (PTB, 1000 Hz): the respiration of leads I, II and V1 has its spectral peak at the same frequency
rec = load('ecg_0009.mat');
fs = rec.fs;
x = double(rec.data([1 2 7], :));
x = x - lp_filter_zero_phase(x, 0.5/fs);
[~, peaks] = peak_det_local_search(x(2, :), 1.2/fs, 1, 2);
peak_freq = zeros(1, 3);
for k = 1 : 3
    [resp, time] = resp_est_ecg(x(k, :), fs, peaks);
    spectrum = abs(fft(resp)).^2;
    [~, i] = max(spectrum(1 : floor(numel(resp)/2) + 1));
    peak_freq(k) = (i - 1)/(numel(resp)*time(2));
end
tc.verifyLessThan(max(peak_freq) - min(peak_freq), 0.02);
tc.verifyTrue(peak_freq(1) > 0.2 && peak_freq(1) < 0.45);  % 0.33 Hz: 20 breaths/min
end

function test_no_modulation_is_nan(tc)
% one impulse of the same amplitude per second: no respiration, whatever the unit of the ECG
peaks = 51 : 100 : 12000;
ecg = zeros(1, 12000);
for amplitude = [1e-6 0.1 1 1000 1.1e7]
    ecg(peaks) = amplitude;
    [resp, time] = tc.verifyWarning(@() resp_est_ecg(ecg, 100, peaks), 'resp_est_ecg:no_modulation');
    tc.verifySize(resp, [1 1200]);
    tc.verifySize(time, [1 1200]);
    tc.verifyTrue(all(isnan(resp)));
end
% amplitudes that differ by one rounding error only
ecg(peaks) = 0.1;
ecg(peaks(1 : 3 : end)) = 0.1 + eps(0.1);
tc.verifyTrue(all(isnan(tc.verifyWarning(@() resp_est_ecg(ecg, 100, peaks), 'resp_est_ecg:no_modulation'))));
% the breath detection does not accept it, and the fusion rejects the channel
tc.verifyError(@() resp_features(resp, 10, 3), 'resp_features:nan');
modulation = sin(2*pi*0.25*(peaks - 1)/100);
ecg(peaks) = 1 + 0.2*modulation;
good = resp_est_ecg(ecg, 100, peaks);
[~, ~, channels] = resp_fusion_pca([good; resp; -good], 1);
tc.verifyEqual(channels, [1 3]);
% a small modulation is found, and the polarity of the lead only changes the sign
ecg(peaks) = 1000 + 1e-6*modulation;
tc.verifyEqual(resp_est_ecg(ecg, 100, peaks), good, 'AbsTol', 1e-5);
tc.verifyEqual(resp_est_ecg(-ecg, 100, peaks), -good, 'AbsTol', 1e-5);
end

function test_bad_inputs(tc)
fs = 250;
[ecg, peaks] = synthetic_ecg(0.8*ones(1, 200), fs, 30);
tc.verifyError(@() resp_est_ecg(ones(2, 100), fs, [10 50]), 'resp_est_ecg:input');
tc.verifyError(@() resp_est_ecg(ecg, fs, peaks(1)), 'resp_est_ecg:peaks');
tc.verifyError(@() resp_est_ecg(ecg, fs, [10, numel(ecg) + 1]), 'resp_est_ecg:peaks');
for bad = {[10.5 200 300], [10 NaN 300], [10 Inf]}
    tc.verifyError(@() resp_est_ecg(ecg, fs, bad{1}), 'resp_est_ecg:peaks');
end
tc.verifyError(@() resp_est_ecg(ecg, fs, peaks, [], 0), 'resp_est_ecg:fs');
tc.verifyError(@() resp_est_ecg(ecg, fs, peaks, [0.1 6]), 'resp_est_ecg:resp_band');
tc.verifyError(@() resp_est_ecg(ecg, fs, peaks, [0.5 0.1]), 'resp_est_ecg:resp_band');
end
