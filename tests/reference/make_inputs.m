function make_inputs()
% make_inputs - Create the shared reference input signals used by the
%   Python/MATLAB parity tests. Each input is saved as
%   tests/reference/inputs/<name>.mat with a single variable 'data'.
%
%   Run once (or when adding inputs) and commit the results. Random inputs use
%   fixed seeds so that the files are reproducible.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

here = fileparts(mfilename('fullpath'));  % tests/reference
out = fullfile(here, 'inputs');
datadir = fullfile(here, '..', '..', 'datasets', 'sample-data');
if ~exist(out, 'dir'), mkdir(out); end

% Real ECG: single-lead, fs = 1 kHz, 10 s
d = load(fullfile(datadir, 'ecg_0001.mat'));
save_input(out, 'ecg_1k', d.data(1 : 10000));

% Real multichannel (maternal + fetal) ECG: DaISy dataset, 8 x 2500, fs = 250 Hz
foetal = load(fullfile(datadir, 'fetal_ecg_0001.mat'));
ecg_mc = foetal.data;
save_input(out, 'ecg_mc_250', ecg_mc);

% R-peak impulse trains of the maternal (channel 1) and fetal (channel 8) ECG
pk_m = zeros(1, 2500); pk_m(local_peaks(ecg_mc(1, :), 1.3/250)) = 1;
pk_f = zeros(1, 2500); pk_f(local_peaks(ecg_mc(8, :), 2.3/250)) = 1;
save_input(out, 'peaks_maternal_250', pk_m);
save_input(out, 'peaks_fetal_250', pk_f);

% Random signals
rng(1);
save_input(out, 'randn_3x500', randn(3, 500));
rng(2);
save_input(out, 'randn_1x1000', randn(1, 1000));
rng(3);
x = randn(4, 800); x(:, 100) = 12; x(2, 400) = -15;
save_input(out, 'randn_outliers_4x800', x);

% Power-line contaminated signal: fs = 500 Hz, 50 Hz mains, 2 x 600
rng(4);
t = (0 : 599) / 500;
save_input(out, 'mains_2x600', [sin(2*pi*50*t) + 0.2*randn(1, 600); ...
    0.5*sin(2*pi*50*t + 1) + 0.2*randn(1, 600)]);

% ECG with power-line noise (adaptive filtering), fs = 1 kHz
t = (0 : 2999) / 1000;
save_input(out, 'ecg_mains_1k', d.data(1 : 3000) + 0.3*sin(2*pi*50*t));

% System identification pair for RLS: d = h * x + noise
rng(5);
xr = randn(1, 500);
save_input(out, 'rls_x', xr);
save_input(out, 'rls_d', filter([1 0.5 -0.3], 1, xr) + 0.01*randn(1, 500));

% Polynomial trend + noise, fs = 100 Hz
rng(6);
t = (0 : 299) / 100;
save_input(out, 'poly_trend', 1 - 2*t + 0.7*t.^2 + 0.05*randn(1, 300));

% Common-mode noise: 5 channels sharing a scaled 50 Hz + drift common signal
rng(7);
t = (0 : 999) / 500;
cm = sin(2*pi*50*t) + 0.5*t;
save_input(out, 'common_mode_5x1000', randn(5, 1000)*0.1 + (1 : 5)' * cm);

% Decimation filter (lowpass, 31 taps) and a long random input
rng(8);
save_input(out, 'fir_lp31', fir1(30, 0.25));
save_input(out, 'randn_1x997', randn(1, 997));
save_input(out, 'randn_1x2000', randn(1, 2000));

% islocalmax test signals: smooth random signal with plateaus
rng(9);
s = filter(ones(1, 10)/10, 1, randn(1, 600));
s(200 : 205) = max(s) + 0.1; % plateau
save_input(out, 'smooth_plateau_600', round(s * 1e3) / 1e3);

% ---- generic/io batch -------------------------------------------------------
% R-peak (nadir) indexes of ecg_1k (1-based)
ecg = d.data(1 : 10000);
save_input(out, 'ecg_1k_rpeaks', local_peaks(-ecg, 1.2/1000));

% AR(2) process and an ARMA observation
rng(10);
ar = filter(1, [1 -1.5 0.7], randn(1, 600));
save_input(out, 'ar2_signal', ar);
save_input(out, 'ar2_noisy', ar + 0.5*randn(1, 600));
y = ar; y([50 51 300]) = NaN;
save_input(out, 'ar2_missing', y);

% Saturated band-limited signal
rng(11);
t = (0 : 999) / 250;
s = sin(2*pi*1.3*t) + 0.6*sin(2*pi*3.1*t + 0.4);
s(s > 0.9) = 0.9; s(s < -1.0) = -1.0;
save_input(out, 'saturated_sig', s);

% Matrices
rng(12);
save_input(out, 'mat_6x3_a', randn(6, 3));
save_input(out, 'mat_6x3_b', randn(6, 3));
save_input(out, 'mat_6x2', randn(6, 2));
save_input(out, 'mat_4x4', randn(4));
save_input(out, 'mat_4x3', randn(4, 3));
M = randn(4); save_input(out, 'spd_4', M*M' + 4*eye(4));
M = randn(3); save_input(out, 'spd_3', M*M' + 3*eye(3));
C = zeros(3, 3, 5);
for k = 1 : 5
    M = randn(3); C(:, :, k) = M*M' + eye(3);
end
save_input(out, 'spd_tensor_3x3x5', C);

% Power spectra (equalizer design)
rng(13);
save_input(out, 'psd_x_256', abs(fft(randn(1, 256))).^2 / 256 + 0.01);
save_input(out, 'psd_y_256', abs(fft(filter([1 0.5], 1, randn(1, 256)))).^2 / 256 + 0.01);

% Spiky multichannel signal (outlier / frequency-domain equalizer)
rng(14);
x = randn(3, 400);
x(:, [50 200 333]) = x(:, [50 200 333]) + 15;
x(2, :) = x(2, :) + 3*sin(2*pi*0.2*(0 : 399));
save_input(out, 'spiky_3x400', x);
v = randn(1, 300); v([10 150 151]) = [9 -12 NaN];
save_input(out, 'spiky_nan_1x300', v);

% Binary and MAT v4 files
write_binary_signal(randn(3, 40), 360, fullfile(out, 'binsig_3x40.bin'));
matrix_v4 = reshape(1 : 12, 3, 4) / 7; %#ok<NASGU>
save(fullfile(out, 'matv4_real.mat'), 'matrix_v4', '-v4');
z_v4 = reshape(1 : 6, 2, 3) + 1i * reshape(6 : -1 : 1, 2, 3); %#ok<NASGU>
save(fullfile(out, 'matv4_complex.mat'), 'z_v4', '-v4');

% ---- ecg batch A -------------------------------------------------------------
pk = zeros(1, 10000); pk(local_peaks(-ecg, 1.2/1000)) = 1;
save_input(out, 'ecg_1k_peak_train', pk);
[ph, ~] = phase_calculator(pk);
save_input(out, 'ecg_1k_phase', ph);
rng(16);
save_input(out, 'osf_x', randn(1, 200));
save_input(out, 'osf_b', 0.3 * randn(1, 200));
save_input(out, 'osf_s', 1 + rand(1, 200));

% ---- ecg batch B: synthetic fiducial points (1-based) around the R-peaks ------
R = local_peaks(-ecg, 1.2/1000); R = R(:);
offs = struct('Pon', -220, 'P', -170, 'Poff', -120, 'QRSon', -40, 'R', 0, 'QRSoff', 40, ...
    'Ton', 150, 'T', 250, 'Toff', 350);
pos = struct();
for f = fieldnames(offs)'
    v = R + offs.(f{1});
    v(v < 1 | v > 10000) = NaN;
    pos.(f{1}) = v;
end
pos.P(3) = NaN; pos.T(5) = NaN; pos.QRSoff(7) = NaN;
save_input(out, 'fiducials_ecg_1k', pos);
pos_oob = pos; pos_oob.Pon(2) = -5; pos_oob.Toff(4) = 20000;
save_input(out, 'fiducials_ecg_1k_oob', pos_oob);
[ph_m, ~] = phase_calculator(pk_m);
save_input(out, 'ecg_mc_250_phase', ph_m);
save_input(out, 'rr_ms_irregular', 800 + [0 30 -25 40 -35 5 2 60 -50 45 -40 10 -8 3 70 -65 1 0 20 -15]);
% Synthetic beat series of the heart rate fragmentation tests
make_hrf_inputs(out);
% Synthetic beat series of the heart rate variability tests
make_hrv_inputs(out);
% Multichannel signals with and without clipping (saturation SQI)
rng(41);
sat = randn(4, 5000);
sat(2, :) = min(sat(2, :), 1);
sat(4, :) = max(min(sat(4, :), 1.5), -1.2);
save_input(out, 'saturation_4x5000', sat);

% Synthetic EEG with ocular (blink) artifacts and an EOG reference, fs = 250 Hz
rng(43);
n = 2500; t = 0 : n - 1;
blinks = zeros(1, n);
for c = [300 800 1150 1700 2200]
    blinks = blinks + 30 * exp(-0.5 * ((t - c) / 25).^2);
end
eeg = randn(8, n) + [1; 0.8; 0.6; 0.4; 0.3; 0.2; 0.1; 0.05] * blinks + 0.3 * randn(8, 1) * sin(2*pi*10*t/250);
save_input(out, 'eeg_blinks_8x2500', eeg);
save_input(out, 'eog_blinks_1x2500', blinks + 0.5 * randn(1, n));

% Synthetic ERPs: 4 channels, fs = 250 Hz, events every 1 s (1-based sample numbers)
rng(44);
n = 3000; targets = 101 : 250 : 2800;
erp = 5 * exp(-0.5 * (((0 : 149) - 75) / 12).^2) - 2 * exp(-0.5 * (((0 : 149) - 30) / 8).^2);
x = 2 * randn(4, n) + linspace(-3, 3, n) .* [1; -1; 0.5; 0];
for k = targets
    x(:, k : k + 149) = x(:, k : k + 149) + [1; 0.7; -0.5; 0.2] * erp;
end
save_input(out, 'erp_4x3000', x);
save_input(out, 'erp_targets', targets);

% Synthetic phonocardiogram-like signal: 30 Hz bursts at a varying heart
% rate, fs = 500 Hz, 30 s
rng(45);
fs = 500; n = 30 * fs; t = (0 : n - 1) / fs;
beats = cumsum(0.85 + 0.1 * sin(2*pi*0.05*(0 : 40)) + 0.03 * randn(1, 41));
pcg = 0.3 * randn(1, n);
for b = beats(beats < 29.5)
    for d = [0, 0.3]
        env = exp(-0.5 * ((t - b - d) / 0.025).^2);
        pcg = pcg + (1 - 0.4 * (d > 0)) * env .* sin(2*pi*30*(t - b));
    end
end
pcg(7000 : 7020) = 8; % an artifact to saturate
save_input(out, 'pcg_like_500', pcg);

% Vector with NaN gaps, including leading/trailing NaNs and equidistant gaps
rng(46);
g = cumsum(randn(1, 60));
g([1 2 7 8 9 20 31 32 45 58 59 60]) = NaN;
save_input(out, 'nan_gaps_1x60', g);
% Signal with plateaus and many local extrema
rng(47);
pl = round(4 * movmean(randn(1, 400), 5)) / 4;
save_input(out, 'plateaus_1x400', pl);

% Synthetic ECG (fs = 500 Hz, 70 beats, RR-dependent T-wave position) with
% R-peaks, QRS on/off, beat quality, RR series and two beat clusters, for
% the QT/RR prior (indexes are 1-based sample numbers)
rng(48);
fs = 500; nb = 70;
rr = round(fs * (0.8 + 0.1 * sin(2*pi*(1:nb)/25) + 0.02 * randn(1, nb)));
R = cumsum(rr) + fs/2;
n = R(end) + fs/2; t = 1 : n;
ecg = 0.02 * randn(1, n);
for k = 1 : nb
    tau = (t - R(k)) / fs;
    ecg = ecg + 1.2*exp(-tau.^2/(2*0.01^2)) - 0.2*exp(-(tau+0.03).^2/(2*0.008^2)) ...
        - 0.25*exp(-(tau-0.03).^2/(2*0.008^2)) + 0.3*exp(-(tau-0.25*sqrt(rr(k)/fs)).^2/(2*0.04^2)) ...
        + 0.1*exp(-(tau+0.18).^2/(2*0.02^2));
end
rr_int = [diff(R), rr(end)];
save_input(out, 'qt_ecg', ecg - median(ecg));
save_input(out, 'qt_rpeaks', R);
save_input(out, 'qt_qrson', R - round(0.04*fs));
save_input(out, 'qt_qrsoff', R + round(0.04*fs));
save_input(out, 'qt_quality', 0.5 + 0.5 * rand(1, nb));
save_input(out, 'qt_rr', rr_int);
save_input(out, 'qt_avg_rr', movmean(rr_int, [5 5]));
save_input(out, 'qt_clusters', [(1 : nb-2)', 1 + (mod(1 : nb-2, 4) == 0)']);

% Synthetic PPG (fs = 250 Hz, 60 s) with systolic and diastolic waves and
% baseline wander, and the ECG R-peaks (1-based) including one spurious peak
rng(49);
fs = 250; nb = 75;
rr = round(fs * (0.8 + 0.05 * sin(2*pi*(1:nb)/15) + 0.015 * randn(1, nb)));
R = cumsum(rr);
n = R(end) + fs; t = 1 : n;
ppg = 0.3 * sin(2*pi*0.2*t/fs) + 0.01 * randn(1, n);
for k = 1 : nb
    tau = (t - R(k)) / fs;
    ppg = ppg + exp(-(tau - 0.22).^2/(2*0.05^2)) + 0.45 * exp(-(tau - 0.47).^2/(2*0.06^2));
end
save_input(out, 'ppg_250', ppg);
save_input(out, 'ppg_rpeaks', sort([R, R(30) + 40]));

% Real 2-lead ECG for the Gaussian-fit QT functions: PTB record ecg_0010
% (leads ii and v5, s 10-20, in mV), baseline removed, with the R-peaks of lead ii
rec = load(fullfile(datadir, 'ecg_0010.mat'));
ecg = (rec.data([2 11], 10001 : 20000) - rec.adc_zero([2 11])') ./ rec.adc_gain([2 11])';
ecg = ecg - baseline_sliding_window(baseline_sliding_window(ecg, 750, 'md'), 900, 'mn');
save_input(out, 'qt_ptb', ecg);
save_input(out, 'qt_ptb_rpeaks', local_peaks(ecg(1, :), 1.2/1000));

% vcg_loop_alignment: PTB record ecg_0008, Frank leads vx, vy, vz (rows 13-15), s 0-6, in mV,
% baseline removed, with the R-peaks of the vector magnitude
rec = load(fullfile(datadir, 'ecg_0008.mat'));
vcg = (rec.data(13 : 15, 1 : 6000) - rec.adc_zero(13 : 15)') ./ rec.adc_gain(13 : 15)';
vcg = vcg - baseline_sliding_window(baseline_sliding_window(vcg, 750, 'md'), 900, 'mn');
save_input(out, 'vcg_frank_1k', vcg);
save_input(out, 'vcg_frank_1k_rpeaks', local_peaks(sqrt(sum(vcg.^2, 1)), 1.2/1000));

% EEG phase analysis: Bonn set Z (3 channels, 173.61 Hz), first 1024 samples
rec = load(fullfile(datadir, 'eeg_0002.mat'));
save_input(out, 'eeg_bonn_z', rec.data(:, 1 : 1024));

% Mean beat of ecg_1k in the phase domain (Gaussian kernel fits)
ecg = load(fullfile(out, 'ecg_1k.mat')); ecg = -ecg.data;
ecg = ecg - lp_filter_zero_phase(ecg, 1/1000);
pk = zeros(size(ecg)); pk(local_peaks(ecg, 1.2/1000)) = 1;
[mn, sd, mph] = avg_beat_calculator_phase_domain(ecg, phase_calculator(pk), 250, 1);
save_input(out, 'ecg_beat_mean', mn);
save_input(out, 'ecg_beat_sd', sd);
save_input(out, 'ecg_beat_phase', mph);
save_input(out, 'ecg_1k_hp', ecg);
save_input(out, 'ecg_1k_hp_peaks', pk);
hr = 60*1000 ./ diff(find(pk)); hr([3 7]) = [150 40];
save_input(out, 'hr_series', hr);

% Fetal ECG extracted from abdominal recordings (4 channels, 1 kHz, 5 s; no maternal ECG left),
% normalized, with the R-peaks of each channel
rec = load(fullfile(datadir, 'fetal_ecg_0024.mat'));
X = rec.data(:, 1 : 5000); X = (X - mean(X, 2)) ./ std(X, [], 2);
save_input(out, 'fecg_5ch', X);
pks = cell(1, size(X, 1));
for c = 1 : size(X, 1)
    p = zeros(1, size(X, 2)); p(local_peaks(abs(X(c, :)), 2.2/1000)) = 1; pks{c} = p;
end
save_input(out, 'fecg_5ch_peaks', pks);
save_input(out, 'ecg_1k_ekf_obs', [phase_calculator(pk); ecg]);
% R-peaks of the periodic (fetal) component, for the deflation cases (the name fecg_5ch_mpeaks is
% historical: the recording has no maternal ECG). Detected on the QRS-band (15-45 Hz) energy summed
% over the channels, since a single channel misses beats at this SNR; RR intervals 384-389 ms.
xq = lp_filter_zero_phase(X, 45/1000) - lp_filter_zero_phase(X, 15/1000);
mpk = peak_det_local_search(sum(xq.^2, 1), 2.4/1000, 1); % approximate fetal heart rate (Hz), refined by the search
save_input(out, 'fecg_5ch_mpeaks', mpk);
[T0, T1] = synchronous_phase_samples(mpk);
save_input(out, 'fecg_5ch_t0', T0);
save_input(out, 'fecg_5ch_t1', T1);
save_input(out, 'sqi_rankings_6x5', [2 1 3 4 5; 1 2 3 5 4; 3 1 2 4 5; 2 3 1 4 5; 1 2 4 3 5; 2 1 3 5 4]);

% PiCA mode 2: 4-channel mixture of two pulse trains (periods 200 and 137
% samples) and two chirps; the lagged covariance at the second peak train is indefinite
n = 4000; p1 = zeros(1, n); p2 = p1; p1(50 : 200 : n) = 1; p2(30 : 137 : n) = 1; t = 0 : n - 1;
s = [conv(p1, hanning(31)', 'same'); conv(p2, hanning(21)', 'same'); sin(0.37*t.^1.1); cos(0.11*t.^1.2)];
save_input(out, 'pica_mix_4x4000', [1 0.5 -0.3 0.2; 0.4 1 0.6 -0.5; -0.2 0.3 1 0.7; 0.6 -0.4 0.2 1] * s);
save_input(out, 'pica_peaks1_4000', p1);
save_input(out, 'pica_peaks2_4000', p2);
% AMUSE: mixture of a sinusoid, an AR(1) process and white noise (distinct autocorrelations at lag 5)
rng(41); t = 0 : 4999;
s = [sin(2*pi*0.013*t); filter(1, [1 -0.9], randn(1, 5000)); randn(1, 5000)];
save_input(out, 'amuse_mix_3x5000', [1 0.6 -0.3; -0.4 1 0.5; 0.3 -0.2 1] * s);
% sqi_rank_channels: 8 s at 250 Hz of ECG-like pulses (period 0.8 s): clean, in noise, noise only,
% clipped at +-0.2 (saturated) and flat (zeros: NaN indexes)
rng(43); fs = 250; n = 2000; t = (0 : n - 1)/fs;
ecg = zeros(1, n);
for c = 0.4 : 0.8 : 8
    ecg = ecg + exp(-((t - c)/0.01).^2);
end
save_input(out, 'sqi_channels_5x2000', [ecg + 0.02*randn(1, n); ecg + 0.5*randn(1, n); randn(1, n); ...
    min(max(ecg + 0.3*randn(1, n), -0.2), 0.2); zeros(1, n)]);

% Stacked beats with missing samples (robust_weighted_average with 'omitnan'): partial NaN
% rows, an all-NaN beat (row 3), a beat with a single sample (row 6) and an all-NaN sample (last)
rng(50);
bt = sin(linspace(0, pi, 40)) + 0.1 * randn(8, 40);
bt(2, [1:5 30]) = NaN; bt(5, 10:12) = NaN; bt(3, :) = NaN; bt(6, [1:20 22:40]) = NaN; bt(:, 40) = NaN;
save_input(out, 'beats_nan_8x40', bt);

% Blood pressure, EDA and respiration features: synthetic signals with uniform noise (rand)
% bp_features: 60 s at 100 Hz, 72 beats/min between about 80 and 120 mmHg on a slow trend
rng(61); t = (0 : 5999)/100;
save_input(out, 'bp_synthetic_100', 100 + 10*sin(2*pi*0.03*t) ...
    + (20 + 3*sin(2*pi*0.2*t)).*sin(2*pi*1.2*t + 0.5*sin(2*pi*0.1*t)) + 0.3*(rand(1, 6000) - 0.5));
% eda_features: 60 s at 50 Hz, responses every 10 s (2 s rise, 8 s recovery) of varying amplitude, in uS
rng(62); t = (0 : 2999)/50;
save_input(out, 'eda_synthetic_50', 5 + interp1([0 2 10], [0 1 0], mod(t, 10)).*(1 + 0.3*sin(t/7)) ...
    + 0.02*(rand(1, 3000) - 0.5));
% resp_features: 60 s at 100 Hz, 18 breaths/min on a drift, with one spike
rng(63); t = (0 : 5999)/100;
x = sin(2*pi*0.3*t) + 0.02*t + 0.1*(rand(1, 6000) - 0.5); x(3000) = x(3000) + 10;
save_input(out, 'resp_belt_100', x);
% resp_est_ecg: lead 1 of the QTDB record ecg_0005 (250 Hz, mV), 60 s, baseline (1 s median) removed,
% with its R-peaks
d5 = load(fullfile(datadir, 'ecg_0005.mat'));
x = d5.data(1, 1 : 15000); x = x - movmedian(x, 251);
save_input(out, 'edr_ecg_250', x);
save_input(out, 'edr_peaks_250', local_peaks(x, 1.2/250));
% resp_fusion_pca: four noisy channels of a 0.25 Hz respiration at 10 Hz, one missing, one with a gap
rng(64); t = (0 : 599)/10;
x = [1; 2; -1; 1]*sin(2*pi*0.25*t) + 2*(rand(4, 600) - 0.5); x(4, :) = NaN; x(2, 101 : 130) = NaN;
save_input(out, 'edr_channels_4x600', x);
% resp_fusion_pca: two complete channels, two that are constant where all the channels are valid, one missing
save_input(out, 'edr_channels_rejected_5x6', [1 2 4 3 5 2; 2 1 3 5 4 2; 1 1 1 2 NaN 1; 1 1 1 NaN 2 1; nan(1, 6)]);

% ECG image functions: a 240 x 320 page (gray levels 0 to 255) with a fine grid of 8 x 11 pixels, a
% coarse grid of 40 x 55 pixels, a trace two pixels thick, a shadow and noise
rng(65); tt = 0 : 319;
img = ones(240, 320); img(:, 1 : 8 : end) = 0.75; img(1 : 11 : end, :) = 0.75;
img(:, 1 : 40 : end) = 0.55; img(1 : 55 : end, :) = 0.55;
y = 120 - round(60*exp(-(mod(tt, 130) - 60).^2/18) + 12*exp(-(mod(tt, 130) - 95).^2/90));
img(sub2ind(size(img), y, tt + 1)) = 0.05; img(sub2ind(size(img), y + 1, tt + 1)) = 0.05;
img = min(max(img.*(0.6 + 0.4*tt/320) + 0.04*(rand(240, 320) - 0.5), 0), 1);
save_input(out, 'ecg_page_240x320', round(255*img));
% ecg_image_to_sequence: a sinusoidal trace one pixel thick on a noisy background
rng(66); tt = 0 : 399;
img = 255*ones(101, 400); img(sub2ind(size(img), 101 - round(50 + 30*sin(tt/25)), tt + 1)) = 0;
save_input(out, 'trace_image_101x400', min(max(img + round(60*(rand(101, 400) - 0.5)), 0), 255));
% signal_offset_image_xcorr: an ECG-like reference (250 Hz) and a copy delayed by 190 samples and
% shifted by 0.73, with noise and a missing segment
rng(67); t = (0 : 899)/250; x = zeros(1, 900);
for c = [0.4 1.25 2.2 3.1]
    x = x + exp(-(t - c).^2/(2*0.012^2)) + 0.15*exp(-(t - c + 0.17).^2/(2*0.03^2)) ...
        + 0.3*exp(-(t - c - 0.28).^2/(2*0.05^2));
end
save_input(out, 'offset_ref_700', x(101 : 800));
x = [nan(1, 190), x(101 : 800)] + 0.73 + 0.02*(rand(1, 890) - 0.5); x(301 : 380) = NaN;
save_input(out, 'offset_x_890', x);

end

function save_input(folder, name, data) %#ok<INUSD>
save(fullfile(folder, [name '.mat']), 'data', '-v7');
end

function idx = local_peaks(x, ff)
% A minimal local-max detector (independent of the functions under test)
rng_ = floor(0.5 / ff);
N = length(x);
idx = [];
for j = rng_ + 1 : N - rng_
    if x(j) == max(x(j - rng_ : j + rng_)) && (isempty(idx) || j - idx(end) > rng_)
        idx(end + 1) = j; %#ok<AGROW>
    end
end
end
