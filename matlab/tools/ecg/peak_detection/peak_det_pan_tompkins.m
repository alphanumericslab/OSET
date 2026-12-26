function [peaks, peak_indexes, info] = peak_det_pan_tompkins(ecg_data, fs, ecg_polarity, qrs_width, refracT, options)
% peak_det_pan_tompkins - R-peak detector of Pan and Tompkins (1985).
%
%   The ECG is band-passed by the integer-coefficient low-pass and
%   high-pass filters of the paper (about 5-11 Hz), differentiated, squared
%   and integrated over a moving window of 150 ms. Peaks (local maxima) of
%   the integrated signal I and of the band-passed signal F are classified
%   as signal or noise peaks against adaptive thresholds: running estimates
%   of the signal and noise peak levels (SPK, NPK) set a first threshold
%   NPK + 0.25 (SPK - NPK) and a second one half as large. A QRS complex is
%   a peak above the first threshold of both I and F. The detector learns
%   its thresholds from the first 2 s (learning phase 1) and its RR
%   averages from the first two beats (learning phase 2). It then keeps two
%   RR averages: of the 8 most recent RR intervals, and of the 8 most
%   recent ones within 92-116 % of that second average. When no QRS is
%   found within 166 % of the second average, it searches back for the
%   largest peak above the second thresholds (searchback). When the rhythm
%   is irregular, it halves the first thresholds. No QRS is accepted within
%   200 ms of the previous one (refractory period), and a candidate within
%   360 ms of it whose maximal slope is under half that QRS's slope is a T
%   wave.
%
%   The filters of the paper are designed at 200 Hz, and at fs = 200 Hz
%   this function uses exactly their coefficients. At other rates (fs is
%   any positive float) the same filter structures are used with lengths
%   scaled from the paper's time constants: low-pass
%   (1 - z^-m)^2 / (1 - z^-1)^2 with m = round(6 fs / 200), high-pass
%   z^-d - (1 - z^-2d) / (2d (1 - z^-1)) with d = round(16 fs / 200),
%   5-point derivative with a spacing of round(fs / 200) samples (+-10 ms),
%   moving window of round(0.150 fs) samples. This reproduces the time
%   constants of the 1985 design; its exact frequency response holds at
%   200 Hz. The gains are normalized (low-pass 1, high-pass 1, derivative in
%   signal units per second, integrator a mean), so the outputs do not
%   depend on fs; the paper's gains (36, 32, 1/8T) only scale the signals
%   and the thresholds alike.
%
%   Differences from the real-time detector of the paper (offline use): the
%   thresholds learned over the first 2 s are applied from the first sample,
%   so the beats of the learning period are detected too; the filter delays
%   are compensated, so the outputs line up with the input; and each
%   detection is moved to the R peak, the extremum of the band-passed
%   signal (with the QRS polarity) within the integration window of the
%   detection.
%
% Syntax:
%   [peaks, peak_indexes] = peak_det_pan_tompkins(ecg_data, fs)
%   [peaks, peak_indexes] = peak_det_pan_tompkins(ecg_data, fs, ecg_polarity, qrs_width, refracT)
%   [peaks, peak_indexes, info] = peak_det_pan_tompkins(ecg_data, fs, ecg_polarity, qrs_width, refracT, options)
%
% Inputs:
%   ecg_data: Single-channel ECG, a vector of any orientation (at least
%       options.learning_period long; any amplitude unit: the thresholds
%       adapt to the signal).
%   fs: Sampling rate in Hz (a positive float; need not be an integer).
%   ecg_polarity: Optional. Polarity of the QRS complexes: 1 (or true)
%       positive, 0, -1 (or false) negative. Default ([]): the sign of the
%       skewness of the band-passed ECG (the sign of its dominant
%       deflections).
%   qrs_width: Optional. Legacy positional name of options.mwi_width (s);
%       takes precedence when given (not []).
%   refracT: Optional. Legacy positional name of options.t_wave_window
%       (s); takes precedence when given (not []).
%   options: Optional struct; a missing field takes its default, the value
%       of Pan and Tompkins (1985):
%       mwi_width: width of the moving-window integrator (s), about the
%           widest QRS complex. Default 0.150 (30 samples at 200 Hz).
%       t_wave_window: a candidate within this time of the previous QRS
%           (s) is tested for a T wave. Default 0.360.
%       refractory: refractory period (s): no QRS within this time of the
%           previous one. Default 0.200.
%       learning_period: learning phase 1 (s): SPK is initialized to the
%           maximum and NPK to the mean of I and F over this period.
%           Default 2.0. Shorter records are an error.
%       rr_low, rr_high, rr_missed: RR LOW LIMIT, RR HIGH LIMIT and RR
%           MISSED LIMIT as fractions of RR AVERAGE2. Defaults 0.92, 1.16
%           and 1.66.
%       rr_count: number of RR intervals in each RR average. Default 8.
%       peak_weight: weight of a new peak in the running estimates SPK and
%           NPK. Default 0.125.
%       searchback_weight: weight of a peak found by searchback in SPK.
%           Default 0.25.
%       threshold_fraction: first threshold
%           NPK + threshold_fraction (SPK - NPK). Default 0.25.
%       threshold2_ratio: second threshold as a fraction of the first.
%           Default 0.5.
%       irregular_factor: factor of the first thresholds when the rhythm
%           is irregular. Default 0.5.
%       t_wave_slope_ratio: a candidate within t_wave_window whose maximal
%           slope is under this fraction of the previous QRS's is a T wave.
%           Default 0.5.
%
% Outputs:
%   peaks: R-peak impulse train, the size of ecg_data.
%   peak_indexes: 1-based R-peak indexes (sorted), column vector.
%   info: Struct of the stage signals and the decision details: bandpass,
%       derivative, squared, integrated (the stage signals,
%       delay-compensated, row vectors the length of the input; bandpass and
%       derivative in units of ecg_data, squared and integrated in
%       (units of ecg_data)^2),
%       b_lowpass, b_highpass, b_derivative, mwi_length (the filters: FIR
%       coefficients with normalized gains, and the window length in
%       samples), delays (samples: lowpass, highpass, derivative,
%       integrator), polarity (+1 or -1), learning (the initial SPKI,
%       NPKI, SPKF, NPKF of learning phase 1), detections (1-based indexes of
%       the detected integrator peaks, column), searchback (true for the
%       beats found by searchback, column), thresholds (the thresholds of I
%       and F that each detection passed, 2 columns: the first thresholds,
%       or the second ones for a beat found by searchback).
%
% Example:
%   % R-peaks of an MIT-BIH-like ECG lead sampled at 360 Hz, with the stage
%   % signals for inspection
%   [~, r_peaks, info] = peak_det_pan_tompkins(ecg, 360);
%   t = (0 : length(ecg) - 1) / 360;
%   plot(t, ecg); hold on; plot(t(r_peaks), ecg(r_peaks), 'ro');
%   plot(t, info.integrated / max(info.integrated) * max(ecg));
%
% References:
%   Pan J, Tompkins WJ. A real-time QRS detection algorithm. IEEE Trans
%   Biomed Eng. 1985;32(3):230-236. doi:10.1109/TBME.1985.325532
%   Hamilton PS, Tompkins WJ. Quantitative investigation of QRS detection
%   rules using the MIT/BIH arrhythmia database. IEEE Trans Biomed Eng.
%   1986;33(12):1157-1165. doi:10.1109/TBME.1986.325695
%
% Revision History:
%   2023: First release (a rewrite of the Pan-Tompkins detector, resampled
%       to 200 Hz)
%   2026: Reimplemented as the 1985 algorithm (filters, peak classification
%       with two threshold sets, RR averages, searchback, T-wave
%       discrimination; any float fs without resampling; the paper's
%       constants as options) and migrated to OSET.
%
% Authors:
%   Reza Sameni, Sajjad Karimi, 2023
%   Reza Sameni, 2026: implementation of the 1985 algorithm and migration to OSET
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3
    ecg_polarity = [];
end
if nargin < 4
    qrs_width = [];
end
if nargin < 5
    refracT = [];
end
if nargin < 6 || isempty(options)
    options = struct();
end
if ~isstruct(options) || ~isscalar(options)
    error('peak_det_pan_tompkins:options', 'options must be a struct');
end
opt = default_options(options);
if ~isempty(qrs_width)
    opt.mwi_width = qrs_width;
end
if ~isempty(refracT)
    opt.t_wave_window = refracT;
end

if ~isnumeric(ecg_data) || ~isvector(ecg_data)
    error('peak_det_pan_tompkins:vector', 'ecg_data must be a vector');
end
fs = positive(fs, 'fs');
mwi_width = positive(opt.mwi_width, 'qrs_width (mwi_width)');
t_wave_window = positive(opt.t_wave_window, 'refracT (t_wave_window)');
refractory = positive(opt.refractory, 'refractory');
learning_period = positive(opt.learning_period, 'learning_period');
names = {'rr_low', 'rr_high', 'rr_missed', 'peak_weight', 'searchback_weight', ...
    'threshold_fraction', 'threshold2_ratio', 'irregular_factor', 't_wave_slope_ratio'};
for k = 1:numel(names)
    positive(opt.(names{k}), names{k});
end
rr_count = opt.rr_count;
if ~(isnumeric(rr_count) && isscalar(rr_count) && rr_count == round(rr_count) && rr_count >= 1)
    error('peak_det_pan_tompkins:rr_count', 'rr_count must be a positive integer');
end
x = double(ecg_data(:)');
if ~all(isfinite(x))
    error('peak_det_pan_tompkins:nonfinite', 'ecg_data must be finite (no NaN or Inf)');
end
T = numel(x);
n_learn = round(learning_period * fs); % samples of learning phase 1
if T < n_learn || T < 2
    error('peak_det_pan_tompkins:short', ...
        'the record (%d samples) is shorter than the learning period (%g s = %d samples)', T, learning_period, n_learn);
end
fs_design = 200; % Hz: the rate of Pan and Tompkins' integer-coefficient filters

% Filters of the paper, designed at 200 Hz; at other rates their lengths
% follow the same time constants.
% Low-pass (1 - z^-m)^2 / (1 - z^-1)^2 (m = 6 at 200 Hz: cut-off about
% 11 Hz, gain m^2 = 36): realized by its impulse response, the triangle
% (1 + ... + z^-(m-1))^2, which is the same filter without the pole-zero
% cancellation at z = 1 of the recursion (in floating point, its round-off
% would accumulate).
m = max(1, round(6 * fs / fs_design));
b_lp = conv(ones(1, m), ones(1, m)) / m^2;
d_lp = m - 1; % the triangle is symmetric about sample m - 1 (5 at 200 Hz; the paper states 6)
% High-pass: an all-pass delay minus a moving average,
% z^-d - (1 - z^-2d) / (2d (1 - z^-1)) (d = 16 at 200 Hz: cut-off about
% 5 Hz, delay 16 samples; the paper's gain 32 = 2d is normalized). The
% recursion printed by Pan and Tompkins (1985, eq. for y(nT) and its H(z))
% uses y(nT - T) where the moving average's own past output is meant; this
% is the corrected form of Hamilton and Tompkins (1986).
d_hp = max(1, round(16 * fs / fs_design));
b_hp = -ones(1, 2 * d_hp) / (2 * d_hp);
b_hp(d_hp + 1) = b_hp(d_hp + 1) + 1;
% Five-point derivative (1/8T)[-x(n-2) - 2x(n-1) + 2x(n+1) + x(n+2)],
% spacing s samples (s = 1 at 200 Hz, +-10 ms), made causal by a delay of
% 2s samples; the output is in signal units per second.
s = max(1, round(fs / fs_design));
b_d = zeros(1, 4 * s + 1);
b_d([0, s, 3 * s, 4 * s] + 1) = [1, 2, -2, -1] * fs / (8 * s);
d_d = 2 * s;
% Moving-window integrator over N samples (150 ms: 30 samples at 200 Hz).
N = max(1, round(mwi_width * fs));
h_mwi = (N - 1) - floor((N - 1) / 2); % samples of the window after its center (the compensated delay)

% Filter with zero initial conditions. The band-pass has a zero DC gain,
% so removing the first sample only removes the start-up transient of a
% non-zero baseline. The record is extended by its last value so that
% every stage has an output for every input sample once its delay is
% compensated.
d_bp = d_lp + d_hp;
d_q = d_bp + d_d;
pad = d_q + N;
xp = [x - x(1), zeros(1, pad) + (x(end) - x(1))];
f_raw = filter(b_hp, 1, filter(b_lp, 1, xp));
d_raw = filter(b_d, 1, f_raw);
q_raw = d_raw .^ 2;
i_raw = filter(ones(1, N) / N, 1, q_raw);
% Delay compensation: sample n of each stage lines up with input sample n.
F = f_raw(d_bp + (1 : T));
D = d_raw(d_q + (1 : T));
Q = q_raw(d_q + (1 : T));
I = i_raw(d_q + h_mwi + (1 : T));
% The window summed by I(n): input samples n - (N - 1 - h_mwi) ... n + h_mwi
% (the QRS window of a peak).
w_before = N - 1 - h_mwi;
w_after = h_mwi;

% QRS polarity: given, or the sign of the dominant deflections (skewness of
% the band-passed ECG).
if isempty(ecg_polarity)
    if max(F) > min(F) && skew(F) < 0 % a flat signal has no skewness
        pol = -1;
    else
        pol = 1;
    end
else
    if ~isscalar(ecg_polarity) || ~any(double(ecg_polarity) == [1, 0, -1])
        error('peak_det_pan_tompkins:polarity', 'ecg_polarity must be 1 (positive), 0 or -1 (negative)');
    end
    if double(ecg_polarity) == 1
        pol = 1;
    else
        pol = -1;
    end
end
Fp = pol * F;

% Peaks of I: a local maximum (first sample of a plateau) that is the
% largest value within one integration window on either side; closer
% maxima belong to the same integrated bump.
dI = diff(I);
cand = find([false, dI > 0] & [dI <= 0, false]);
keep = false(size(cand));
for k = 1:numel(cand)
    n = cand(k);
    keep(k) = I(n) > max(I(max(1, n - N) : n - 1)) && I(n) >= max(I(n + 1 : min(T, n + N)));
end
peaks_i = cand(keep);

% Learning phase 1: SPK is the maximum and NPK the mean of I and of F over
% the first learning_period.
st.spki = max(I(1:n_learn));
st.npki = mean(I(1:n_learn));
st.spkf = max(Fp(1:n_learn));
st.npkf = mean(Fp(1:n_learn));
learning = struct('spki', st.spki, 'npki', st.npki, 'spkf', st.spkf, 'npkf', st.npkf);

st.qrs = zeros(0, 1);
st.sb = false(0, 1);
st.thr = zeros(0, 2);
st.rr_recent = zeros(1, 0);
st.rr_selected = zeros(1, 0);
st.rr2 = [];
st.irregular = false;
st.last_slope = 0;
st.pending = zeros(0, 4); % peaks since the last QRS that are eligible for searchback: [n, PEAKI, PEAKF, slope]

prm = struct('fs', fs, 'T', T, 'w_before', w_before, 'w_after', w_after, ...
    'refractory', refractory, 't_wave_window', t_wave_window, 'rr_count', rr_count, ...
    'rr_low', opt.rr_low, 'rr_high', opt.rr_high, 'rr_missed', opt.rr_missed, ...
    'peak_weight', opt.peak_weight, 'searchback_weight', opt.searchback_weight, ...
    'threshold_fraction', opt.threshold_fraction, 'threshold2_ratio', opt.threshold2_ratio, ...
    'irregular_factor', opt.irregular_factor, 't_wave_slope_ratio', opt.t_wave_slope_ratio);

for k = 1:numel(peaks_i)
    n = peaks_i(k);
    st = searchback(st, n, prm);
    % Refractory period: no QRS within refractory of the previous one; such
    % peaks are ignored.
    if ~isempty(st.qrs) && n - st.qrs(end) < refractory * fs
        continue
    end
    % PEAKF is the largest band-passed sample in the QRS window of the I
    % peak; the slope, the largest absolute derivative there.
    [a, b] = qrs_window(n, prm);
    pk_i = I(n);
    pk_f = max(Fp(a:b));
    slope = max(abs(D(a:b)));
    [t_i1, ~, t_f1] = thresholds(st, prm);
    if pk_i > t_i1 && pk_f > t_f1 && ~is_t_wave(st, n, slope, prm)
        st.spki = prm.peak_weight * pk_i + (1 - prm.peak_weight) * st.spki;
        st.spkf = prm.peak_weight * pk_f + (1 - prm.peak_weight) * st.spkf;
        st = accept(st, n, slope, false, [t_i1, t_f1], prm);
    else
        % A noise peak (including a T wave) in both I and F.
        st.npki = prm.peak_weight * pk_i + (1 - prm.peak_weight) * st.npki;
        st.npkf = prm.peak_weight * pk_f + (1 - prm.peak_weight) * st.npkf;
        if ~is_t_wave(st, n, slope, prm)
            st.pending(end + 1, :) = [n, pk_i, pk_f, slope];
        end
    end
end
st = searchback(st, T, prm); % the end of the record

% R peak: the extremum of the band-passed ECG (with the QRS polarity)
% within the QRS window of each detection.
peak_indexes = zeros(numel(st.qrs), 1);
for k = 1:numel(st.qrs)
    [a, b] = qrs_window(st.qrs(k), prm);
    [~, i] = max(Fp(a:b));
    peak_indexes(k) = a - 1 + i;
end
peaks = zeros(size(ecg_data));
peaks(peak_indexes) = 1;
if nargout > 2
    info = struct('bandpass', F, 'derivative', D, 'squared', Q, 'integrated', I, ...
        'b_lowpass', b_lp, 'b_highpass', b_hp, 'b_derivative', b_d, 'mwi_length', N, ...
        'delays', struct('lowpass', d_lp, 'highpass', d_hp, 'derivative', d_d, 'integrator', h_mwi), ...
        'polarity', pol, 'learning', learning, 'detections', st.qrs, 'searchback', st.sb, 'thresholds', st.thr);
end
end

function [a, b] = qrs_window(n, prm)
% The integration window of the I sample n, within the record.
a = max(1, n - prm.w_before);
b = min(prm.T, n + prm.w_after);
end

function [t_i1, t_i2, t_f1, t_f2] = thresholds(st, prm)
% THRESHOLD I1, I2, F1, F2 from the running peak estimates.
t_i1 = st.npki + prm.threshold_fraction * (st.spki - st.npki);
t_f1 = st.npkf + prm.threshold_fraction * (st.spkf - st.npkf);
if st.irregular
    % Irregular rhythm: the first threshold of each set is halved; the
    % second, defined as half the first, follows it.
    t_i1 = prm.irregular_factor * t_i1;
    t_f1 = prm.irregular_factor * t_f1;
end
t_i2 = prm.threshold2_ratio * t_i1;
t_f2 = prm.threshold2_ratio * t_f1;
end

function tf = is_t_wave(st, n, slope, prm)
% A candidate within t_wave_window of the previous QRS with less than
% t_wave_slope_ratio of its maximal slope is a T wave.
tf = ~isempty(st.qrs) && n - st.qrs(end) < prm.t_wave_window * prm.fs && slope < prm.t_wave_slope_ratio * st.last_slope;
end

function st = accept(st, n, slope, from_searchback, thr, prm)
% Record a QRS at the I sample n and update the RR averages.
st.thr(end + 1, :) = thr;
if ~isempty(st.qrs)
    % RR AVERAGE1: the rr_count most recent RR intervals; RR AVERAGE2: the
    % most recent ones within rr_low-rr_high of RR AVERAGE2. Learning phase
    % 2: the first RR interval initializes both.
    rr = n - st.qrs(end);
    st.rr_recent = st.rr_recent(max(1, end - prm.rr_count + 2) : end);
    st.rr_recent(end + 1) = rr;
    if isempty(st.rr2) || (prm.rr_low * st.rr2 <= rr && rr <= prm.rr_high * st.rr2)
        st.rr_selected = st.rr_selected(max(1, end - prm.rr_count + 2) : end);
        st.rr_selected(end + 1) = rr;
    end
    rr1 = sum(st.rr_recent) / numel(st.rr_recent);
    st.rr2 = sum(st.rr_selected) / numel(st.rr_selected);
    % Regular rhythm: every recent RR interval within the limits; then RR
    % AVERAGE2 = RR AVERAGE1.
    st.irregular = ~all(prm.rr_low * st.rr2 <= st.rr_recent & st.rr_recent <= prm.rr_high * st.rr2);
    if ~st.irregular
        st.rr_selected = st.rr_recent;
        st.rr2 = rr1;
    end
end
st.qrs(end + 1, 1) = n;
st.sb(end + 1, 1) = from_searchback;
st.last_slope = slope;
st.pending = zeros(0, 4);
end

function st = searchback(st, now, prm)
% No QRS within RR MISSED LIMIT: the largest peak since the last QRS above
% the second thresholds of I and F is a QRS, and SPK moves faster toward it.
while ~isempty(st.qrs) && ~isempty(st.rr2) && now - st.qrs(end) > prm.rr_missed * st.rr2
    [~, t_i2, ~, t_f2] = thresholds(st, prm);
    ok = st.pending(st.pending(:, 2) > t_i2 & st.pending(:, 3) > t_f2, :);
    if isempty(ok)
        return
    end
    [~, i] = max(ok(:, 2));
    c = ok(i, :);
    st.spki = prm.searchback_weight * c(2) + (1 - prm.searchback_weight) * st.spki;
    st.spkf = prm.searchback_weight * c(3) + (1 - prm.searchback_weight) * st.spkf;
    later = st.pending(st.pending(:, 1) > c(1), :);
    st = accept(st, c(1), c(4), true, [t_i2, t_f2], prm);
    % The later peaks stay eligible unless the new QRS rules them out
    % (refractory period, T wave).
    for j = 1:size(later, 1)
        if later(j, 1) - c(1) >= prm.refractory * prm.fs && ~is_t_wave(st, later(j, 1), later(j, 4), prm)
            st.pending(end + 1, :) = later(j, :);
        end
    end
end
end

function opt = default_options(options)
% The options of Pan and Tompkins (1985), with the given fields replaced.
opt = struct('mwi_width', 0.150, 't_wave_window', 0.360, 'refractory', 0.200, 'learning_period', 2.0, ...
    'rr_low', 0.92, 'rr_high', 1.16, 'rr_missed', 1.66, 'rr_count', 8, 'peak_weight', 0.125, ...
    'searchback_weight', 0.25, 'threshold_fraction', 0.25, 'threshold2_ratio', 0.5, ...
    'irregular_factor', 0.5, 't_wave_slope_ratio', 0.5);
f = fieldnames(options);
for k = 1:numel(f)
    if ~isfield(opt, f{k})
        error('peak_det_pan_tompkins:options', 'unknown option %s', f{k});
    end
    opt.(f{k}) = options.(f{k});
end
end

function v = positive(v, name)
% v as a double, or an error unless it is a positive finite scalar.
if ~(isnumeric(v) && isscalar(v) && isfinite(v) && v > 0)
    error('peak_det_pan_tompkins:value', '%s must be a positive finite scalar', name);
end
v = double(v);
end
