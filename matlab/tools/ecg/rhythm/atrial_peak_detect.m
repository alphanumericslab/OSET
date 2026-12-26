function [peaks, info] = atrial_peak_detect(residual, fs, opts)
% atrial_peak_detect - Atrial peaks of a QRS-T-cancelled multilead ECG.
%
%   Detects the atrial peaks (P waves, flutter or fibrillatory waves) of a multilead ECG
%   whose QRS-T complexes have been canceled (see qrst_cancel_template), by local peak
%   detection on the multilead envelope of the band-passed residual:
%     1. The residual is linearly interpolated across the masked (QRS) intervals and
%        band-passed (band_hz, zero-phase Butterworth).
%     2. Multilead envelope: the root mean square over the channels (each channel divided
%        by its robust standard deviation outside the mask, 1.4826 x the median
%        absolute deviation, when normalize, so that a lead with clear atrial waves
%        is not drowned by a noisy one), smoothed by a moving average of smooth_ms.
%     3. Candidates: local maxima of the envelope at least refractory_ms apart, at least
%        mask_guard_ms from the mask and record_edge_ms from the ends of the record.
%     4. Threshold: a candidate is kept when its envelope exceeds rel_th times the
%        reference amplitude (the median envelope at ref_peaks, the known conducted P
%        waves, when given; else the ref_pct percentile of the envelope outside the mask)
%        and noise_k times the noise level (the noise_pct percentile of the envelope
%        outside the mask), and the unnormalized envelope exceeds abs_th (unit of x).
%     5. Onset and offset: going back (forward) from the peak to the first sample where
%        the envelope falls below edge_frac of the peak, at most max_half_ms away.
%     6. Morphology: when a multilead P template is given, the normalized multilead
%        correlation of each peak's residual segment with it (best lag within
%        corr_lag_ms); the onset is then the template's onset at that lag when the
%        correlation reaches onset_from_template_corr.
%   The threshold is the stricter of a relative criterion (a fraction of the record's
%   own atrial-wave amplitude, so that it follows the amplitude of the record) and a
%   noise criterion (a multiple of the median envelope by default, so that a residual
%   of noise alone gives no peaks). The refractory period caps the detected atrial rate
%   at 60000/refractory_ms per minute (400 by default), above the rates of atrial
%   flutter. The band-pass and the percentiles
%   follow scipy.signal.sosfiltfilt and numpy.percentile, so that MATLAB and Python
%   give the same peaks.
%
%   Sample indices are 1-based; durations are in ms and are converted to samples at fs
%   (Hz). A record with too few unmasked samples returns no peaks. The default abs_th
%   (15 uV) assumes a residual in microvolts (uV); for a residual in another unit
%   (e.g. mV), give abs_th in that unit (0.015 mV), otherwise no peak passes.
%
% Syntax:
%   [peaks, info] = atrial_peak_detect(residual, fs)
%   [peaks, info] = atrial_peak_detect(residual, fs, Name=Value)
%
% Inputs:
%   residual: channels x samples, the ECG with the QRS-T complexes canceled (a vector
%       is one channel, in either orientation), in microvolts (uV) for the default
%       abs_th; any other amplitude unit needs abs_th given in that unit.
%   fs: sampling frequency (Hz).
%   Name-Value options (defaults in brackets):
%     'mask': logical vector, samples where the residual is not reliable (QRS
%         intervals); no peak there [none].
%     'ref_peaks': 1-based samples of known atrial peaks (e.g. the P peaks of the
%         conducted beats), the amplitude reference of the threshold [none].
%     'p_template': channels x samples multilead P template (same channels as
%         residual) [none].
%     'template_points': [onset peak offset] of the P wave within p_template (1-based)
%         [none].
%     'band_hz': band-pass of the residual (Hz) [[1 15]].
%     'smooth_ms': length of the moving average of the multilead envelope (ms) [40].
%     'refractory_ms': minimum distance between two atrial peaks (ms) [150 (400 per
%         minute)].
%     'rel_th': threshold relative to the reference amplitude (unitless) [0.35].
%     'noise_k': threshold relative to the noise level (unitless) [2.5].
%     'abs_th': absolute threshold of the unnormalized envelope, in the unit of
%         residual [15 (uV, for a residual in uV)].
%     'edge_frac': onset / offset where the envelope falls below this fraction of the
%         peak (unitless) [0.3].
%     'max_half_ms': largest distance of the onset / offset from the peak (ms) [80].
%     'corr_lag_ms': lag range of the template correlation (ms, either way) [30].
%     'onset_from_template_corr': correlation from which the onset is taken from the
%         matched template [0.7].
%     'normalize': divide every channel by its robust standard deviation [true].
%     'noise_pct': percentile of the envelope outside the mask taken as the noise
%         level [50].
%     'mask_guard_ms': no peak within this distance of a masked sample (ms) [20].
%     'record_edge_ms': no peak within this distance of the ends of the record (ms)
%         [100].
%     'nyquist_frac': the band's upper edge is at most this fraction of fs (unitless)
%         [0.45].
%     'min_normalize_samples': the normalization needs more unmasked samples than this
%         (count) [10].
%     'min_unmasked_ms': fewer unmasked samples than this duration (ms): no peaks
%         [200].
%     'template_min_samples': a P template shorter than this (samples) gives no
%         correlation [4].
%     'ref_half_ms': half-width (ms) of the window around each of ref_peaks whose
%         envelope maximum is that peak's amplitude [20].
%     'ref_pct': without ref_peaks, the percentile (percent) of the envelope outside
%         the mask taken as the reference amplitude [90].
%
% Outputs:
%   peaks: 1 x K, 1-based samples of the atrial peaks (envelope maxima), increasing.
%   info: struct with fields
%     onset, offset: 1 x K, 1-based onset and offset of every peak;
%     amplitude: 1 x K, unnormalized envelope at the peak;
%     corr: 1 x K, template correlation per peak (NaN without template);
%     envelope: 1 x samples, the (normalized) envelope;
%     amplitude_envelope: 1 x samples, the unnormalized envelope;
%     filtered: channels x samples, the band-passed residual;
%     threshold, noise, reference: scalars (NaN when too few unmasked samples).
%
% References:
%   ecg-diagnosis project, neutral-layer specification (requirements/neutral_layer.md):
%   the atrial peaks of a central atrial/ventricular peak detector, QRS-T canceled,
%   local peak detection.
%   Bollmann A, Husser D, Mainardi L, Lombardi F, Langley P, Murray A, Rieta JJ,
%   Millet J, Olsson SB, Stridh M, Sornmo L. Analysis of surface electrocardiograms in
%   atrial fibrillation: techniques, research, and clinical applications. Europace
%   2006;8(11):911-926. doi:10.1093/europace/eul113 (atrial signal after QRST
%   cancellation).
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031 (P waves in 1-15 Hz; threshold
%   onsets and offsets relative to the wave's peak).
%   The band, the thresholds, the refractory period and the edge fraction are chosen
%   here, not taken from a published source (parameters).
%
% Revision History:
%   2026: Atrial peaks of a QRS-T-cancelled ECG by local peak detection, specified
%       for the neutral layer (ecg-diagnosis project, R71); MATLAB port of the Python
%       version (R90), re-synced with the reviewed Python version (fixes, help text
%       and comments)
%   2026 (v5.1.0): Revision note only: the Python version reads an n x 1 column as
%       one channel, as this function does
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


arguments
    residual {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.mask = []
    opts.ref_peaks {mustBeNumeric} = []
    opts.p_template {mustBeNumeric} = []
    opts.template_points = []
    opts.band_hz (1,2) double = [1.0 15.0]
    opts.smooth_ms (1,1) double = 40.0
    opts.refractory_ms (1,1) double = 150.0
    opts.rel_th (1,1) double = 0.35
    opts.noise_k (1,1) double = 2.5
    opts.abs_th (1,1) double = 15.0
    opts.edge_frac (1,1) double = 0.3
    opts.max_half_ms (1,1) double = 80.0
    opts.corr_lag_ms (1,1) double = 30.0
    opts.onset_from_template_corr (1,1) double = 0.7
    opts.normalize (1,1) logical = true
    opts.noise_pct (1,1) double = 50.0
    opts.mask_guard_ms (1,1) double = 20.0
    opts.record_edge_ms (1,1) double = 100.0
    opts.nyquist_frac (1,1) double = 0.45
    opts.min_normalize_samples (1,1) double = 10
    opts.min_unmasked_ms (1,1) double = 200.0
    opts.template_min_samples (1,1) double = 4
    opts.ref_half_ms (1,1) double = 20.0
    opts.ref_pct (1,1) double = 90
end
o = opts;
MAD_TO_SD = 1.4826; % unitless: consistency factor of the MAD for a Gaussian SD (1 / Phi^-1(3/4))

r = double(residual);
if isvector(r)
    r = r(:).';
end
[nch, n] = size(r);
if isempty(o.mask)
    mask = false(1, n);
else
    mask = logical(o.mask(:).');
end
% Durations in ms to samples (at least one sample).
ms = @(v) max(1, np_round(v*fs/1000));
% Step 1: fill the masked intervals, then band-pass (zero-phase); the upper edge stays below the Nyquist frequency.
y = fill_masked(r, mask);
hi = min(o.band_hz(2), o.nyquist_frac*fs);
sos = scipy_butter_sos(2, [o.band_hz(1), hi], 'bandpass', fs);
y = scipy_sosfiltfilt(sos, y);
good = ~mask;
% Step 2: multilead RMS envelope, smoothed. The unnormalized one (in the unit of x) serves the absolute threshold
% and the amplitudes.
kk = ms(o.smooth_ms);
env_abs = np_convolve(sqrt(mean(y.*y, 1)), ones(1, kk)/kk, 'same');
if o.normalize && sum(good) > o.min_normalize_samples
    % Robust SD per channel (MAD outside the mask); a flat channel gets an infinite SD and drops out.
    sd = zeros(nch, 1);
    for c = 1 : nch
        yc = y(c, good);
        sd(c) = median(abs(yc - median(yc)))*MAD_TO_SD;
    end
    sd(~(sd > 0)) = inf;
    yn = y./sd;
    env = np_convolve(sqrt(mean(yn.*yn, 1)), ones(1, kk)/kk, 'same');
else
    env = env_abs;
end
info = struct('onset', zeros(1, 0), 'offset', zeros(1, 0), 'amplitude', zeros(1, 0), 'corr', zeros(1, 0), ...
    'envelope', env, 'amplitude_envelope', env_abs, 'filtered', y, 'threshold', NaN, 'noise', NaN, ...
    'reference', NaN);
peaks = zeros(1, 0);
% Too little unmasked signal for a noise level: no peaks.
if sum(good) < ms(o.min_unmasked_ms)
    return
end
% Step 4: noise level, and the reference amplitude: the median envelope maximum within ref_half_ms of the known
% atrial peaks, else a high percentile of the envelope outside the mask.
noise = np_percentile(env(good), o.noise_pct);
ref = [];
if ~isempty(o.ref_peaks)
    rp = fix(double(o.ref_peaks(:).') - 1) + 1; % integer cast of the 0-based index, as numpy
    rp = rp(rp >= 1 & rp <= n);
    if ~isempty(rp)
        w = ms(o.ref_half_ms);
        amp = zeros(1, numel(rp));
        for i = 1 : numel(rp)
            amp(i) = max(env(max(rp(i) - w, 1) : min(rp(i) + w, n)));
        end
        ref = median(amp);
    end
end
if isempty(ref)
    ref = np_percentile(env(good), o.ref_pct);
end
% The threshold is the stricter of the relative and the noise thresholds. Step 3: local maxima at least
% refractory_ms apart, unmasked, above both thresholds and the absolute one.
th = max(o.rel_th*ref, o.noise_k*noise);
cand = scipy_find_peaks(env, [], ms(o.refractory_ms));
cand = cand(good(cand) & env(cand) >= th & env_abs(cand) >= o.abs_th);
% A peak at the edge of a masked interval is the leakage of the QRS residual, not a wave; a peak near the ends of
% the record is the transient of the band-pass filter.
edge = ms(o.mask_guard_ms);
rec_edge = ms(o.record_edge_ms);
keep = false(size(cand));
for i = 1 : numel(cand)
    c0 = cand(i) - 1;                                   % 0-based
    if c0 < rec_edge || c0 >= n - rec_edge
        continue
    end
    if any(mask(max(c0 - edge, 0) + 1 : min(c0 + edge + 1, n)))
        continue
    end
    keep(i) = true;
end
peaks = cand(keep);
% Step 5: onset and offset, walking out from the peak until the envelope falls to edge_frac of the peak, at most
% max_half_ms, and never into the mask.
h = ms(o.max_half_ms);
K = numel(peaks);
onset = zeros(1, K);
offset = zeros(1, K);
corr = nan(1, K);
for i = 1 : K
    c = peaks(i);
    lv = o.edge_frac*env(c);
    a = c;
    while a > max(c - h, 1) && env(a) > lv && ~mask(a - 1)
        a = a - 1;
    end
    b = c;
    while b < min(c + h, n) && env(b) > lv && ~mask(b + 1)
        b = b + 1;
    end
    onset(i) = a; offset(i) = b;
end
% Step 6: template correlation on the unfiltered residual, the template's P peak placed on the envelope peak and
% shifted by up to corr_lag_ms; a window that leaves the record is skipped.
if ~isempty(o.p_template) && ~isempty(o.template_points)
    tpl = double(o.p_template);
    if isvector(tpl) && nch == 1
        tpl = tpl(:).';
    end
    tp = fix(double(o.template_points));
    t_on = tp(1); t_pk = tp(2); t_off = tp(3);
    seg = tpl(:, t_on : t_off);
    L = ms(o.corr_lag_ms);
    if size(seg, 2) >= o.template_min_samples && size(seg, 1) == nch
        for i = 1 : K
            c = peaks(i);
            best = -inf; bl = 0;
            for lag = -L : L
                s0 = c - (t_pk - t_on) + lag;
                s1 = s0 + size(seg, 2) - 1;
                if s0 < 1 || s1 > n
                    continue
                end
                v = ncc(seg, r(:, s0 : s1));
                if v > best
                    best = v; bl = lag;
                end
            end
            if isfinite(best) % -inf: no lag kept the window in the record
                corr(i) = best;
                % A good match takes the onset from the template and the offset at the template's P duration.
                if best >= o.onset_from_template_corr
                    onset(i) = c - (t_pk - t_on) + bl;
                    offset(i) = onset(i) + (t_off - t_on);
                end
            end
        end
    end
end
info.onset = onset;
info.offset = offset;
info.amplitude = env_abs(peaks);
info.corr = corr;
info.threshold = th;
info.noise = noise;
info.reference = ref;
end
