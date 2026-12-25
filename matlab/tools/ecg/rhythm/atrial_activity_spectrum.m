function [df_hz, oi, rel_power] = atrial_activity_spectrum(residual, fs, opts)
% atrial_activity_spectrum - Dominant frequency and organisation index of the atrial activity per channel.
%
%   Spectral analysis of the atrial activity left in a QRS-T-cancelled
%   multilead ECG (e.g. the residual of qrst_cancel_template). Per channel:
%   1. The samples where the residual is not reliable (mask, typically the
%      QRS intervals) are linearly interpolated from the unmasked samples
%      (held at the nearest unmasked value at the record ends), so that QRS
%      cancellation errors do not enter the spectrum.
%   2. The least-squares line is removed (baseline drift), the channel is
%      Hann-windowed and zero-padded to a power-of-two FFT length whose bin
%      spacing is at most nfft_hz.
%   3. In the analysis band band_hz, the dominant frequency (DF) is the bin
%      of largest power, and the organisation index (OI) is the power in
%      bands of width peak_bw_hz centred on the DF and its harmonics (up to
%      n_harmonics, within the band) over the total power in the band
%      (Everett et al. 2001).
%   A regular atrial activity (flutter waves, a fast regular atrial
%   tachycardia) concentrates its power at the DF and its harmonics (OI near
%   1); fibrillatory waves spread it over the band (low OI). Surface-ECG
%   dominant atrial frequencies of atrial fibrillation lie in about 3-12 Hz
%   (Bollmann et al. 2006). When the ECG before cancellation is given, the
%   relative atrial power (the residual's band power over the original ECG's
%   band power, both on the unmasked samples) tells a residual with atrial
%   waves from an essentially empty one.
%
%   Inputs are channels x samples arrays sampled at fs Hz; frequencies are
%   in Hz. A channel with no power in the band returns NaN.
%
% Syntax:
%   [df_hz, oi, rel_power] = atrial_activity_spectrum(residual, fs)
%   [df_hz, oi, rel_power] = atrial_activity_spectrum(residual, fs, Name=Value)
%
% Inputs:
%   residual: channels x samples, the ECG with the QRS-T complexes cancelled (a vector
%       is one channel, in either orientation).
%   fs: sampling frequency (Hz).
%   Name-Value options (defaults in brackets):
%     'mask': logical vector (1 x samples), samples where the residual is not
%         reliable (interpolated across) [none].
%     'band_hz': analysis band (Hz) [[3 12]] (Bollmann et al. 2006).
%     'peak_bw_hz': width of the band around the DF and each harmonic (Hz) [1]
%         (Everett et al. 2001).
%     'n_harmonics': number of harmonics counted with the DF (1 = DF only) [3].
%     'nfft_hz': largest bin spacing of the zero-padded spectrum (Hz) [0.05].
%     'original': channels x samples ECG before cancellation, for the relative atrial
%         power [none].
%
% Outputs:
%   df_hz: 1 x channels, dominant frequency per channel (Hz), NaN when the channel has
%       no power in the band.
%   oi: 1 x channels, organisation index per channel (0-1, unitless), NaN when the
%       channel has no power in the band.
%   rel_power: 1 x channels, band power of the residual over that of original on the
%       unmasked samples (NaN without original, or when original has no power in
%       the band).
%
% Notes:
%   With fewer than two unmasked samples the masked samples are not
%   interpolated (they are still left out of rel_power). The OI band of
%   a harmonic is clipped to the analysis band; harmonics whose band lies
%   wholly above it are not counted.
%
% Example:
%   % Atrial activity of a 12-lead record after QRS-T cancellation:
%   % [res, mask] = qrst_cancel_template(ecg, fs, r_peaks, labels=labels);
%   % [df, oi, rp] = atrial_activity_spectrum(res, fs, mask=mask, original=ecg);
%   % A flutter record typically gives a DF near 5 Hz with a high OI.
%
% References:
%   Everett TH, Kok LC, Vaughn RH, Moorman JR, Haines DE. Frequency domain algorithm
%   for quantifying atrial fibrillation organization to increase defibrillation
%   efficacy. IEEE Trans Biomed Eng 2001;48(9):969-978. doi:10.1109/10.942586
%   (organisation index: DF and harmonic peak areas over the total area).
%   Bollmann A, Husser D, Mainardi L, Lombardi F, Langley P, Murray A, Rieta JJ,
%   Millet J, Olsson SB, Stridh M, Sornmo L. Analysis of surface electrocardiograms in
%   atrial fibrillation: techniques, research, and clinical applications. Europace
%   2006;8(11):911-926. doi:10.1093/europace/eul113 (dominant atrial frequency of the
%   surface ECG, 3-12 Hz).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); help text and
%       comments synchronised with the reviewed Python version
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
    opts.band_hz (1,2) double = [3.0 12.0]
    opts.peak_bw_hz (1,1) double = 1.0
    opts.n_harmonics (1,1) double = 3
    opts.nfft_hz (1,1) double = 0.05
    opts.original = []
end
o = opts;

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
if ~isempty(o.original)
    org = double(o.original);
    if isvector(org)
        org = org(:).';
    end
end
idx = 0 : n - 1;
good = ~mask;
% Fill the masked (QRS) samples by linear interpolation so that their residue does not enter the spectrum.
y = r;
if any(mask) && sum(good) >= 2  % linear interpolation needs two points
    for c = 1 : nch
        y(c, mask) = np_interp(idx(mask), idx(good), r(c, good));
    end
end
% FFT length: a power of two, at least the record and at least fs / nfft_hz, so the bin spacing is <= nfft_hz.
nfft = 2^ceil(log2(max(n, fs/o.nfft_hz)));
f = (0 : floor(nfft/2))*(fs/nfft);
win = hann_np(n);
inb = f >= o.band_hz(1) & f <= o.band_hz(2);
ib = find(inb);
df_hz = nan(1, nch);
oi = nan(1, nch);
rel_power = nan(1, nch);
for c = 1 : nch
    % Remove the least-squares line (baseline drift) before the Hann window.
    s = y(c, :) - polyval(polyfit(idx, y(c, :), 1), idx);
    P = power_spectrum(s.*win, nfft);
    tot = sum(P(inb));
    % No power in the band: an empty channel, DF and OI stay NaN.
    if tot <= 0
        continue
    end
    % Dominant frequency: the in-band bin of largest power.
    Pb = P(inb);
    kn = find(isnan(Pb), 1);                     % a NaN bin wins, as in the Python reference
    if isempty(kn)
        [~, kn] = max(Pb);
    end
    k = ib(kn);
    df_hz(c) = f(k);
    % Organisation index: in-band power within peak_bw_hz / 2 of the DF and its harmonics over the total band power;
    % harmonics whose band lies wholly above the analysis band are not counted.
    num = 0;
    for h = 1 : o.n_harmonics
        fc = h*f(k);
        if fc > o.band_hz(2) + o.peak_bw_hz/2
            break
        end
        sel = inb & abs(f - fc) <= o.peak_bw_hz/2;
        num = num + sum(P(sel));
    end
    oi(c) = num/tot;
    % Relative atrial power: both signals detrended alike and zeroed on the mask, so that the ratio compares the
    % same unmasked samples.
    if ~isempty(o.original)
        oc = org(c, :);
        oc = oc - polyval(polyfit(idx, oc, 1), idx);
        oc(~good) = 0; sg = s; sg(~good) = 0;      % masked samples set to zero in both
        Po = power_spectrum(oc.*win, nfft);
        Pr = power_spectrum(sg.*win, nfft);
        if sum(Po(inb)) > 0
            rel_power(c) = sum(Pr(inb))/sum(Po(inb));
        end
    end
end
end

function P = power_spectrum(v, nfft)
% power_spectrum - One-sided power spectrum |X(f)|^2 of v zero-padded to nfft
% points, bins 0 .. nfft/2 (unnormalised: only power ratios are used; equal to
% abs(numpy.fft.rfft(v, nfft)).^2 of the Python reference).
X = fft(v, nfft);
P = abs(X(1 : floor(nfft/2) + 1)).^2;
end

function w = hann_np(n)
% hann_np - Symmetric Hann window of n samples as a row (zero at both ends; [1]
% for n = 1), identical to numpy.hanning(n) of the Python reference.
if n == 1
    w = 1;
else
    w = 0.5 - 0.5*cos(2*pi*(0 : n - 1)/(n - 1));
end
end
