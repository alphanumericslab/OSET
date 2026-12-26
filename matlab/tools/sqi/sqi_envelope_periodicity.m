function ind = sqi_envelope_periodicity(x, ff, fs, wlen, guard)
% sqi_envelope_periodicity - Signal quality index: periodicity of the local energy envelope.
%
%   A channel that carries the ECG (or the fetal ECG) has an energy envelope
%   that repeats at the beat rate, so its spectrum is concentrated on the
%   harmonics of that rate; noise channels have a flat envelope spectrum.
%   For each channel:
%     1. the power envelope is sqrt of the zero-phase moving average of x^2
%        over wlen samples (filtfilt of a wlen-sample boxcar);
%     2. the beat rate is refined from the envelope peaks
%        (peak_det_local_search at the expected rate ff): fs over the median
%        peak spacing;
%     3. the index is the mean magnitude of the envelope DFT over +/- guard
%        bins around the bin nearest to each of the first five harmonics of
%        the refined rate (bin round(h*T*f/fs) for harmonic h, T samples),
%        divided by the mean magnitude of the positive frequencies up to
%        fs/2. DC is excluded from both, since the DC of a positive envelope
%        would dominate them; the Nyquist bin is included.
%   Periodic (ECG-like) channels have larger indexes; the index is used to
%   rank channels, e.g. the components of a source separation of abdominal
%   recordings.
%
% Syntax:
%   ind = sqi_envelope_periodicity(x, ff, fs, wlen, guard)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   ff: Expected beat rate (Hz), e.g. 2.2 for a fetal heart rate of 132 bpm.
%   fs: Sampling frequency (Hz).
%   wlen: Power envelope window length (samples), e.g. about a QRS width.
%   guard: Half-width (DFT bins) of the band around each harmonic.
%
% Outputs:
%   ind: Index of each channel (channels x 1, unitless). Each channel needs
%      at least two envelope peaks (the refined rate is undefined otherwise
%      and the function errors).
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%
% Revision History:
%   2019: First release
%   2026: Renamed from ChannelIndex15 (snake_case); ChannelIndex15 remains as
%       a deprecated wrapper. Calls peak_det_local_search (formerly
%       PeakDetection). The unused threshold input removed (ChannelIndex15
%       still accepts it).
%   2026: The harmonic bands are centered on the DFT bins of the harmonics
%       (the 0-based bin was used as a 1-based index, one bin low), the bin
%       of harmonic h is round(h*nfft*ff/fs), not h*round(nfft*ff/fs); DC is
%       excluded from the bands and from the mean spectrum and the Nyquist
%       bin is included.
%
% Authors:
%   Reza Sameni, 2019
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

N = size(x, 1);
T = size(x, 2);
nfft = T;
ind = zeros(N, 1);
for l = 1 : N
    % Local RMS envelope: zero-phase moving average of the power (no delay
    % between the envelope peaks and the beats)
    envelope = sqrt(filtfilt(ones(1, wlen), wlen, x(l, :).^2));
    % Beat rate refined from the envelope peaks: fs over their median spacing
    % (robust to a few missed or extra peaks)
    ppkkss = peak_det_local_search(envelope, ff/fs, 1);
    ff_updated = fs/median(diff(find(ppkkss)));
    XX = abs(fft(envelope, nfft));
    % Bands of +/- guard bins around the first five harmonics: the 0-based
    % DFT bin of harmonic h is round(h*nfft*ff_updated/fs), i.e. the 1-based
    % index of XX plus one
    kk = [];
    for h = 1 : 5
        kk = [kk, round(h * nfft * ff_updated / fs) + 1 + (-guard : guard)]; %#ok<AGROW>
    end
    % Positive frequencies up to Nyquist, without DC (index 1): the DC of a
    % positive envelope would dominate both means
    kk(kk > floor(nfft/2) + 1) = [];
    kk(kk < 2) = [];
    % Harmonic share: mean spectrum on the harmonics over the mean spectrum
    ind(l) = mean(XX(kk))/mean(XX(2 : floor(nfft/2) + 1));
end
end
