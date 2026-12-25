function [rr, S, f] = ecg_gen_rr_tachogram(N, fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio)
% ecg_gen_rr_tachogram - Synthetic RR-interval tachogram with a bimodal (LF/HF) power spectrum.
%
%   Generates a series of RR intervals with the spectral model of McSharry et
%   al. (2003): the power spectral density of the RR tachogram is the sum of
%   two Gaussian lobes, one at the Mayer-wave (low frequency, LF) and one at
%   the respiratory sinus arrhythmia (high frequency, HF) frequency:
%       S(f) = rr_std^2 [ r/(1+r) G(f; f_lf, c_lf) + 1/(1+r) G(f; f_hf, c_hf) ],
%       G(f; f0, c) = exp(-(f - f0)^2 / (2 c^2)) / sqrt(2 pi c^2),
%   with r = lf_hf_ratio, so that the LF and HF lobes carry the powers
%   rr_std^2 r/(1+r) and rr_std^2/(1+r) (one-sided PSD in s^2/Hz). A time
%   series with this spectrum is obtained on the N-point DFT grid
%   f_k = k fs / N by giving the bins the amplitudes sqrt(S(f_k)) and
%   independent random phases uniform on [0, 2 pi), completing the negative
%   frequencies by Hermitian symmetry and taking the inverse DFT. The series
%   is finally shifted and scaled to the requested mean and standard
%   deviation of the RR intervals:
%       rr_mean = 60 / hr_mean,    rr_std = 60 hr_std / hr_mean^2,
%   where rr_std is the first-order (delta-method) approximation of the RR
%   standard deviation for a heart rate with mean hr_mean and standard
%   deviation hr_std. The tachogram is sampled uniformly in time, at fs (it is
%   not indexed by beat number); it can drive a heart-rate-variable ECG model,
%   or serve as a ground-truth series for HRV analysis.
%
% Syntax:
%   [rr, S, f] = ecg_gen_rr_tachogram(N, fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio)
%
% Inputs:
%   N: Number of samples of the tachogram (any positive integer >= 2, odd
%       or even).
%   fs: Sampling frequency of the tachogram in Hz (need not be an integer).
%   hr_mean: Mean heart rate in beats per minute (bpm), > 0. Typical: 60 bpm.
%   hr_std: Standard deviation of the heart rate in bpm, >= 0. Typical: 1 bpm.
%   f_lf: Centre frequency of the LF (Mayer-wave) lobe in Hz, in [0, fs/2).
%       Typical: 0.1 Hz.
%   f_hf: Centre frequency of the HF (respiratory) lobe in Hz, in [0, fs/2).
%       Typical: 0.25 Hz.
%   c_lf: Standard deviation (spectral width) of the LF lobe in Hz, > 0.
%       Typical: 0.01 Hz.
%   c_hf: Standard deviation (spectral width) of the HF lobe in Hz, > 0.
%       Typical: 0.01 Hz.
%   lf_hf_ratio: Ratio of the LF to the HF lobe power (dimensionless), >= 0
%       (0 gives a pure HF spectrum). Typical: 0.5.
%
% Outputs:
%   rr: RR intervals in seconds (1 x N), sampled at fs; its sample mean is
%       rr_mean and its sample standard deviation (N - 1 normalization) is
%       rr_std, to floating-point precision.
%   S: One-sided design power spectral density in s^2/Hz on the frequency
%       grid f (1 x (floor(N/2) + 1)).
%   f: Frequency grid of S in Hz: k fs / N, k = 0, ..., floor(N/2)
%       (1 x (floor(N/2) + 1)).
%
% Notes:
%   - The typical values above are those of McSharry et al. (2003); they are
%     not defaults, every parameter is an explicit input.
%   - Random numbers: floor(N/2) values u_k are drawn with one call to rand;
%     set rng beforehand for reproducible output (the Python version draws
%     the same values from oset._compat.rand, so both give identical
%     tachograms after the same seed). Bin k (k = 1, ..., floor(N/2)) gets
%     the phase 2 pi u_k, except the Nyquist bin of an even N, which must be
%     real: it gets the phase 0 if u_k < 0.5 and pi otherwise. The DC bin is
%     set to zero (the mean is set afterwards).
%   - Only the phases are random: the DFT amplitudes are fixed, so the
%     periodogram of rr, 2 |DFT(rr)|^2 / (fs N) for 0 < f < fs/2, equals S
%     times a deterministic factor close to 1 (rr_std^2 (N - 1)/N divided
%     by the Riemann sum of S on the grid), and the LF/HF power ratio of the
%     design is preserved exactly by the rescaling.
%   - The Gaussian lobes are sampled on the DFT grid: choose N so that the
%     bin spacing fs/N is well below c_lf and c_hf. The lobes are truncated
%     at 0 and fs/2; keep f_lf - 3 c_lf > 0 and f_hf + 3 c_hf < fs/2 for the
%     powers above to hold.
%   - Positive RR intervals are not enforced; with physiological values
%     (hr_std much smaller than hr_mean) the series stays well above zero.
%
% References:
%   - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
%     (2003). A dynamical model for generating synthetic electrocardiogram
%     signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
%     https://doi.org/10.1109/TBME.2003.808805 (method of the RR tachogram;
%     this function is an independent implementation)
%   - McSharry, P. E., & Clifford, G. D. ECGSYN: a realistic ECG waveform
%     generator (toolbox, C, Java and MATLAB/Octave), version 1.0.0.
%     PhysioNet. https://physionet.org/content/ecgsyn/1.0.0/
%   - Clifford, G. D., Azuaje, F., & McSharry, P. E. (Eds.) (2006). Advanced
%     Methods and Tools for ECG Data Analysis. Artech House, Boston.
%     ISBN 978-1-58053-966-1 (chapter 4: models for ECG and RR interval
%     processes).
%
% Revision History:
%   2026: First release
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin ~= 9
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'ecg_gen_rr_tachogram needs 9 inputs');
end
N = check_int(N);
vals = {fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio};
for k = 1 : numel(vals)
    v = vals{k};
    if ~(isnumeric(v) || islogical(v)) || ~isscalar(v) || ~isreal(v)
        error('OSET:ecg_gen_rr_tachogram:invalidInput', 'all inputs must be finite');
    end
    vals{k} = double(v);
end
[fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio] = vals{:};
check_inputs(fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio);

% Target RR statistics in s (first-order approximation of the RR std)
rr_mean = 60 / hr_mean;
rr_std = 60 * hr_std / hr_mean^2;

% One-sided design PSD (s^2/Hz): two unit-area Gaussian lobes weighted by r/(1+r) and 1/(1+r)
n_half = floor(N / 2);
f = (0 : n_half) * fs / N;
w_lf = lf_hf_ratio / (1 + lf_hf_ratio);
S = rr_std^2 * (w_lf * gauss(f, f_lf, c_lf) + (1 - w_lf) * gauss(f, f_hf, c_hf));

% DFT of the series: amplitudes sqrt(S) with uniform random phases on the positive
% frequencies below Nyquist, zero DC bin
u = rand(n_half, 1);
n_pos = floor((N - 1) / 2);
X = complex(zeros(N, 1));
X(2 : n_pos + 1) = sqrt(S(2 : n_pos + 1)).' .* exp(2i * pi * u(1 : n_pos));
% The Nyquist bin of an even N must be real: phase 0 or pi
if mod(N, 2) == 0
    if u(end) < 0.5
        X(n_half + 1) = sqrt(S(n_half + 1));
    else
        X(n_half + 1) = -sqrt(S(n_half + 1));
    end
end
% Hermitian symmetry for the negative frequencies: bin N-k is the conjugate of bin k
X(N - n_pos + 1 : N) = conj(X(n_pos + 1 : -1 : 2));
x = real(ifft(X)).';

% Exact mean and standard deviation (N - 1 normalization)
if rr_std == 0
    rr = rr_mean * ones(1, N);
    return
end
x = x - mean(x);
sx = std(x);
if ~(sx > 0)
    error('OSET:ecg_gen_rr_tachogram:zeroSpectrum', ...
        'the design spectrum is zero on the DFT grid; increase N or check fs, the lobe frequencies and widths');
end
rr = rr_mean + rr_std * x / sx;
end

function g = gauss(f, f0, c)
% Unit-area Gaussian lobe (1/Hz) centred at f0 with standard deviation c (Hz).
g = exp(-(f - f0).^2 / (2 * c^2)) / sqrt(2 * pi * c^2);
end

function N = check_int(N)
if ~(isnumeric(N) || islogical(N)) || ~isscalar(N) || ~isreal(N) || ~isfinite(N) || N ~= floor(N) || N < 2
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'N must be an integer >= 2');
end
N = double(N);
end

function check_inputs(fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio)
vals = [fs, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio];
if ~all(isfinite(vals))
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'all inputs must be finite');
end
if fs <= 0
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'fs must be > 0 (Hz)');
end
if hr_mean <= 0
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'hr_mean must be > 0 (bpm)');
end
if hr_std < 0
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'hr_std must be >= 0 (bpm)');
end
if c_lf <= 0 || c_hf <= 0
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'c_lf and c_hf must be > 0 (Hz)');
end
if ~(0 <= f_lf && f_lf < fs / 2 && 0 <= f_hf && f_hf < fs / 2)
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'f_lf and f_hf must be in [0, fs/2) (Hz)');
end
if lf_hf_ratio < 0
    error('OSET:ecg_gen_rr_tachogram:invalidInput', 'lf_hf_ratio must be >= 0');
end
end
