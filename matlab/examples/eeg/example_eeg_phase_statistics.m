% example_eeg_phase_statistics - The statistical framework of the EEG phase
%   analysis toolbox: Rayleigh and Rician envelope distributions and the
%   phase distribution, the phasor of a low- and high-amplitude narrowband
%   signal, and the ROC curves of the envelope detector.
%
% Revision History:
%   2017: First release (Test_StstclFrmwrk_AmpPhase_Distributions,
%       Test_StstclFrmwrk_Example_LowAmp and Test_StstclFrmwrk_ROCCurves of
%       the EEG phase analysis toolbox)
%   2026: The three legacy scripts are one example (snake_case). The ROC
%       curves are computed from their closed form (the detection
%       probability is the Rician tail above the threshold of each false
%       alarm probability) instead of rocpfa (Phased Array System Toolbox);
%       the phasors are plotted with polarplot. Python twin:
%       python/examples/eeg/example_eeg_phase_statistics.py
%   2026: Narration tied to the statistical framework of the references
%       (cited in full in the Overview); the high-amplitude phasor interval
%       is 0.28 to 0.36 s (was 0.25 to 0.52 s, which contains the
%       low-amplitude interval).
%   2026: Renamed from test_eeg_phase_statistics (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Reza Sameni, 2017
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% This example illustrates the statistical framework of Sameni and Seraj [1], the basis of the EEG
% phase analysis toolbox. A narrowband EEG component is modeled as a rhythm, a sinusoid of amplitude
% $X$, plus the background activity that falls in the same band, modeled as a narrowband Gaussian
% noise of variance $\sigma^2$ (its analytic signal is a circular complex Gaussian noise). Then:
%
% * the envelope of the noise alone follows a Rayleigh distribution, with its mode at $\sigma$;
% * the envelope of the rhythm in noise follows a Rician distribution, centered near $X$ when $X$ is
%   large compared with $\sigma$;
% * the deviation of the instantaneous phase from the phase of the rhythm has a distribution set by
%   the single parameter $X/\sqrt{2\sigma^2}$, an SNR of the analytic signal: it concentrates around
%   zero as this SNR increases and tends to the uniform distribution on $[-\pi, \pi)$ as it
%   decreases.
%
% The last point is why the instantaneous phase, and its derivative the instantaneous frequency, are
% unreliable in the low-amplitude epochs of the EEG (the low-amplitude analytic signal, LAAS, epochs
% of [2]): where the envelope is small compared with the background, the phase is close to random.
% The same distributions give the performance of an envelope detector, which decides whether the
% rhythm is present (and therefore whether its phase is meaningful) by comparing the envelope with a
% threshold: its receiver operating characteristic (ROC) curves, the probability of detection
% versus the SNR for a given probability of false alarm.
%
% What to look for: the areas under the densities are close to 1 (a numerical check); the phase
% densities flatten as the noise variance grows; the phasor of a low-amplitude segment wanders around
% the origin while that of a high-amplitude segment stays at a large radius with a slowly changing
% angle; detection requires a higher SNR for a lower false alarm probability. The robust estimators
% of the toolbox (`phase_est_zppp`, `phase_est_tfp`) and the SNR of the analytic signal are shown in
% example_eeg_phase_estimation, example_eeg_phase_features and example_eeg_phase_snr.
%
% References:
%
% 1. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
%    phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
%    pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
% 2. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
%    brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%    https://doi.org/10.1088/1361-6579/aa5bba

clear
close all
clc

%% Envelope and phase distributions
% The first figure shows the Rayleigh densities of the envelope $r$ of the noise alone and the Rician
% densities of the envelope of the rhythm in noise, for the noise variances $\sigma^2$ = 0.2, 1 and 2.5
% and the rhythm amplitude $X = 4.5$ (arbitrary amplitude units): as $\sigma^2$ grows, the Rayleigh
% densities widen and the Rician densities, centered near $X$, widen and shift towards larger values.
% The second figure shows the densities of the phase deviation $\Delta\phi$ (rad) for $\sigma^2$ = 1, 2,
% 5, 10, 20 and 100, that is $X/\sqrt{2\sigma^2}$ from 3.2 down to 0.32: the narrow peak at zero of the
% high SNRs flattens towards the uniform density $1/(2\pi)$. The printed areas (Rayleigh, Rician) are
% a numerical check.
% Envelope and phase distributions
nvar = [0.2 1 2.5];
nvar2 = [1 2 5 10 20 100];
X = 4.5;
r = 0:.001:10;
phi = -pi:.001:pi;
RayleighD = zeros(length(nvar), length(r));
RicianD = zeros(length(nvar), length(r));
for k = 1 : length(nvar)
    RayleighD(k, :) = r./nvar(k).*exp(-r.^2./(2*nvar(k)));
    RicianD(k, :) = r./nvar(k).*exp(-(r.^2 + X^2)./(2*nvar(k))).*besseli(0, X*r/nvar(k));
end
PhaseD = zeros(length(nvar2), length(phi));
for k = 1 : length(nvar2)
    a = X/sqrt(2*nvar2(k));
    PhaseD(k, :) = (exp(-a^2) + a*sqrt(pi)*cos(phi).*exp(-a^2*sin(phi).^2).*erfc(-a*cos(phi)))/2/pi;
end
areas = [sum(RayleighD, 2)*(r(2) - r(1)), sum(RicianD, 2)*(r(2) - r(1))] % close to 1
figure
plot(r, RayleighD', 'linewidth', 2);
hold on
plot(r, RicianD', 'linewidth', 2);
grid
axis([min(r) max(r) 0 1.5]);
xlabel('r_n');
ylabel('f(r_n|\sigma_n^2) and f(A_n|X_n,\sigma_n^2)');
text([1 5], [1.3 0.8], {'Background EEG (Rayleigh)', 'Foreground + Background EEG (Rician)'});
figure
plot(phi, PhaseD', 'linewidth', 2);
grid
xlim([-3 3]);
xlabel('\Delta\phi_n');
ylabel('f(\Delta\phi_n|X_n,\sigma_n^2)');

%% A narrowband signal in noise
% A 20 Hz carrier with a slowly varying frequency (19 to 21 Hz) and an amplitude that changes sign, in
% white noise (SNR 25 dB, sampled at 400 Hz); its analytic signal by the Hilbert transform. The figure
% shows the signal and its envelope (top), the instantaneous phase relative to the 20 Hz carrier (rad,
% middle) and the instantaneous frequency against the true one (Hz, bottom). Even at 25 dB, where the
% envelope passes close to zero, the phase jumps (by $\pi$ at a sign change of the amplitude) and the
% instantaneous frequency spikes far outside the 19 to 21 Hz range: the local SNR of the analytic
% signal is low there, although the SNR of the whole signal is high.
% A narrowband signal with a time-varying amplitude and frequency in noise
fs = 400;
snr = 25;
N = round(2.0*fs);
f0 = 20;
t = (0:N-1)/fs;
f = 1*sin(2*pi*.8*t) + f0;
A = sin(2*pi*1.1*t) + 0.7*sin(2*pi*3.3*t + pi/3);
s = A.*sin(2*pi*cumsum(f)/fs);
x = s + sqrt(var(s)/10^(snr/10))*randn(1, N);
xa = hilbert(x);
ph = unwrap(atan2(imag(xa), real(xa)));
theta = ph - 2*pi*f0*t;
fhat = fs*diff(ph([1 1:N]))/2/pi;
figure('Units', 'inches', 'Position', [1 1 14 7.2]);
subplot(311);
plot(t, x);
hold on;
plot(t, abs(xa), 'r--', 'linewidth', 2);
grid
ylabel('Amplitude');
subplot(312);
plot(t, theta, 'linewidth', 2);
grid
ylabel('IP (rad)');
subplot(313);
plot(t, fhat, 'r');
hold on;
plot(t, f, 'b--', 'linewidth', 2);
grid
ylim([-20 75]);
xlabel('time(s)');
ylabel('IF (Hz)');

%% The phasor at low and high amplitudes
% Polar plots of the analytic signal relative to the carrier (angle: the phase of the middle panel
% above; radius: the envelope), over 20 ms where the envelope is close to zero (0.41 to 0.43 s, left)
% and over 80 ms where it is large (0.28 to 0.36 s, right). At a high amplitude the phasor stays in a
% small cluster at a large radius: its angle, the phase relative to the carrier, changes slowly and
% little. At a low amplitude it wanders around the origin and its angle changes erratically: the
% regime of the flat phase densities of the first section.
I1 = round(0.41*fs):round(0.43*fs); % low amplitude
I2 = round(0.28*fs):round(0.36*fs); % high amplitude
figure
subplot(121);
polarplot(theta(I1), abs(xa(I1)), 'b-o');
title('Phasor Representation in Low-amplitude')
subplot(122);
polarplot(theta(I2), abs(xa(I2)), 'b-o');
title('Phasor Representation in High-amplitude')

%% ROC curves of the envelope detector
% The envelope detector declares the rhythm present when the envelope exceeds a threshold. For a
% unit-variance noise, the probability of false alarm $P_{fa}$ (the Rayleigh tail above the
% threshold $T$) gives $T = \sqrt{-2 \ln P_{fa}}$, and the probability of detection is the Rician tail
% above $T$; the SNR is $X^2/(2\sigma^2)$ in dB. The curves show that a lower false alarm probability
% requires a higher SNR for the same detection probability: about 12 dB for a 90% detection at
% $P_{fa} = 10^{-4}$ (read from the plot).
% ROC curves of the envelope (nonfluctuating noncoherent) detector
pfa = [1e-1 1e-2 1e-3 1e-4 1e-5 1e-6 1e-8]; % false alarm probabilities
snr_db = -5:.25:20;
rr = 0:.001:40;
pd = zeros(length(pfa), length(snr_db));
for i = 1 : length(pfa)
    T = sqrt(-2*log(pfa(i))); % threshold of the unit-variance Rayleigh envelope
    for j = 1 : length(snr_db)
        a = sqrt(2*10^(snr_db(j)/10));
        rician = rr.*exp(-(rr - a).^2/2).*besseli(0, a*rr, 1); % scaled Bessel function
        pd(i, j) = trapz(rr(rr >= T), rician(rr >= T));
    end
end
figure
plot(snr_db, pd', 'linewidth', 2);
grid
xlabel('Signal-to-Noise Ratio (dB)');
ylabel('Probability of Detection (p_d)');
legend(cellstr(num2str(pfa', 'P_{fa} = %g')), 'Location', 'southeast');
