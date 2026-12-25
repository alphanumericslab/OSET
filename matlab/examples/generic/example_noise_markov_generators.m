% example_noise_markov_generators - Colored (1/f^beta) noise, and a two-state Markov model of the beat-to-beat R-peak amplitude fluctuations of an ECG.
%
%   colored_noise_gen generates Gaussian noise with a 1/f^beta power
%   spectrum (white, pink and brown noise), whose spectral exponent is
%   measured back. amp_seq_to_stm counts the high/low transitions of the
%   R-peak amplitudes of an ECG (a first-order two-state Markov chain), and
%   markov_model_next_state_gen draws a synthetic sequence of states from
%   the estimated transition probabilities.
%
% Revision History:
%   2026: First release. Python twin: python/examples/generic/example_noise_markov_generators.py
%   2026: Welch power spectral densities (Hann windows) instead of raw
%       periodograms for the colored noises.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Colored (1/f^beta) noise, and a two-state Markov model of the beat-to-beat R-peak amplitude fluctuations
% Many biosignal backgrounds (EEG activity, baseline drifts, electrode noise) have a power spectrum
% that decays as 1/f^beta: white noise (beta = 0) has the same power at every frequency, pink noise
% (beta = 1) the same power in every octave, and brown noise (beta = 2) is a random walk. Beat-to-beat
% fluctuations, on the other hand, are sequences of discrete events: whether each R peak is higher or
% lower than the previous one can be modeled by a two-state Markov chain, whose transition matrix
% tells alternating patterns (large off-diagonal probabilities, as in T-wave alternans) from slow
% modulations (large diagonal probabilities, as with respiration), and from which synthetic
% sequences can be drawn.
%
% What to look for: the measured spectral exponents close to 0, 1 and 2 (within about 0.1 for one
% realization), and the transition
% probabilities of the R-peak amplitudes. Try a longer record, or the T-wave amplitudes.
%
% Notes on MATLAB/Python: colored_noise_gen draws Gaussian numbers (randn), whose stream differs
% between MATLAB and NumPy: the noises differ between the two languages (statistically, not sample
% by sample, equivalent), and the measured exponents may differ in their last digit. The Markov draws use
% rand and are identical.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Colored noise
% colored_noise_gen(sd, Len, fs, beta) returns Len samples of zero mean and standard deviation sd.
% For each beta, the power spectral density is estimated by Welch's method (2048-sample Hann windows,
% 2.05 s, with 50 % overlap: 15 averaged segments, a resolution of about 0.5 Hz), and the exponent is
% measured back as minus the slope of the log PSD against the log frequency (least squares between 1
% and 100 Hz, with fs = 1 kHz). The Hann window is used because its leakage falls fast enough not to
% fill the steep spectrum of beta = 2.
%
% What to look for: left, 2 s of each noise (the larger beta, the slower the fluctuations); right,
% their Welch PSDs with the fitted lines (dashed): straight lines of slope -beta on log-log axes. The
% averaging of the Welch estimate makes the lines visible, which the raw periodogram (a spread of about
% 10 dB around them) hides.
rng(0);
fs = 1000;                           % Hz
n_samples = 2^14;                         % samples (16.4 s)
sd = 1;                              % a.u.
band = [1, 100];                     % Hz: the band of the slope fit
t_n = (0:n_samples-1)/fs;            % s
colors = lines(3);
n_win = 2048;                        % samples: Welch window (2.05 s)
figure('Units', 'inches', 'Position', [1 1 14 5]);
colororder(gcf, line_colors);
for beta = [0 1 2]
    n = colored_noise_gen(sd, n_samples, fs, beta);
    [p, f] = pwelch(n, hann(n_win, 'periodic'), n_win/2, n_win, fs);   % a.u.^2/Hz
    k = f >= band(1) & f <= band(2);
    c = polyfit(log10(f(k)), log10(p(k)), 1);
    fprintf('beta = %d: measured exponent %.1f, SD %.2f a.u.\n', beta, -c(1), std(n));
    subplot(121); plot(t_n, n - 5*beta, 'Color', colors(beta+1, :)); hold on
    subplot(122); loglog(f(2:end), p(2:end), 'Color', [colors(beta+1, :), 0.6]); hold on
    loglog(f(k), 10.^polyval(c, log10(f(k))), '--', 'Color', colors(beta+1, :)*0.6, 'LineWidth', 2);
end
subplot(121); xlim([0 2]); grid; xlabel('time (s)'); ylabel('a.u. (offset by 5 per beta)');
title('Colored noise, beta = 0, 1, 2 (top to bottom): slower fluctuations as beta grows');
subplot(122); grid on; grid minor; xlabel('frequency (Hz)'); ylabel('PSD (a.u.^2/Hz)');
legend('beta = 0', 'fit', 'beta = 1', 'fit', 'beta = 2', 'fit', 'Location', 'southwest');
title('Welch PSDs: straight lines of slope -beta on log-log axes (fits dashed)');

%% R-peak amplitudes and their transition matrix
% The R peaks of lead II of the PTB record ecg_0011 (60 s, fs = 1 kHz, in mV) are detected by
% peak_det_likelihood after the baseline (a zero-phase lowpass at 1 Hz) is removed. amp_seq_to_stm
% counts the transitions between the 'low' (amplitude decreasing) and 'high' (increasing) states of
% the R-peak amplitudes; normalizing its rows gives the transition probabilities.
rec = load('ecg_0011.mat');
fs_ecg = rec.fs;                     % Hz
ecg = rec.data(2, :);                % mV: lead II
ecg = ecg - lp_filter_zero_phase(ecg, 1/fs_ecg);
[~, ~, r_peaks] = peak_det_likelihood(ecg, fs_ecg);
amps = ecg(r_peaks);                 % mV
fprintf('%d beats, R-peak amplitude %.3f +- %.3f mV\n', length(amps), mean(amps), std(amps));
counts = amp_seq_to_stm(amps);
stm = counts ./ sum(counts, 2);
fprintf('transition counts (low->low, low->high, high->low, high->high): %s\n', sprintf('%d ', counts'));
fprintf('transition probabilities: %s\n', sprintf('%.2f ', stm'));

%% Synthetic state sequence
% markov_model_next_state_gen draws the next state from the row of the current state (inverse
% transform sampling of a uniform random number, rand after rng(0)). 40 states are drawn from the
% 'low' state; they are printed as 0 (low) and 1 (high), the states 1 and 2 of MATLAB (0 and 1 of
% Python). The figure shows the R-peak amplitudes with their state (up: 'high', down: 'low') and
% the state sequences of the data and of the simulation: the amplitudes rise and fall with a regular
% period of about 4 beats (most likely the respiratory modulation of the QRS amplitude), which a first-order Markov
% chain, with no memory beyond one beat, reproduces only in its rate of changes.
rng(0);
n_states = 40;
state = 1;                           % MATLAB state 1: 'low'
states = zeros(1, n_states);
for k = 1:n_states
    state = markov_model_next_state_gen(stm, state);
    states(k) = state;
end
fprintf('simulated states: %s\n', sprintf('%d', states - 1));
fprintf('fraction of changes: %.2f (the data: %.2f)\n', mean(diff(states) ~= 0), ...
    (counts(1, 2) + counts(2, 1))/sum(counts(:)));
data_states = double(diff(amps) >= 0);   % 1: high (the next amplitude is not lower), 0: low
figure('Units', 'inches', 'Position', [1 1 14 7]);
colororder(gcf, line_colors);
subplot(211); plot(1:length(amps), amps, 'k-'); hold on
up = [data_states, NaN] == 1;  down = [data_states, NaN] == 0;
plot(find(up), amps(up), 'b^', 'MarkerFaceColor', 'b'); plot(find(down), amps(down), 'rv', 'MarkerFaceColor', 'r');
grid; xlabel('beat'); ylabel('R-peak amplitude (mV)'); legend('amplitude', 'high (next one higher)', 'low (next one lower)', 'Location', 'eastoutside');
title('R-peak amplitudes of lead II and their high/low states');
subplot(212); stairs(0:length(data_states)-1, data_states + 1.5, 'k'); hold on
stairs(0:n_states-1, states - 1, 'm');
yticks([0 1 1.5 2.5]); yticklabels({'low', 'high', 'low', 'high'}); ylim([-0.3 2.8]); grid
xlabel('step'); legend('data', 'simulated (Markov model)', 'Location', 'eastoutside');
title('State sequences: the Markov model reproduces the rate of changes, not the regular rhythm of the data');
