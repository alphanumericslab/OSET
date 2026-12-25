% example_plv - Pairwise phase locking values (PLV) of three EEG segments, from
%   their precomputed phases and from the raw signals.
%
%   References: J.-P. Lachaux et al., "Measuring phase synchrony in brain
%   signals," Hum. Brain Mapp. 8(4):194-208, 1999; R. G. Andrzejak et al.,
%   Phys. Rev. E 64:061907, 2001 (the Bonn EEG database).
%
% Revision History:
%   2017: First release (Test_PLV_PhaseSeq and Test_PLV_RawSig of the EEG
%       phase analysis toolbox)
%   2026: The two legacy scripts are one example (snake_case) on the sample
%       record eeg_0002 (legacy Z00k.txt and Z_phase.mat); plv_raw_sig
%       uses a 4 Hz stop band and 20 perturbations.
%   2026: The Bonn segments are separate recordings (chance-level PLV, now
%       said); a synthetic control (locked sinusoids, independent noise),
%       matrices on a shared scale with values, polar histograms of the
%       phase differences. Python twin:
%       python/examples/eeg/example_plv.py
%   2026: Renamed from test_plv (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Reza Sameni, 2017
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Pairwise phase locking values (PLV) of three EEG segments, from precomputed phases and raw signals
% The phase locking value (PLV) between two signals measures the consistency of their phase
% difference: $\mathrm{PLV} = |\frac{1}{N}\sum_n e^{j(\phi_1(n) - \phi_2(n))}|$, between 0 (no
% locking) and 1 (constant phase difference). It is a common measure of functional connectivity in
% EEG, and a feature of the brain-computer interface applications of Seraj and Sameni ("Robust
% electroencephalogram phase estimation with applications in brain-computer interface systems,"
% Physiol. Meas. 38(3):501-523, 2017, doi:10.1088/1361-6579/aa5bba); its reliability depends on that of the instantaneous
% phases, which the robust estimators of that paper and of Sameni and Seraj ("A robust statistical
% framework for instantaneous electroencephalogram phase and frequency estimation and analysis,"
% Physiol. Meas. 38(12):2141-2163, 2017, doi:10.1088/1361-6579/aa93a1) address.
%
% This example computes the pairwise PLVs of three EEG segments, from phases computed in advance
% (`plv_phase_seq`) and directly from the raw signals with the ZPPP phase estimator at 8 Hz
% (`plv_raw_sig`).
%
% The three segments of the sample record (Bonn EEG database, set Z: surface EEG of healthy
% volunteers with eyes open; Andrzejak et al., "Indications of nonlinear deterministic and
% finite-dimensional structures in time series of brain electrical activity", Phys. Rev. E
% 64:061907, 2001, doi:10.1103/PhysRevE.64.061907)
% are three separate recordings, not simultaneous channels: their phases cannot be locked, so any
% PLV between them is the chance level of a finite record, by construction. That level is not zero:
% with about $K = B T$ independent phase samples in a band of width $B$ (Hz) over $T$ (s), the PLV of
% independent phases is about $0.89/\sqrt{K}$ (the mean modulus of an average of $K$ random unit
% phasors), higher for narrower bands and shorter records. A synthetic control
% (two noisy sinusoids locked at 8 Hz and an independent noise) shows what locked and unlocked
% pairs look like. The PLV was introduced by Lachaux et al., "Measuring phase synchrony in brain
% signals", Hum. Brain Mapp. 8(4):194-208, 1999,
% https://doi.org/10.1002/%28SICI%291097-0193%281999%298%3A4%3C194%3A%3AAID-HBM4%3E3.0.CO%3B2-C.
%
% What to look for: the PLV matrices are symmetric with a unit diagonal. Between the Bonn segments
% the PLVs are small (chance level), whereas the locked synthetic pair has a PLV close to 1 and its
% phase differences gather around the imposed lag. The PLVs from the precomputed phases and from
% the raw signals differ because the phases are estimated with different filters. Try another
% frequency of interest.

clear
close all
clc

%% PLV matrices of the Bonn segments
% Three segments of the Bonn database (set Z, 173.61 Hz, in microvolts) and their precomputed
% phases. `PLV_raw` uses the ZPPP phase estimator at 8 Hz (band 8 +/- 2 Hz, 20 perturbed filters).
rec = load('eeg_0002.mat');
fs = rec.fs;
PLV_phase = plv_phase_seq(rec.phase_legacy); % from the precomputed phases
PLV_raw = plv_raw_sig('ZPPP', rec.data, fs, 8, 4, [], 20); % 8 Hz, from the raw signals
T = size(rec.data, 2)/fs; % s: duration of the segments
K = 4*T; % independent phase samples in the 4 Hz passband
fprintf('chance level of the PLV of independent phases: about 0.89/sqrt(%.0f) = %.2f\n', K, 0.89/sqrt(K));

%% A synthetic control
% Three signals of the same length and sampling frequency: $s_1$ an 8 Hz sinusoid (unit amplitude)
% plus white Gaussian noise of standard deviation `noise_sd`, $s_2$ the same sinusoid delayed by
% `lag` = $\pi/3$ rad plus independent noise (locked to $s_1$), and $s_3$ white Gaussian noise only
% (not locked to either). Their PLV matrix uses the conventional phase estimator ('Trad') in the
% same band.
f0 = 8.0; % Hz
noise_sd = 1.0; % noise standard deviation (the sinusoids have unit amplitude)
lag = pi/3; % imposed phase lag (rad)
n = size(rec.data, 2);
tt = (0 : n - 1)/fs;
synth = [sin(2*pi*f0*tt) + noise_sd*randn(1, n); sin(2*pi*f0*tt - lag) + noise_sd*randn(1, n); noise_sd*randn(1, n)];
PLV_synth = plv_raw_sig('Trad', synth, fs, 8, 4, [], []);
disp('PLV, Bonn segments (raw, ZPPP):'); disp(round(PLV_raw, 3));
disp('PLV, synthetic control (Trad):'); disp(round(PLV_synth, 3));

%% The three PLV matrices
% What to look for: on the same 0-1 colour scale, the off-diagonal PLVs of the Bonn segments
% (left, middle) are small, like the unlocked pairs of the synthetic control (right, pairs with
% $s_3$); only the locked synthetic pair $s_1$-$s_2$ is close to 1.
figure('Position', [50 50 1400 480]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
mats = {PLV_phase, PLV_raw, PLV_synth};
ttls = {'Bonn, precomputed phases', 'Bonn, raw signals (ZPPP, 8 Hz)', 'Synthetic control (Trad, 8 Hz)'};
labs = {'segment', 'segment', 'signal'};
for m = 1 : 3
    nexttile;
    P = mats{m};
    imagesc(P, [0 1]); axis image
    for i = 1 : 3
        for j = 1 : 3
            if P(i,j) > 0.5, col = 'k'; else, col = 'w'; end
            text(j, i, sprintf('%.2f', P(i,j)), 'HorizontalAlignment', 'center', 'Color', col);
        end
    end
    set(gca, 'XTick', 1:3, 'YTick', 1:3);
    xlabel(labs{m}); ylabel(labs{m}); title(ttls{m});
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'PLV (dimensionless)';
title(tl, 'Pairwise PLVs: chance level between separate recordings, close to 1 for a locked pair');

%%
% The Bonn PLVs from the precomputed phases (about 0.2) are higher than those from the raw signals:
% the legacy phases were computed with another filter, of unknown band. Both stay far below the
% locked synthetic pair; neither reflects a true coupling, since the segments were not recorded
% together.

%% The distribution of the phase differences
% The 8 Hz phases are estimated by `phase_est_trad` (band 8 +/- 2 Hz) and the phase differences
% are wrapped to $(-\pi, \pi]$; 2 s at each end are dropped (filter transients). The PLV is the
% length of the mean phasor of these differences.
%
% What to look for: for the locked synthetic pair (left) the differences gather around the imposed
% lag, $\phi_1 - \phi_2 = \pi/3$ (60 degrees); for two Bonn segments (right) they are spread around
% the whole circle.
keep = round(2*fs) + 1 : n - round(2*fs);
pairs = {synth(1, :), synth(2, :); rec.data(1, :), rec.data(2, :)};
ttls = {'Synthetic locked pair s_1, s_2', 'Bonn segments 1 and 2'};
plvs = [PLV_synth(1, 2), PLV_raw(1, 2)];
cols = {[0.12 0.47 0.71], [1 0.5 0.05]};
figure('Position', [50 50 1200 560]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for k = 1 : 2
    pa = phase_8hz(pairs{k, 1}, fs); pb = phase_8hz(pairs{k, 2}, fs);
    dphi = angle(exp(1j*(pa - pb)));
    dphi = dphi(keep);
    nexttile;
    polarhistogram(dphi, 36, 'FaceColor', cols{k}, 'FaceAlpha', 0.8);
    hold on
    mvec = mean(exp(1j*dphi));
    rl = rlim;
    polarplot([0 angle(mvec)], [0 abs(mvec)*rl(2)], 'k', 'LineWidth', 2);
    title(sprintf('%s\nPLV (whole record) %.2f; mean phasor length %.2f', ttls{k}, plvs(k), abs(mvec)));
end
title(tl, 'Histograms of the 8 Hz phase difference \phi_1 - \phi_2 (black line: the mean phasor, scaled)');

%%
% A locked pair concentrates its phase differences around one angle, and the mean phasor is long;
% two separate recordings spread them around the circle, and the mean phasor is short. Its residual
% length is the chance level of a finite record: it shrinks as the record gets longer.

function ph = phase_8hz(v, fs)
% Instantaneous phase (rad) of v at 8 Hz, band 8 +/- 2 Hz.
phase = phase_est_trad(v, fs, 4, 8, []);
ph = phase(8, :);
end
