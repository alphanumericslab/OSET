% example_ecg_electrode_swap - The electrode-to-lead matrix of the standard ECG,
%   used to simulate the effect of exchanged limb electrodes on a 12-lead
%   recording.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/ecg/example_ecg_electrode_swap.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The electrode-to-lead matrix of the standard ECG and the effect of exchanged limb electrodes
% The 12 leads of the standard ECG are linear combinations of the potentials of nine electrodes: the right arm
% (RA), the left arm (LA), the left leg (LL) and the six precordial electrodes (V1 to V6). With the electrode
% potentials in a vector $e$ and the leads in a vector $x$,
%
% $$x = A e,$$
%
% where `ecg_electrode_to_lead_matrix` returns $A$ and its pseudo-inverse $A^{+}$. The pseudo-inverse maps a
% recording back to its electrode potentials (relative to their average, which the leads do not see), so the
% recording that *would have been obtained* with two electrodes exchanged is
%
% $$x_{swap} = A P A^{+} x,$$
%
% where $P$ permutes the electrodes. Exchanged limb electrodes are a common recording error, and each exchange
% has a signature in the limb leads, which this example reproduces on a real 12-lead ECG.
%
% What to look for: with the arm electrodes exchanged, lead I is inverted, leads II and III are exchanged, aVR and
% aVL are exchanged, and aVF does not change; with the right arm and left leg electrodes exchanged, lead II is
% inverted, leads I and III are exchanged and inverted, aVR and aVF are exchanged, and aVL does not change. The
% precordial leads do not change in either case.
%
% Reference: P. Kligfield et al. (2007), Recommendations for the standardization and interpretation of the
% electrocardiogram: part I: the electrocardiogram and its technology, Circulation, 115(10), 1306-1324,
% doi:10.1161/CIRCULATIONAHA.106.180200.

clear
close all
clc

%% The matrix and the data
% The sample record ecg_0006 (PTB-XL, 12 leads in the order I, II, III, aVR, aVL, aVF, V1 to V6, 10 s at
% 500 Hz) is converted to mV with the ADC gains of the record. $A$ is 12 x 9 with rank 8: its rows sum to zero,
% and the 12 leads have only 8 independent combinations. `consistency` is the RMS difference (mV) between the
% recorded leads and their projection $A A^{+} x$ on the leads that nine electrodes can produce: it is at the
% level of the 1 uV resolution of the record, which shows that the recorded limb leads satisfy Einthoven's and
% Goldberger's relations.
rec = load('ecg_0006.mat');
fs = rec.fs; % Hz
leads = (rec.data - rec.adc_zero') ./ rec.adc_gain'; % mV
lead_names = strsplit(rec.channel_names, ',');
t = (0 : size(leads, 2) - 1) / fs; % s
[A, A_pinv] = ecg_electrode_to_lead_matrix(12);
consistency = sqrt(mean((leads - A * A_pinv * leads).^2, 'all')); % mV
fprintf('A: %d x %d, rank %d\n', size(A, 1), size(A, 2), rank(A));
fprintf('RMS difference between the leads and their projection: %.2f uV\n', 1e3 * consistency);

%% Exchanging two electrodes
% The electrode columns are RA, LA, LL, V1 to V6. `swap_la_ra` and `swap_ra_ll` are the 12 x 12 matrices
% $A P A^{+}$ of the two exchanges, applied to the recorded leads.
electrodes = {'RA', 'LA', 'LL', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
swap_la_ra = swap_matrix(A, A_pinv, electrodes, 'LA', 'RA');
swap_ra_ll = swap_matrix(A, A_pinv, electrodes, 'RA', 'LL');
leads_la_ra = swap_la_ra * leads; % mV
leads_ra_ll = swap_ra_ll * leads; % mV

%% The signatures, numerically
% The largest difference (uV) between each lead of the exchanged recording and the lead (with its sign) that
% the textbook rule names.
lead = @(name) leads(strcmp(lead_names, name), :);
la_ra_rule = [-lead('I'); lead('III'); lead('II'); lead('aVL'); lead('aVR'); lead('aVF')];
ra_ll_rule = [-lead('III'); -lead('II'); -lead('I'); lead('aVF'); lead('aVL'); lead('aVR')];
err_la_ra = max(abs(leads_la_ra(1 : 6, :) - la_ra_rule), [], 'all'); % mV
err_ra_ll = max(abs(leads_ra_ll(1 : 6, :) - ra_ll_rule), [], 'all'); % mV
err_precordial = max(max(abs(leads_la_ra(7 : 12, :) - leads(7 : 12, :)), [], 'all'), ...
    max(abs(leads_ra_ll(7 : 12, :) - leads(7 : 12, :)), [], 'all'));
fprintf('LA-RA exchange: largest difference from the rule %.2f uV\n', 1e3 * err_la_ra);
fprintf('RA-LL exchange: largest difference from the rule %.2f uV\n', 1e3 * err_ra_ll);
fprintf('precordial leads: largest change %.2f uV\n', 1e3 * err_precordial);

%% Arm electrodes exchanged
% The six limb leads over 2.5 s (mV): as recorded (gray) and with the LA and RA electrodes exchanged (red).
% What to look for: lead I is upside down (a negative P wave and QRS complex in lead I are the usual sign of
% this error), II and III have exchanged their waveforms, as have aVR and aVL; aVF is unchanged.
plot_limb_leads(t, leads, leads_la_ra, lead_names, 'Limb leads with the left arm and right arm electrodes exchanged');

%% Right arm and left leg electrodes exchanged
% The same six leads with the RA and LL electrodes exchanged (red). What to look for: lead II is upside down,
% I and III are exchanged and upside down, aVR and aVF have exchanged their waveforms (aVR is now upright, which
% it never is in a correctly recorded sinus rhythm); aVL is unchanged.
plot_limb_leads(t, leads, leads_ra_ll, lead_names, 'Limb leads with the right arm and left leg electrodes exchanged');

function S = swap_matrix(A, A_pinv, electrodes, first, second)
% Lead-to-lead matrix of a recording with the electrodes first and second exchanged
order = 1 : numel(electrodes);
i = find(strcmp(electrodes, first));
j = find(strcmp(electrodes, second));
order([i, j]) = [j, i];
P = eye(numel(electrodes));
S = A * P(order, :) * A_pinv;
end

function plot_limb_leads(t, leads, swapped, lead_names, fig_title)
% The six limb leads as recorded and with two electrodes exchanged
win = t < 2.5;
figure('Position', [50, 100, 1300, 550]);
tl = tiledlayout(2, 3);
ax = gobjects(1, 6);
for k = 1 : 6
    ax(k) = nexttile;
    plot(t(win), leads(k, win), 'Color', [0.6, 0.6, 0.6], 'LineWidth', 2.5); hold on
    plot(t(win), swapped(k, win), 'r', 'LineWidth', 1);
    title(['lead ', lead_names{k}]);
    grid on
    if k == 1, legend('as recorded', 'electrodes exchanged', 'Location', 'northeast'); end
    if mod(k, 3) == 1, ylabel('amplitude (mV)'); end
    if k > 3, xlabel('time (s)'); end
end
linkaxes(ax, 'xy');
title(tl, fig_title);
end
