% example_ecg_gen_twa2 - Multichannel T-wave alternans from a two-state dipole model, with phase reversals.
%
% Revision History:
%   2008: First release.
%   2026: 12-lead projection (Dower), Markov chains with and without phase reversals, the beat-type
%       sequence, the T-wave amplitude per beat, and the even/odd amplitude against the up/down STM.
%   2026: Renamed from test_ecg_gen_twa2 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Multichannel T-wave alternans from a two-state dipole model, and the effect of an alternans phase reversal
% `vcg_gen_abnormal` generates a vectorcardiogram (VCG) whose beats switch between beat types, each
% with its own Gaussian dipole model, according to a Markov chain with state transition matrix `STM`
% (S_ij: probability of going from state i to state j at the next beat), as in the artificial vector
% model of Clifford, Nemati and Sameni (2010). Here state 0 (MATLAB 1) is the normal beat A and
% state 1 (MATLAB 2) a beat B with smaller T-wave kernels on the x, y and z axes, and the VCG is
% projected on the 12 standard leads with the Dower matrix.
%
% How this example differs from `example_ecg_gen_twa1`: there, `ecg_gen_twa` scales the T-wave segment
% of a single-channel ECG; here every beat type is a complete dipole model, so the alternans appears
% in all leads at once with a lead-dependent amplitude, and a Markov chain with non-zero diagonal
% probabilities produces phase reversals of the alternans (ABAB becoming ABBA...), as after an
% ectopic beat.
%
% The phase reversals are the point of the example. An even/odd average of the T-wave amplitudes (the
% idea behind time-domain TWA estimates such as `t_wave_alternans_index`) assumes the same phase over
% the whole record: across a reversal the even and odd beats swap their roles and the estimate
% shrinks. The up/down state transition matrix (STM) of the beat-to-beat T-wave changes
% (`amp_seq_to_stm`), the detector of Koscova et al. (2026), only counts local changes, so a few
% reversals barely move it. The STM corner cases (alternation, slow sinusoid, Brownian motion, white
% noise) are shown in `example_ecg_gen_twa1`.
%
% What to look for: the beat-type sequence under the ECG with the phase reversals marked; the T-wave
% amplitude per beat changes its ABAB phase at each reversal; with reversals the even/odd amplitude
% drops well below the true alternans amplitude, while the STM stays close to the corner of perfect
% alternation.
%
% References: Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model for
% generating abnormal electrocardiographic rhythms. Physiological Measurement, 31(5), 595-609,
% doi:10.1088/0967-3334/31/5/001. Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., &
% Sameni, R. (2026). A noise-robust model-based approach to T-wave amplitude measurement and
% alternans detection. IEEE Transactions on Biomedical Engineering, 73(5), 1828-1838,
% doi:10.1109/TBME.2025.3616055. Dower, G. E., Machado, H. B., & Osborne, J. A. (1980). On deriving
% the electrocardiogram from vectorcardiographic leads. Clinical Cardiology, 3, 87-95,
% doi:10.1002/clc.1980.3.2.87.

clc
close all
clear

%% Parameters
% 60 s at 500 Hz, a constant heart rate of 0.9 Hz (54 bpm) and an initial phase of -π/3 rad.
N = 30000; fs = 500;
F = 0.9; % heart rate (Hz)
teta0 = -pi / 3; % initial phase (rad)

%% The two beat models
% Both beat types use the VCG kernels shared by the modeling examples (`_dipole`; amplitudes in mV,
% widths and centres in rad). In state 1 (B) the largest T-wave kernel of each axis is reduced:
% x from 0.39 to 0.29 mV, y from 0.08 to 0.01 mV and z from -0.35 to -0.25 mV.
tetai(1).x = [-1.09, -0.83, -0.19, -.07, 0, .06, 0.22, 1.2, 1.42, 1.68, 2.9];
alphai(1).x = [0.03, .08, -0.13, .85, 1.11, .75, 0.06, 0.1, 0.17, 0.39, .03];
bi(1).x = [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.6040, 0.3020, 0.1812, .5];
tetai(1).y = [-1.1, -0.9, -0.76, -0.11, -.01, 0.065, 0.8, 1.58, 2.9];
alphai(1).y = [0.035, 0.015, -0.019, 0.32, .51, -0.32, 0.04, 0.08, .014];
bi(1).y = [0.07, .07, 0.04, 0.055, 0.037, 0.0604, 0.450, 0.3, .5];
tetai(1).z = [-1.1, -0.93, -0.7, -.4, -0.15, .095, 1.05, 1.25, 1.55, 2.8];
alphai(1).z = [-0.03, -0.14, -0.035, .045, -0.4, .46, -.12, -.2, -.35, -.035];
bi(1).z = [.03, .12, .04, .4, .045, .05, .8, .4, .2, .4];
tetai(2) = tetai(1); bi(2) = bi(1); alphai(2) = alphai(1);
alphai(2).x(10) = 0.29; alphai(2).y(8) = 0.01; alphai(2).z(9) = -0.25;
% Dower transform from the Frank XYZ leads to the 12 standard leads (Dower et al., 1980, Table I)
LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
DOWER = [0.632 -0.235 0.059; 0.235 1.066 -0.132; -0.397 1.301 -0.191; -0.434 -0.415 0.037;
    0.515 -0.768 0.125; -0.081 1.184 -0.162; -0.515 0.157 -0.917; 0.044 0.164 -1.387;
    0.882 0.098 -1.277; 1.213 0.127 -0.601; 1.125 0.127 -0.086; 0.831 0.076 0.230];

%% State transitions
% Two chains starting with an A beat (state 0; MATLAB 1): exact alternation, and an alternation
% with a probability of 0.05 per beat of repeating the same beat type (a phase reversal of the
% alternans). The Markov draws are uniform numbers after `rng(3)`, identical in MATLAB and Python;
% since `vcg_gen_abnormal` does not return its states, the state sequence is replayed from the same
% seed at the phase wraps (beat starts).
case_names = {'exact alternation', 'alternation with phase reversals'};
STMs = {[0 1; 1 0], [0.05 0.95; 0.95 0.05]};
S0 = 1; seed = 3;
ecg = cell(1, 2); states = cell(1, 2); r_peaks = cell(1, 2);
for c = 1 : 2
    rng(seed);
    [dipole, phi] = vcg_gen_abnormal(N, fs, F, alphai, bi, tetai, teta0, STMs{c}, S0);
    ecg{c} = DOWER * [dipole.x; dipole.y; dipole.z]; % 12 leads (mV)
    % Replay of the beat types drawn by vcg_gen_abnormal (one draw at every phase wrap)
    rng(seed);
    st = S0;
    for k = 1 : sum(diff(phi) < 0)
        st(end + 1) = markov_model_next_state_gen(STMs{c}, st(end)); %#ok<SAGROW>
    end
    states{c} = st - 1; % 0: A, 1: B (as in Python)
    r_peaks{c} = find(phi(2 : end) >= 0 & phi(1 : end - 1) < 0) + 1; % R-peaks: the phase crosses 0
end
t = (0 : N - 1) / fs;
st_rev = states{2};
reversals = find(st_rev(2 : end) == st_rev(1 : end - 1)) + 1; % beats repeating the previous type
fprintf('%d beats; phase reversals at beats [%s] (1-based)\n', length(st_rev), strjoin(compose('%d', reversals), ', '));

%% T-wave amplitude per beat
% The lead with the largest A - B difference of the T-wave is analysed. The T-wave amplitude of a
% beat is the mean over 80 ms around the T-wave peak delay of the mean A beat, minus the mean over
% the 20 ms before the QRS onset (taken 60 ms before the R-peak), in µV: the definition of
% `t_wave_alternans_index`. Beats that are incomplete at the ends of the record are left out.
pre = round(0.1 * fs); post = round(0.6 * fs);
seg_t = (-pre : post - 1) / fs;
t_mask = seg_t >= 0.15;
hw = round(0.04 * fs); q_off = round(0.06 * fs); ref_len = round(0.02 * fs);
x_ex = ecg{1}; r_ex = r_peaks{1}; st_ex = states{1};
% R-peak k lies in beat k (the record starts at -π/3, before the first R-peak)
full = find(r_ex - pre >= 1 & r_ex + post - 1 <= N);
mean_a = zeros(12, pre + post); mean_b = zeros(12, pre + post);
ia = full(st_ex(full) == 0); ib = full(st_ex(full) == 1);
for r = r_ex(ia), mean_a = mean_a + x_ex(:, r - pre : r + post - 1) / length(ia); end
for r = r_ex(ib), mean_b = mean_b + x_ex(:, r - pre : r + post - 1) / length(ib); end
[~, lead] = max(max(abs(mean_a(:, t_mask) - mean_b(:, t_mask)), [], 2));
t_idx = find(t_mask);
[~, i] = max(abs(mean_a(lead, t_mask)));
kt = t_idx(i);
d_t = kt - 1 - pre; % T-wave peak delay (samples)
fprintf('analysed lead %s: T-wave peak %.0f ms after the R-peak\n', LEADS{lead}, 1000 * d_t / fs);
t_amplitudes = @(x, peaks) arrayfun(@(r) 1000 * (mean(x(r + d_t - hw : r + d_t + hw)) - ...
    mean(x(r - q_off - ref_len : r - q_off - 1))), peaks); % T-wave amplitude (µV) of x (mV) at the R-peaks

ta = cell(1, 2); sts = cell(1, 2); rr = cell(1, 2);
for c = 1 : 2
    r = r_peaks{c};
    keep = r - q_off - ref_len >= 1 & r + post - 1 <= N;
    st = states{c}(1 : length(r));
    rr{c} = r(keep); sts{c} = st(keep);
    ta{c} = t_amplitudes(ecg{c}(lead, :), rr{c});
end
CA = [0.84 0.15 0.16]; CB = [0.12 0.47 0.71]; % colours of the A and B beats
AB = 'AB';

% **Figure 1.** Five seconds of six leads (mV, each on its own scale) with the beat type above every
% beat, for the exact alternation: the T-wave alternates in all leads, with a lead-dependent amplitude.
show = [2, 7, 8, 9, 10, 12]; % II, V1, V2, V3, V4, V6
win = t >= 5 & t < 10;
figure('Position', [50 50 1400 1400]);
ax = gobjects(1, length(show));
for m = 1 : length(show)
    ax(m) = subplot(length(show), 1, m);
    x = x_ex(show(m), win);
    span = max(x) - min(x);
    plot(t(win), x, 'LineWidth', 1);
    hold on
    for k = find(win(r_ex))
        if st_ex(k) == 0, col = CA; else, col = CB; end
        text(t(r_ex(k)), max(x) + 0.15 * span, AB(st_ex(k) + 1), 'HorizontalAlignment', 'center', ...
            'FontWeight', 'bold', 'Color', col);
    end
    ylim([min(x) - 0.1 * span, max(x) + 0.4 * span]);
    ylabel([LEADS{show(m)} ' (mV)']);
    grid on
end
title(ax(1), '12-lead TWA of the two-state dipole model (six leads shown; A: normal beat, B: smaller T-wave)');
xlabel(ax(end), 'Time (s)');
linkaxes(ax, 'x');

% **Figure 2.** The phase reversals: the analysed lead with the beat types above the beats (top),
% the beat-type sequence (middle) and the T-wave amplitude per beat (bottom, µV), for the chain with
% reversals; the dashed lines mark the beats that repeat the previous type.
r_rev = rr{2}; rp = r_peaks{2};
if isempty(reversals), k_mid = floor(length(r_rev) / 2); else, k_mid = reversals(1); end
zoom = t >= t(rp(k_mid)) - 3 & t < t(rp(k_mid)) + 3;
x = ecg{2}(lead, zoom);
span = max(x) - min(x);
figure('Position', [50 50 1400 1400]);
subplot(6, 1, 1 : 3);
plot(t(zoom), x, 'LineWidth', 1);
hold on
for k = find(zoom(rp))
    if st_rev(k) == 0, col = CA; else, col = CB; end
    text(t(rp(k)), max(x) + 0.15 * span, AB(st_rev(k) + 1), 'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', 'Color', col);
    if ismember(k, reversals)
        xline(t(rp(k)), 'k--');
    end
end
ylim([min(x) - 0.1 * span, max(x) + 0.4 * span]);
xlabel('Time (s)');
ylabel([LEADS{lead} ' (mV)']);
title(['Lead ' LEADS{lead} ' around the first phase reversal']);
grid on
ax = gobjects(1, 2);
ax(1) = subplot(6, 1, 4);
bn = 1 : length(st_rev);
stairs([bn, bn(end) + 1] - 0.5, st_rev([bn, bn(end)]), 'k');
yticks([0 1]); yticklabels({'A', 'B'});
set(gca, 'YDir', 'reverse'); ylim([-0.3 1.3]);
title('Beat-type sequence');
ax(2) = subplot(6, 1, 5 : 6);
hold on
k_of = arrayfun(@(r) find(rp == r, 1), r_rev); % beat index of every analysed R-peak
bt = 1 : length(r_rev);
plot(bt, ta{2}, '-', 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off');
plot(bt(sts{2} == 0), ta{2}(sts{2} == 0), 'o', 'Color', CA, 'MarkerFaceColor', CA);
plot(bt(sts{2} == 1), ta{2}(sts{2} == 1), 'o', 'Color', CB, 'MarkerFaceColor', CB);
ylabel('T-wave amplitude (\muV)');
title(['T-wave amplitude per beat, lead ' LEADS{lead}]);
legend('A beats', 'B beats', 'Location', 'northeastoutside');
for m = 1 : 2
    axes(ax(m)); grid on
    for k = reversals
        xline(k, 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    xlabel('Beat number');
end

% **Figure 3.** Zoom on the three beats around the first reversal with their T-wave amplitudes (µV):
% two consecutive beats of the same type.
k1 = max(find(k_of == k_mid, 1) - 1, 1); % analysed beat before the reversal
zs = r_rev(k1) - pre : r_rev(k1 + 2) + post - 1;
figure('Position', [50 50 1400 500]);
plot(t(zs), 1000 * ecg{2}(lead, zs), 'k', 'LineWidth', 1);
hold on
for k = k1 : k1 + 2
    tk = r_rev(k) + d_t;
    if sts{2}(k) == 0, col = CA; else, col = CB; end
    v = 1000 * ecg{2}(lead, tk);
    plot(t(tk), v, 'o', 'Color', col, 'MarkerFaceColor', col);
    text(t(tk) + 0.01, v + 0.05 * abs(v), sprintf('%s: %.0f \\muV', AB(sts{2}(k) + 1), ta{2}(k)), 'Color', col);
end
lim = 1.6 * max(abs(1000 * ecg{2}(lead, r_rev(k1 : k1 + 2) + d_t)));
ylim([-0.5 * lim lim]);
xlabel('Time (s)');
ylabel([LEADS{lead} ' (\muV)']);
title('Three beats around the first phase reversal (QRS clipped)');
grid on

%% Even/odd amplitude and up/down STM
% The true alternans amplitude is half the difference between the mean T-wave amplitudes of the A
% and the B beats. `t_wave_alternans_index` averages the even and the odd beats instead, which is
% the same only without reversals; `amp_seq_to_stm` gives the up/down transition probabilities.
summary = zeros(2, 4);
for c = 1 : 2
    true_twa = 0.5 * abs(mean(ta{c}(sts{c} == 0)) - mean(ta{c}(sts{c} == 1)));
    r = rr{c};
    [amp, share] = t_wave_alternans_index(ecg{c}(lead, :), fs, r - q_off, r + d_t - hw, r + d_t + hw);
    stm = amp_seq_to_stm(ta{c});
    summary(c, :) = [true_twa, 1000 * amp(1), stm(1, 2) / sum(stm(1, :)), stm(2, 1) / sum(stm(2, :))];
    fprintf('%s: true TWA %.1f uV, even/odd TWA %.1f uV (share %.2f); STM p_LH = %.2f, p_HL = %.2f\n', ...
        case_names{c}, true_twa, 1000 * amp(1), share(1), summary(c, 3), summary(c, 4));
end

% **Figure 4.** True and even/odd alternans amplitudes (left, µV) and the up/down STM probabilities
% (right) of the two chains: the reversals break the even/odd estimate but barely move the STM.
figure('Position', [50 50 1400 500]);
subplot(1, 2, 1);
bar(summary(:, 1 : 2)');
xticklabels({'True TWA', 'Even/odd TWA'});
ylabel('Alternans amplitude (\muV)');
title('Alternans amplitude');
legend(case_names, 'Location', 'northeastoutside');
grid on
subplot(1, 2, 2);
bar(summary(:, 3 : 4)');
xticklabels({'p_{LH}', 'p_{HL}'});
ylim([0 1.05]);
ylabel('Probability');
title('Up/down STM (1 for perfect alternation)');
legend(case_names, 'Location', 'northeastoutside');
grid on
