% example_ecg_ica_vcg - Independent components (JADE) of a 15-lead adult ECG
%   and their directions in the Frank-lead (VCG) space: the raw leads (8
%   components) and the high-frequency content above 50 Hz (6 components).
%
%   Reference: J.-F. Cardoso and A. Souloumiac, "Blind beamforming for
%   non-Gaussian signals," IEE Proceedings F, 140(6):362-370, 1993.
%   https://doi.org/10.1049/ip-f-2.1993.0054
%
% Revision History:
%   2008: First release (testAdultECGVCG2 and testAdultECGVCGPlots)
%   2026: The two legacy scripts are one example (snake_case); jade_r
%       replaces jadeR. The baseline wander is removed; the components are
%       scaled, signed and labelled by their dominant wave (P, QRS, T);
%       the VCG is drawn over two beats in the frontal, horizontal and
%       sagittal planes with numbered, normalized component directions;
%       the high-frequency components are stacked over two beats. Python
%       twin: python/examples/ecg/example_ecg_ica_vcg.py
%   2026: Renamed from test_ecg_ica_vcg (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Independent components (JADE) of a 15-lead adult ECG and their directions in the VCG space
% The vectorcardiogram (VCG, here the Frank leads vx, vy, vz, channels 13-15 of the PTB records) is
% the trajectory of the heart's electrical dipole in 3-D. ICA (JADE, Cardoso & Souloumiac, 1993) of
% the multilead ECG $x$ returns components $s = W x$ and a mixing matrix $A = W^{+}$ with
% $x \approx A s$: column $j$ of $A$ is the pattern with which component $j$ appears on the leads. Its
% three Frank-lead entries are a direction in the VCG space, which gives a geometric interpretation
% of the independent components: each one is the projection of the dipole on a direction of its own.
%
% This example applies JADE to 10 s of a 15-lead PTB record (8 components), and to the content of
% the record above 50 Hz (6 components), where the components capture the high-frequency features of
% the QRS complex and the noise.
%
% What to look for: most independent components are parts of the QRS complex, one is the T wave and
% one the P wave; their directions (numbered arrows) fan out around the QRS loop of the VCG.

clear
close all
clc

%% Data
% A 15-lead PTB record (12 standard leads and the Frank leads vx, vy, vz; 1 kHz, in mV), 50 s. The
% baseline wander is removed (a zero-phase lowpass at 0.7 Hz subtracted), so that the VCG loops of
% consecutive beats overlap and no component is spent on the drift. The R-peaks are detected on the
% three Frank leads with `peak_det_likelihood` (the consensus peaks); they set the beat windows.
rec = load('ecg_0009.mat');
fs = rec.fs;
data = rec.data(:, 101 : 50100);
x = data - lp_filter_zero_phase(data, 0.7/fs); % baseline removed
C = [0.12 0.47 0.71; 1 0.5 0.05; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.4 0.74; ...
    0.55 0.34 0.29; 0.89 0.47 0.76; 0.5 0.5 0.5]; % the colours of the Python twin

%% Part 1: independent components of the leads
% JADE extracts 8 components from 10 s of the 15 leads (the 15 leads are first reduced to their 8
% main principal directions). The components are scaled to unit standard deviation and given the
% sign that makes their largest beat-averaged deflection positive (the scale and sign of ICA
% components are arbitrary); the columns of $A$ are scaled and signed in the same way, so that
% $x = A s$ still holds. The energy of the mean beat of each component in a P-wave window (250-80
% ms before the R-peak), a QRS window (R-peak $\pm$ 60 ms) and a T-wave window (150-400 ms after the
% R-peak) is printed, and each component is labelled by the window with the most energy.
%
% What to look for: in the stacked components, which are QRS parts (sharp deflections at the
% R-peaks), which is the T wave (a broad wave about 0.3 s after each R-peak) and which is the P wave
% (a small wave about 0.2 s before each R-peak).
x1 = x(:, 1 : 10*fs);
n_s = size(x1, 2);
t = (0 : n_s - 1)/fs;
[~, ~, r] = peak_det_likelihood(x1(13:15, :), fs); % consensus R-peaks (1-based)
r = r(:)';
bw = round(-0.25*fs) : round(0.45*fs) - 1; % beat window: -250 to +450 ms around the R-peak
rb = r(r + bw(1) >= 1 & r + bw(end) <= n_s);
tb = bw/fs;
wnames = {'P wave', 'QRS', 'T wave'};
windows = [tb >= -0.25 & tb <= -0.08; abs(tb) <= 0.06; tb >= 0.15 & tb <= 0.40]; % P-wave, QRS and T-wave windows

[s1, A1, m1] = normalize_ics(jade_r(x1, 8), x1, rb, bw);
energy = zeros(3, size(s1, 1)); % windows x components
for w = 1 : 3
    energy(w, :) = sum(m1(:, windows(w, :)).^2, 2)';
end
[~, kmax] = max(energy, [], 1);
kind = wnames(kmax);
fprintf('IC   mean-beat energy:      P       QRS         T   label\n');
for i = 1 : size(s1, 1)
    fprintf('%2d   %21.1f %9.1f %9.1f   %s\n', i, energy(1, i), energy(2, i), energy(3, i), kind{i});
end

n1 = size(s1, 1);
figure('Position', [50 50 1400 800]); hold on
for i = 1 : n1
    plot(t, s1(i, :)/8 - (i - 1), 'Color', C(i, :), 'LineWidth', 0.8);
end
hr = plot(t(r), 1.2*ones(size(r)), 'rv', 'MarkerFaceColor', 'r');
set(gca, 'YTick', -(n1 - 1) : 0, 'YTickLabel', flip(arrayfun(@(i) sprintf('IC %d (%s)', i, kind{i}), 1 : n1, 'UniformOutput', false)));
ylim([-n1 + 0.3 1.5]); xlim([0 t(end)]);
xlabel('time (s)'); ylabel('independent component (offset traces, a.u.)');
grid on; box on; set(gca, 'YGrid', 'off');
legend(hr, 'R-peaks', 'Location', 'northoutside');
title('The 8 independent components of 10 s of the 15 leads, labelled by their dominant wave');

% The independent components split the beat: most are parts of the QRS complex, one is the
% T wave, one the P wave, and the weakest ones mix waves with noise.

%% Directions of the independent components in the VCG space
% The VCG loop of two beats (Frank leads, mV) in the three planes: frontal (vx, vy), horizontal
% (vx, vz) and sagittal (vz, vy). Each arrow is the direction of an independent component, the
% Frank-lead part of its column of $A$, normalized to a common 3-D length (90% of the largest
% excursion of the loop) and numbered as in the previous figure; its sign is that of the positive
% deflection of the component. Each panel shows the projection of these 3-D arrows, so an arrow
% that is short in one plane points mostly out of it.
%
% What to look for: the QRS components point in several directions around the large QRS loop (ICA
% describes the rotation of the dipole during the QRS by a few fixed directions); the directions of
% the T-wave and P-wave components are those of the smaller T and P loops near the origin.
seg = r(4) - round(0.3*fs) : r(6) - round(0.3*fs) - 1; % two beats
vcg_planes(x1(13:15, seg), A1, 'VCG loop (two beats) and the directions of the 8 independent components', C);

%% Part 2: independent components above 50 Hz
% The content of the 50 s above 50 Hz (the record minus its zero-phase lowpass at 50 Hz), and 6
% independent components of it, scaled and signed as above, over the same two beats.
%
% What to look for: the high-frequency content is concentrated in the QRS complex (a few tens of
% ms per beat); some components hold the high-frequency QRS content (bursts at every QRS), the
% others are noise between the beats.
hf = x - lp_filter_zero_phase(x, 50/fs); % content above 50 Hz
[s2, A2] = normalize_ics(jade_r(hf, 6), hf, rb, bw);
n2 = size(s2, 1);
figure('Position', [50 50 1400 650]); hold on
for i = 1 : n2
    plot(t(seg), s2(i, seg)/12 - (i - 1), 'Color', C(i, :), 'LineWidth', 0.8);
end
hr = plot(t(r(4:5)), 1.2*ones(1, 2), 'rv', 'MarkerFaceColor', 'r');
set(gca, 'YTick', -(n2 - 1) : 0, 'YTickLabel', flip(arrayfun(@(i) sprintf('IC %d', i), 1 : n2, 'UniformOutput', false)));
ylim([-n2 + 0.3 1.6]); xlim([t(seg(1)) t(seg(end))]);
xlabel('time (s)'); ylabel('independent component (offset traces, a.u.)');
grid on; box on; set(gca, 'YGrid', 'off');
legend(hr, 'R-peaks', 'Location', 'northoutside');
title('The 6 independent components of the content above 50 Hz (two beats)');

%% Directions of the high-frequency components in the VCG space
% The high-frequency VCG (the Frank leads above 50 Hz, mV) of the same two beats, with the
% directions of the 6 high-frequency components, drawn as before.
%
% What to look for: the high-frequency VCG is a small, irregular trajectory (notches and slurs of
% the QRS and noise, a few tens of $\mu$V); its components point in directions of their own, not
% along those of the QRS components above.
vcg_planes(hf(13:15, seg), A2, 'High-frequency VCG (two beats) and the directions of its 6 independent components', C);

% The mixing vectors of ICA are directions in the VCG space; the independent components of
% the ECG are the projections of the cardiac dipole on a few such directions.

function [s, A, m] = normalize_ics(W, sig, rb, bw)
% Components W*sig with unit standard deviation and largest beat-averaged
% deflection positive, with the matching mixing matrix
s = W*sig;
A = pinv(W);
g = std(s, 0, 2);
s = s ./ g;
A = A .* g';
m = zeros(size(s, 1), numel(bw)); % mean beats
for k = rb
    m = m + s(:, k + bw);
end
m = m/numel(rb);
[~, imax] = max(abs(m), [], 2);
sg = sign(m(sub2ind(size(m), (1 : size(m, 1))', imax)));
s = s .* sg;
A = A .* sg';
m = m .* sg;
end

function vcg_planes(vcg, A, ttl, C)
% VCG loop in the three planes, with the normalized directions of the columns of A
u = A(13:15, :) ./ vecnorm(A(13:15, :)); % unit directions in the VCG space
L = 0.9*max(vecnorm(vcg));
planes = [1 2; 1 3; 3 2];
ptitles = {'(a) Frontal plane', '(b) Horizontal plane', '(c) Sagittal plane'};
lead_lbl = {'vx (mV)', 'vy (mV)', 'vz (mV)'};
figure('Position', [50 50 1400 520]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
for p = 1 : 3
    h = planes(p, 1); v = planes(p, 2);
    nexttile; hold on
    hl = plot(vcg(h, :), vcg(v, :), 'k', 'LineWidth', 0.8);
    for j = 1 : size(u, 2)
        quiver(0, 0, L*u(h, j), L*u(v, j), 0, 'Color', C(j, :), 'LineWidth', 1.8, 'MaxHeadSize', 0.4);
        text(1.08*L*u(h, j), 1.08*L*u(v, j), num2str(j), 'Color', C(j, :), 'FontSize', 11, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    end
    axis equal; xlim(1.2*L*[-1 1]); ylim(1.2*L*[-1 1]);
    xlabel(lead_lbl{h}); ylabel(lead_lbl{v});
    title(ptitles{p}, 'FontWeight', 'normal'); grid on; box on
    if p == 1, legend(hl, 'VCG loop', 'Location', 'southwest'); end
end
title(tl, ttl);
end
