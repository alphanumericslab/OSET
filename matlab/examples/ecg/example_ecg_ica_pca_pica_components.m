% example_ecg_ica_pca_pica_components - Independent (JADE), principal and
%   periodic (PiCA) components of a 15-lead ECG and of its 11 main principal
%   components.
%
%   References:
%   J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non-Gaussian
%   signals," IEE Proceedings F, 140(6):362-370, 1993.
%   https://doi.org/10.1049/ip-f-2.1993.0054
%   R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel
%   electrocardiogram decomposition using periodic component analysis,"
%   IEEE Trans. Biomed. Eng., 55(8):1935-1940, 2008.
%   https://doi.org/10.1109/TBME.2008.919714
%
% Revision History:
%   2008: First release (testECGICAPCAPiCAPlot1 and testECGICAPCAPiCAPlot2)
%   2026: The two legacy scripts are one example (snake_case); jade_r,
%       pica and pica_matrices replace jadeR and PiCA; the principal
%       components are sign-normalized (largest entry of each eigenvector
%       positive) so that MATLAB and Python give the same components. The
%       R-peaks come from peak_det_likelihood; the independent components
%       are ranked by their periodicity; the per-component pages are
%       replaced by bar charts of the variance and periodicity, two-beat
%       views of all components and a comparison of the Frank-lead VCG with
%       the first three principal and periodic components (the legacy 3-D
%       plot showed the Frank leads, not the periodic components).
%       Python twin:
%       python/examples/ecg/example_ecg_ica_pca_pica_components.py
%   2026: Renamed from test_ecg_ica_pca_pica_components (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Independent (JADE), principal and periodic (PiCA) components of a 15-lead ECG and of its 11 PCs
% Three linear decompositions $s = W x$ of a multilead ECG $x$ (here the 15 leads of a PTB record),
% each with its own criterion for the separating matrix $W$:
%
% * PCA: orthogonal components ordered by decreasing variance (the eigenvectors of the covariance);
% * ICA (JADE, Cardoso & Souloumiac, 1993): statistically independent components, found by the joint
%   diagonalization of fourth-order cumulant matrices; ICA gives no natural order (nor sign or scale);
% * PiCA (periodic component analysis, Sameni, Jutten & Shamsollahi, 2008): components ordered by
%   their periodicity with the heart beat, measured from the R-peaks; the first one is the most
%   ECG-like.
%
% The decompositions are repeated on the 11 main principal components of the leads, which removes the
% exact redundancy of the 12 standard leads (only 8 of them are independent) and the noise subspace.
%
% What to look for: the variance of the leads is concentrated in three principal components (the
% dominant cardiac dipole); PiCA ranks the components from the most periodic (the ECG) to noise; the
% independent components split the beat into parts (most of them parts of the QRS complex, a few the T
% wave), and their order is arbitrary. Periodicity is not power: the first three periodic components
% are the most periodic, not the dipole; it is the first three principal components that span the
% vectorcardiogram (VCG) of the Frank leads.

clear
close all
clc

%% Data and R-peaks
% The 15 leads of a PTB record (12 standard leads and the 3 Frank leads vx, vy, vz; 1 kHz, in mV),
% baseline removed (a zero-phase lowpass at 1.5 Hz subtracted) and lowpass filtered at 150 Hz. The
% R-peaks, needed by PiCA, are detected on lead II with `peak_det_likelihood` (the consensus peaks).
%
% What to look for: the R-peaks (red dots) sit on every QRS complex, on the small r wave of lead II
% (whose QRS is mostly a deep S wave); the four leads show different projections of the same beats.
rec = load('ecg_0007.mat');
fs = rec.fs;
names = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'vx', 'vy', 'vz'};
data = rec.data;
data = data - lp_filter_zero_phase(data, 1.5/fs);
data = lp_filter_zero_phase(data, 150/fs);
[n_ch, n_s] = size(data);
t = (0 : n_s - 1)/fs;
[~, ~, r] = peak_det_likelihood(data(2, :), fs); % consensus R-peaks (1-based)
r = r(:)';
peaks = zeros(1, n_s);
peaks(r) = 1; % R-peak impulse train, the input of PiCA
fprintf('%d R-peaks, mean RR %.0f ms\n', numel(r), mean(diff(r))/fs*1000);

win = t < 3; % the first 3 s of the leads
rw = r(r <= nnz(win));
figure('Position', [50 50 1400 960]);
tl = tiledlayout(4, 1, 'TileSpacing', 'compact');
leads = [2 8 11 13]; % II, V2, V5, vx
for j = 1 : 4
    k = leads(j);
    nexttile; hold on
    plot(t(win), data(k, win), 'k', 'LineWidth', 0.8);
    plot(t(rw), data(k, rw), 'r.', 'MarkerSize', 14);
    ylabel([names{k} ' (mV)']); grid on; box on; axis tight
    if j == 1
        legend('', 'R-peaks (detected on lead II)', 'Location', 'northoutside');
    end
end
xlabel('time (s)');
title(tl, 'Four of the 15 leads (first 3 s), with the R-peaks detected on lead II');

%% Decompositions of the 15 leads
% The principal components are sign-normalized (largest entry of each eigenvector positive) so that
% MATLAB and Python give the same components. ICA has no natural order: for the comparison, the
% independent components are ranked by the same periodicity as PiCA, the Rayleigh quotient
% $p = w^T A_1 w / w^T B w$ of the PiCA matrices (`pica_matrices`; 1 for a perfectly periodic
% component, near 0 for noise). For display, every component is given the sign that makes its
% largest beat-averaged deflection positive and is scaled to unit standard deviation (the scale of
% ICA and PiCA components is arbitrary). The table lists, per component, the share of the variance
% of each PC, the periodicity of each IC and PiC, and the energy of the mean beat of each IC in a QRS
% window (R-peak $\pm$ 60 ms) and a T-wave window (150-400 ms after the R-peak).
[A1, B] = pica_matrices(data, peaks); % lagged covariance (one beat apart) and covariance of the leads

[V, D] = eig(cov(data'));
evals = diag(D);
[~, imax] = max(abs(V));
V = V .* sign(V(sub2ind(size(V), imax, 1:n_ch)));
W_pca = V(:, end:-1:1)'; % decreasing variance
evals = evals(end:-1:1);
W_ica = jade_r(data);
p_ica = periodicity(W_ica, A1, B);
[p_ica, order] = sort(p_ica, 'descend');
W_ica = W_ica(order, :); % ranked by periodicity
[~, W_pica] = pica(data, peaks);
p_pica = periodicity(W_pica, A1, B);

bw = round(-0.25*fs) : round(0.45*fs) - 1; % beat window: -250 to +450 ms around the R-peak
rb = r(r + bw(1) >= 1 & r + bw(end) <= n_s);

s_pca = normalize_comps(W_pca*data, rb, bw);
s_ica = normalize_comps(W_ica*data, rb, bw);
s_pica = normalize_comps(W_pica*data, rb, bw);
tb = bw/fs;
qrs = abs(tb) <= 0.06; twave = tb >= 0.15 & tb <= 0.40; % QRS and T-wave windows
m_ica = mean_beat(s_ica, rb, bw);
e_qrs = sum(m_ica(:, qrs).^2, 2);
e_t = sum(m_ica(:, twave).^2, 2);
fprintf(' #  PCA var (%%)  IC periodicity  PiC periodicity  IC beat energy QRS / T\n');
for i = 1 : n_ch
    fprintf('%2d  %10.4f  %14.3f  %15.3f  %14.1f / %5.1f\n', i, 100*evals(i)/sum(evals), p_ica(i), ...
        p_pica(i), e_qrs(i), e_t(i));
end

%% How much each component carries
% (a) The share of the total variance of each principal component (log scale). (b) The periodicity of
% the periodic components, in the PiCA order. (c) The periodicity of the independent components,
% ranked in the same way. (d) The energy of the mean beat of each (unit-variance) independent
% component in the QRS and T-wave windows.
%
% What to look for: three principal components hold almost all of the variance (the dominant cardiac
% dipole), and the last PCs hold almost none (the redundancy of the 12 standard leads); the PiCA
% periodicity decreases steadily, and its last components (about 12-15) have a periodicity near 0:
% they are noise. The independent components are less periodic than the first periodic components;
% most of them have their beat energy in the QRS window, a few in the T-wave window, and the last
% ones carry little beat energy.
k = 1 : n_ch;
figure('Position', [50 50 1400 800]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
ax1 = nexttile; bar(k, 100*evals/sum(evals), 'FaceColor', [0.12 0.47 0.71]);
set(ax1, 'YScale', 'log'); ylabel('share of the variance (%)');
title('(a) PCA: variance of each principal component', 'FontWeight', 'normal');
ax2 = nexttile; bar(k, p_pica, 'FaceColor', [0.17 0.63 0.17]);
ylabel('periodicity p (dimensionless)'); ylim([-0.1 1]);
title('(b) PiCA: periodicity of each periodic component', 'FontWeight', 'normal');
ax3 = nexttile; bar(k, p_ica, 'FaceColor', [1 0.5 0.05]);
ylabel('periodicity p (dimensionless)'); ylim([-0.1 1]);
title('(c) ICA: periodicity of each independent component (ranked)', 'FontWeight', 'normal');
ax4 = nexttile; hb = bar(k, [e_qrs e_t]);
hb(1).FaceColor = [0.84 0.15 0.16]; hb(2).FaceColor = [0.58 0.4 0.74];
ylabel('mean-beat energy (a.u.)');
legend('QRS window (R \pm 60 ms)', 'T window (150-400 ms)', 'Location', 'northeast');
title('(d) ICA: QRS and T-wave energy of the mean beat of each IC', 'FontWeight', 'normal');
for a = [ax1 ax2 ax3 ax4]
    set(a, 'XTick', k); xlabel(a, 'component number'); grid(a, 'on'); box(a, 'on');
end
title(tl, 'Variance (PCA), periodicity (PiCA, ICA) and QRS / T content (ICA) of the 15 components');

% The 15 leads have three dominant principal components; PiCA orders its components by
% periodicity, which the independent components do not follow.

%% The first three components of each method, over two beats
% The first three components of PCA, ICA (ranked by periodicity) and PiCA, on the same two beats
% (dimensionless: unit standard deviation over the record).
%
% What to look for: the first principal and periodic components look like an ECG lead (P, QRS and T);
% the following ones mix waves; the first independent components are dominated by parts of the QRS
% complex.
seg = r(3) - round(0.3*fs) : r(5) - round(0.3*fs) - 1; % two beats
comps = {s_pca, s_ica, s_pica};
lbls = {'PC', 'IC', 'PiC'};
colors = [0.12 0.47 0.71; 1 0.5 0.05; 0.17 0.63 0.17];
titles = {'PCA (decreasing variance)', 'ICA (JADE, ranked by periodicity)', 'PiCA (decreasing periodicity)'};
figure('Position', [50 50 1400 750]);
tl = tiledlayout(3, 3, 'TileSpacing', 'compact');
for i = 1 : 3
    for j = 1 : 3
        nexttile;
        plot(t(seg), comps{j}(i, seg), 'Color', colors(j, :), 'LineWidth', 1);
        grid on; axis tight; ylabel(sprintf('%s %d (a.u.)', lbls{j}, i));
        if i == 1, title(titles{j}, 'FontWeight', 'normal'); end
        if i == 3, xlabel('time (s)'); end
    end
end
title(tl, 'The first three components of each method, over two beats');

%% All the components, over two beats
% The 15 components of each method over the same two beats, offset vertically (unit standard
% deviation each, numbered from the top).
%
% What to look for: in PCA the beat is in PCs 1-3, PCs 4-11 are wave residues (small in mV, see the
% variance above, but visible at unit standard deviation) and PCs 12-15 are noise; in ICA the beat is
% spread over many components (QRS parts and T waves); in PiCA the beat fills the first components,
% and the last ones (about 10-15, periodicity near 0) are noise.
figure('Position', [50 50 1400 900]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
titles = {'PCA', 'ICA (ranked by periodicity)', 'PiCA'};
for j = 1 : 3
    nexttile;
    stacked(t(seg), comps{j}(:, seg), titles{j}, colors(j, :));
    if j == 1, ylabel('component number (offset traces, a.u.)'); end
end
title(tl, 'The 15 components of each method over two beats');

%% Decompositions of the 11 main principal components
% ICA and PiCA of the 11 main principal components (PCs 12-15, a negligible share of the variance,
% are dropped), displayed in the same way.
%
% What to look for: with the noise subspace removed there are fewer noise components: the ECG is
% still in the first periodic components, and the independent components are again parts of the QRS
% complex and the T wave.
s2 = W_pca(1:11, :)*data;
[A2, B2] = pica_matrices(s2, peaks); % the PiCA matrices of the 11 PCs
W_ica2 = jade_r(s2);
[~, order2] = sort(periodicity(W_ica2, A2, B2), 'descend');
s_ica2 = normalize_comps(W_ica2(order2, :)*s2, rb, bw);
[~, W_pica2] = pica(s2, peaks);
s_pica2 = normalize_comps(W_pica2*s2, rb, bw);
fprintf('periodicity of the PiCs of the 11 PCs: %s\n', mat2str(round(periodicity(W_pica2, A2, B2)', 3)));
figure('Position', [50 50 1400 700]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; stacked(t(seg), s_ica2(:, seg), 'ICA of the 11 main PCs (ranked by periodicity)', colors(2, :));
ylabel('component number (offset traces, a.u.)');
nexttile; stacked(t(seg), s_pica2(:, seg), 'PiCA of the 11 main PCs', colors(3, :));
title(tl, 'Independent and periodic components of the 11 main principal components (two beats)');

%% The first three principal and periodic components and the Frank leads
% (a) The vectorcardiogram (VCG) loop of the Frank leads vx, vy, vz (mV) over the two beats; the
% loops of (b) the first three principal components and (c) the first three periodic components
% (a.u.) over the same samples. The share of the variance of the Frank leads that a linear
% combination of each set of three components explains (least squares) is printed.
%
% What to look for: the first three principal components draw the VCG loop in rotated and scaled
% coordinates (they explain almost all of the Frank leads: the dominant cardiac dipole); the first
% three periodic components draw a noisier loop and explain only part of the Frank leads, since PiCA
% ranks the components by periodicity, not by power (its whitening also amplifies the noise of the
% low-power directions).
frank = data(13:15, :);
sets = {s_pca, s_pica};
set_names = {'principal', 'periodic'};
for j = 1 : 2
    X = sets{j}(1:3, :)';
    res = frank' - X*(X\frank');
    fprintf('Frank leads explained by the first 3 %s components: %.1f %% of their variance\n', ...
        set_names{j}, 100*(1 - sum(res(:).^2)/sum(frank(:).^2)));
end
loops = {frank, s_pca(1:3, :), s_pica(1:3, :)};
axis_lbls = {{'vx (mV)', 'vy (mV)', 'vz (mV)'}, {'PC 1 (a.u.)', 'PC 2 (a.u.)', 'PC 3 (a.u.)'}, ...
    {'PiC 1 (a.u.)', 'PiC 2 (a.u.)', 'PiC 3 (a.u.)'}};
titles = {'(a) Frank leads (VCG)', '(b) First three principal components', '(c) First three periodic components'};
loop_colors = colors([1 1 3], :);
figure('Position', [50 50 1400 600]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
for j = 1 : 3
    nexttile;
    plot3(loops{j}(1, seg), loops{j}(2, seg), loops{j}(3, seg), 'Color', loop_colors(j, :), 'LineWidth', 1);
    grid on; view(3);
    xlabel(axis_lbls{j}{1}); ylabel(axis_lbls{j}{2}); zlabel(axis_lbls{j}{3});
    title(titles{j}, 'FontWeight', 'normal');
end
title(tl, 'VCG loop of the Frank leads and loops of the first three principal and periodic components (two beats)');

% PCA concentrates the power of the cardiac dipole (the VCG) in its first three components;
% PiCA, guided only by the R-peaks, ranks the components by how periodic they are, and ICA splits
% the beat into independent parts in no particular order.

function p = periodicity(W, A1, B)
% Periodicity (Rayleigh quotient of the PiCA matrices A1, B) of the rows of W
p = zeros(size(W, 1), 1);
for i = 1 : size(W, 1)
    w = W(i, :)';
    p(i) = (w'*A1*w)/(w'*B*w);
end
end

function m = mean_beat(s, rb, bw)
m = zeros(size(s, 1), numel(bw));
for k = rb
    m = m + s(:, k + bw);
end
m = m/numel(rb);
end

function s = normalize_comps(s, rb, bw)
% Unit standard deviation, largest beat-averaged deflection positive
s = s ./ std(s, 0, 2);
m = mean_beat(s, rb, bw);
[~, imax] = max(abs(m), [], 2);
s = s .* sign(m(sub2ind(size(m), (1:size(m, 1))', imax)));
end

function stacked(t, s, ttl, c)
% Components of s, offset vertically and numbered from the top
hold on
for i = 1 : size(s, 1)
    plot(t, s(i, :)/4 - (i - 1), 'Color', c, 'LineWidth', 0.8);
end
n = size(s, 1);
set(gca, 'YTick', -(n - 1) : 0, 'YTickLabel', arrayfun(@num2str, n : -1 : 1, 'UniformOutput', false));
ylim([-n + 0.2 1.5]); xlim([t(1) t(end)]);
xlabel('time (s)'); title(ttl, 'FontWeight', 'normal');
grid on; box on; set(gca, 'YGrid', 'off');
end
