% example_correlation_dimension - Correlation integral C(r) and its log-log
%   slope (the correlation dimension in the scaling region) of a 15-lead ECG
%   segment and of white noise of the same size.
%
% Revision History:
%   2008: First release (testECGCorrelationDimension; the ECG was replaced
%       by white noise before the computation)
%   2026: Renamed (snake_case); both the ECG and the white noise reference
%       are analyzed, and the pairwise distances are computed once (the same
%       counts as the legacy loop over r). Python twin:
%       python/examples/ecg/example_correlation_dimension.py
%   2026-12-22: The noise standard deviation is the parameter noise_std
%       (0.41 mV, tuned for this record).
%   2026: Renamed from test_correlation_dimension (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Correlation integral C(r) and its log-log slope of a 15-lead ECG segment and of white noise
% The correlation dimension is a measure of the complexity of a dynamical system, computed from the
% points of its trajectory in a state (phase) space [1]. The correlation integral $C(r)$ is the
% probability that two points of the trajectory are at a distance less than $r$; it is estimated by the
% fraction of the pairs of points closer than $r$. On a plot of $\log C(r)$ versus $\log r$, three
% regions appear [1]: a null region, where no two points are closer than $r$; a saturation region,
% where $C(r)$ no longer grows with $r$; and a scaling region between them, whose slope is the
% correlation dimension.
%
% With a single time series, the state space is usually reconstructed from delayed copies of the
% signal (Takens' method of delays) [1]. Here, instead, each sample of the 15 leads of an ECG is used
% directly as a point in 15 dimensions, and the result is compared with 15 channels of independent
% Gaussian white noise of the same size.
%
% What to look for: the white noise has a null region (in this run, no pair of points is closer than
% 0.5 mV, where $C(r) = 0$) and, at the smallest distances with enough pairs ($r$ about 0.8 to 1.1 mV),
% local slopes of about 12 to 14; the slope then decreases towards the saturation region. The finite
% local slopes of the ECG are all below 1.4 on the whole grid of distances. The grid (steps of 0.1 mV)
% is coarse for the ECG: 14.5% of its pairs are already closer than the second grid point (0.1 mV),
% so its null region and its smallest distances are not resolved, and this example does not give a
% correlation dimension of the ECG. The first slopes of the noise, just above its null region, come
% from one or a few pairs (one pair gives $C(r) = 2/(N(N-1))$) and change with the noise realization.
%
% The comparison is meant to suggest that the ECG behaves as a lower-dimensional signal than white
% noise: its local slopes stay far below those of the noise. This reading is tentative: a correlation
% dimension estimate is subjective, as it depends on the choice of the distances $r$ (grid and range)
% and of the scaling region read on the plot, and on the scale of the noise compared with the ECG.
%
% The noise standard deviation `noise_std` (0.41 mV, from the legacy script) was tuned for this
% record: with it, the largest absolute values of the ECG and of the noise are both about 1.6 to
% 1.7 mV in this run (the ECG leads have standard deviations of 0.05 to 0.23 mV). It is a parameter
% set in the Data section, to be changed to see how the comparison depends on the noise scale.
%
% Reference:
% [1] S. Naghsh, M. Ataei, M. Yazdchi, M. Hashemi, "Chaos-based analysis of heart rate variability
% time series in obstructive sleep apnea subjects," Journal of Medical Signals and Sensors,
% 10(1):53-59, 2020, doi:10.4103/jmss.JMSS_23_19 (section "Correlation dimension").

clear
close all
clc

%% Data
% The first two seconds (2000 samples at fs = 1000 Hz) of the 15 leads (the 12 standard leads and the
% 3 Frank leads, in mV) of sample record ecg_0007 (PTB Diagnostic ECG Database). The baseline, estimated
% by a zero-phase lowpass filter (`lp_filter_zero_phase`) with a -3 dB cut-off at 1.5 Hz, is
% subtracted, and the same filter with a -3 dB cut-off at 150 Hz is then applied (both on the whole
% record, before the two seconds are taken). The white noise has the same size (15 x 2000) and a
% standard deviation of `noise_std` mV (0.41 mV, tuned for this record; change it to see its effect).
noise_std = 0.41; % standard deviation of the white noise (mV), tuned for this record
rec = load('ecg_0007.mat');
fs = rec.fs;
data = rec.data;
data = data - lp_filter_zero_phase(data, 1.5/fs);
data = lp_filter_zero_phase(data, 150/fs);
ecg = data(:, 1:2*fs);
noise = noise_std*randn(size(ecg));

%% Correlation integrals
% The Euclidean distances between all the $N(N-1)/2$ pairs of the $N$ samples (points in 15 dimensions)
% are computed once; $C(r)$ is the fraction of these distances smaller than $r$, on a grid of $r$ from
% 0.0001 mV to twice the largest absolute value of the signal, in steps of 0.1 mV.
signals = {ecg, noise};
names = {'ECG', 'white noise'};
C_all = cell(1, 2);
r_all = cell(1, 2);
D_all = cell(1, 2);
for s = 1 : 2
    x = signals{s};
    N = size(x, 2);
    D = zeros(1, N*(N-1)/2); % the distances of all pairs of samples
    p = 0;
    for i = 1 : N-1
        d = sqrt(sum((x(:, i+1:N) - x(:, i)).^2, 1));
        D(p + (1:length(d))) = d;
        p = p + length(d);
    end
    r = .0001:.1:2*max(abs(x(:)));
    C = zeros(1, length(r));
    for k = 1:length(r)
        C(k) = sum(D < r(k))*2/N/(N-1);
    end
    C_all{s} = C;
    r_all{s} = r;
    D_all{s} = D;
end

% ## Results
% What to look for: both correlation integrals on the same axes (left), $\log C(r)$ versus $\log r$ with $r$ in
% mV, and their local slopes $\Delta \log C(r) / \Delta \log r$ between successive grid points (right). The
% grid points where $C(r) = 0$ ($\log C(r) = -\infty$) are not drawn. The three regions are marked for the noise:
% the null region (shaded, below its smallest pairwise distance), the scaling region, and the saturation region
% (shaded, from where its $C(r)$ reaches 0.99). The ECG curve starts at the second grid point
% (0.1 mV) and is already in its slow, saturating part.
C_ecg = C_all{1};
C_noise = C_all{2};
D_noise = D_all{2}; % the pairwise distances of the noise (pdist without the Statistics Toolbox)
d_min = min(D_noise); % mV: the smallest distance of the noise (end of its null region)
d_sat = r_all{2}(find(C_noise >= 0.99, 1)); % mV: where C(r) of the noise reaches 0.99 (saturation)

figure('Position', [50 50 1400 500]);
cols = [0.122 0.467 0.706; 0.839 0.153 0.157];
labels = {'ECG (15 leads)', 'white noise (15 channels)'};
ax = gobjects(1, 2); h = gobjects(2, 2);
ax(1) = subplot(1, 2, 1); hold on; ax(2) = subplot(1, 2, 2); hold on;
for s = 1 : 2
    r = r_all{s};
    C = C_all{s};
    slope = diff(log(C))./diff(log(r));
    h(1, s) = plot(ax(1), log(r), log(C), 'o-', 'Color', cols(s, :), 'MarkerSize', 4);
    h(2, s) = plot(ax(2), r(1:end-1), slope, 'o-', 'Color', cols(s, :), 'MarkerSize', 4);
end
lims = [log(d_min) log(d_sat); d_min d_sat];
ytext = [0.45 0.95]; % height of the region labels (fraction of the axis): off the curves
for i = 1 : 2
    axes(ax(i)); %#ok<LAXES>
    xl = xlim; yl = ylim;
    patch([xl(1) lims(i, 1) lims(i, 1) xl(1)], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.85 0.85], 'EdgeColor', 'none');
    patch([lims(i, 2) xl(2) xl(2) lims(i, 2)], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.85 0.85], 'EdgeColor', 'none');
    uistack(h(i, :), 'top');
    xlim(xl); ylim(yl);
    yt = yl(1) + ytext(i) * diff(yl);
    text(lims(i, 1), yt, 'null | scaling', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', 8, 'BackgroundColor', 'w');
    text(lims(i, 2), yt, 'scaling | saturation', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', 8, 'BackgroundColor', 'w');
    grid on; box on;
    legend(h(i, :), labels, 'Location', 'east', 'FontSize', 8);
end
xlabel(ax(1), 'log(r), r in mV'); ylabel(ax(1), 'log C(r)');
title(ax(1), 'Correlation integrals: the noise rises steeply, the ECG is nearly flat');
xlabel(ax(2), 'r (mV)'); ylabel(ax(2), 'local slope d log C(r) / d log r');
title(ax(2), 'Local slopes: about 12 to 14 for the noise, below 1.4 for the ECG');

%%
% Caption: the noise climbs steeply right after its null region (slopes of about 12 to 14, close to its 15
% dimensions) and then bends into saturation; the ECG stays flat with slopes below 1.4 over the same distances.

%% Things to try
% A finer grid of $r$, or a logarithmic one (the legacy script has a commented-out logarithmic grid),
% to resolve the small distances of the ECG; a longer or shorter segment than two seconds (the number
% of pairs, and the computation, grow with the square of the number of samples).
