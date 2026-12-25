% example_ica_pdf_asymmetry - Effect of an asymmetric data distribution on ICA:
%   the ICA directions of a noisy rose curve folded to the upper half-plane,
%   before and after symmetrizing the data with its mirror image.
%
% Revision History:
%   2008: First release (testPDFAsymmetryEffectOnICA)
%   2026: Renamed (snake_case); jade_r replaces jadeR.
%   2026: Skewness of the coordinates; side-by-side panels with point-stating
%       titles and units. Python twin:
%       python/examples/bss/example_ica_pdf_asymmetry.py
%   2026: Renamed from test_ica_pdf_asymmetry (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Effect of an asymmetric data distribution on ICA (JADE): a folded noisy rose curve
% ICA assumes independent sources, but practical ICA algorithms only use a few statistics of the
% data: JADE uses the second- and fourth-order cumulants. Odd-order statistics (such as the
% skewness of an asymmetric distribution) are ignored, so the estimated directions depend on how
% the data distribution deviates from the model.
%
% This example builds a noisy two-dimensional "rose" curve ($r = \sin^4 2t$ in polar
% coordinates), folds it to the upper half-plane, which makes its distribution asymmetric, and
% compares the ICA directions of the folded data with those of the data symmetrized by adding its
% mirror image $-x$.
%
% What to look for: for the symmetrized data the ICA directions align with the symmetry axes of the
% petals; for the asymmetric data they do not. In ECG analysis, the vectorcardiogram loops are
% asymmetric, so this effect matters when ICA is applied to multilead ECG.
%
% Reference for JADE: J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non-Gaussian signals",
% IEE Proc. F 140(6):362-370, 1993, doi:10.1049/ip-f-2.1993.0054.

clear
close all
clc

%% Data
% The rose curve with additive Gaussian noise; the second coordinate is folded with an absolute
% value.
t = [0:.001:16*pi 0];
r = sin(2.00*t).^4;
[x, y] = pol2cart(t, r);
d = [x ; y];
d = d + .04*randn(size(d));
d(2, :) = abs(d(2, :)); % fold to the upper half-plane (asymmetric distribution)

%% ICA of the asymmetric and the symmetrized data
% The columns of the mixing matrix $A = W^{-1}$ (pseudo-inverse) are the estimated source
% directions, drawn as arrows from the data mean (asymmetric case) or from the origin (symmetrized
% case).
mn = mean(d, 2);
A_asym = pinv(jade_r(d)); % ICA of the asymmetric data
A_sym = pinv(jade_r([d -d])); % ICA of the data and its mirror image

%% Skewness of the coordinates
% The skewness $E[(x - \mu)^3] / \sigma^3$ of each coordinate measures the asymmetry of its
% distribution (0 for a symmetric one). Folding makes $x_2$ strongly skewed; the mirror image makes
% both coordinates exactly symmetric.
% (The function skew is at the end of this script.)
fprintf('skewness of (x_1, x_2), asymmetric data:  %s\n', mat2str(round(skew(d)', 3)));
fprintf('skewness of (x_1, x_2), symmetrized data: %s\n', mat2str(round(skew([d -d])', 3)));

%% Results
% What to look for: the data (blue), its mirror image (green, symmetrized case only) and the ICA
% directions (black arrows, from the data mean). Left: the asymmetric data, where the ICA directions
% do not follow the axes of the petals (here they lie along the coordinate axes). Right: the
% symmetrized data, where they follow the axes of the petals.
sk_a = skew(d); sk_s = skew([d -d]);
figure('Position', [50 50 1300 640]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
As = {A_asym, A_sym};
centers = {mn, [0; 0]};
ttl = {sprintf('Asymmetric data (skewness of x_2: %.2f):\nthe ICA directions miss the petals', sk_a(2)), ...
    sprintf('Symmetrized data (skewness of x_2: %.2f):\nthe ICA directions follow the petals', abs(sk_s(2)))};
for p = 1 : 2
    nexttile; hold on
    plot(d(1,:), d(2,:), 'b.', 'MarkerSize', 1);
    if p == 2, plot(-d(1,:), -d(2,:), 'g.', 'MarkerSize', 1); end
    A = As{p}; c = centers{p};
    for k = 1 : 2
        quiver(c(1), c(2), 2*A(1,k), 2*A(2,k), 0, 'k', 'LineWidth', 2);
        quiver(c(1), c(2), -2*A(1,k), -2*A(2,k), 0, 'k', 'LineWidth', 2);
    end
    plot(c(1), c(2), 'ro', 'MarkerFaceColor', 'r');
    axis([-1 1 -1 1]); axis square; grid on; box on
    xlabel('x_1 (a.u.)'); ylabel('x_2 (a.u.)');
    title(ttl{p});
end

%%
% The petals are the same in both data sets; the mirror image only removes the asymmetry (the
% skewness), which JADE does not measure. Yet the directions change: on asymmetric data the ICA
% directions are set by the mismatch between the data and the ICA model, not by the petals.

function s = skew(v)
% Skewness of each row of v.
dv = v - mean(v, 2);
s = mean(dv.^3, 2)./mean(dv.^2, 2).^1.5;
end
