% example_fecg_bss_comparison - Fetal ECG extraction and denoising by PCA, ICA
%   (JADE) and periodic component analysis (PiCA) on the maternal, the fetal
%   and both R-peak sequences, with the fetal ECG rebuilt from selected
%   components.
%
% Revision History:
%   2008: First release (testPCAICAPiCAfECGExtraction and
%       testPCAICAPiCAfECGDenoising)
%   2026: The two legacy scripts are one example (snake_case). jade_r
%       replaces the third-party jade; the third-party FastICA and SOBI
%       results were left out (no Python twin in OSET); the fetal components
%       (selected by visual inspection) are components 7 and 8 of jade_r
%       (the legacy script used components 3 and 5 of jade, whose order
%       differs); the PCA eigenvectors are sign-normalized (largest entry
%       positive); pica, peak_det_local_search and
%       plot_multichannel_data replace PiCA, PeakDetection and PlotECG.
%       Python twin: python/examples/fetal-ecg/example_fecg_bss_comparison.py
%   2026: Renamed from test_fecg_bss_comparison (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Fetal ECG extraction and denoising by PCA, ICA (JADE) and PiCA (maternal, fetal and both peaks)
% Blind source separation (BSS) is the classical approach to non-invasive fetal ECG extraction from
% multichannel abdominal recordings. This example compares three linear decompositions on the same
% recording:
%
% * PCA: orthogonal components ordered by their variance; the maternal ECG dominates the first ones,
%   and the fetal ECG is usually not separated;
% * ICA (JADE): statistically independent components; the maternal and fetal ECGs are usually in
%   different components;
% * PiCA (periodic component analysis): components ordered by their periodicity with respect to a
%   given R-peak sequence. With the maternal R-peaks, the first components are maternal; with the
%   fetal R-peaks, the first components are fetal; with both, the components are ordered by their
%   periodicity with both rhythms.
%
% What to look for: compare how the fetal ECG appears in each decomposition, and the fetal ECG
% reconstructed from two components (by JADE and by the fetal PiCA). Note that the fetal JADE
% component used for the fetal R-peaks was selected by visual inspection; PiCA, in contrast, ranks
% the components automatically once the R-peaks are known.

clear
close all
clc

%% Data
% The 8 channels of the DaISy recording, with the baseline wander removed (lowpass at 1.5 Hz
% subtracted).
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
time = (0:size(data, 2)-1)/fs;
x = data - lp_filter_zero_phase(data, 1.5/fs);

%% PCA
% The eigenvectors of the covariance matrix (with a deterministic sign convention), sorted by
% decreasing eigenvalue.
% PCA
[V, D] = eig((cov(x') + cov(x')')/2);
[~, imax] = max(abs(V));
V = V .* sign(V(sub2ind(size(V), imax, 1:size(V, 2))));
[lambdas, I_pca] = sort(diag(D), 'descend');
s_pca = V(:, I_pca)'*x;

%% ICA
% The fetal ECG is reconstructed from the fetal independent components 7 and 8.
% ICA (JADE)
W_jade = jade_r(x);
s_jade = W_jade*x;
A_jade = pinv(W_jade);
xden_jade = A_jade(:, [7 8])*s_jade([7 8], :); % the fetal components

%% Maternal and fetal R-peaks
% The maternal R-peaks on channel 6, and the fetal R-peaks on the fetal independent component.
% maternal and fetal R-peaks
mref = x(6,:);
mpeaks = peak_det_local_search(mref, 1.4/fs);
fref = s_jade(7,:); % CAUTION: COMPONENT SELECTED BY VISUAL INSPECTION
fpeaks = peak_det_local_search(fref, 2.2/fs);

%% PiCA
% The fetal ECG is reconstructed from the two most fetal-periodic components.
% PiCA on the maternal, the fetal and both R-peak sequences
s_pica_m = pica(x, mpeaks);
[s_pica_f, W_pica_f, A_pica_f] = pica(x, fpeaks);
xden_pica_f = A_pica_f(:, [1 2])*s_pica_f([1 2], :);
s_pica_mf = pica(x, mpeaks, fpeaks);

%% Results
% The R-peak detections, the components of each method and the reconstructed fetal ECGs.
figure
plot(time, mref);
hold on
plot(time(mpeaks == 1), mref(mpeaks == 1), 'ro');
grid
title('maternal R-peak detection');
figure
plot(time, fref);
hold on
plot(time(fpeaks == 1), fref(fpeaks == 1), 'ro');
grid
title('fetal R-peak detection');
plot_multichannel_data(x, 8, 'b', fs, 'Original data');
plot_multichannel_data(s_pca, 8, 'g', fs, 'PCA Results');
figure; semilogy(lambdas, 'bo'); grid; title('eigenvalue distribution plot');
plot_multichannel_data(s_jade, 8, 'r', fs, 'JADE Results');
plot_multichannel_data(xden_jade, 8, 'r', fs, 'fECG after denoising by JADE');
plot_multichannel_data(s_pica_m, 8, 'm', fs, 'Maternal-based PiCA Results');
plot_multichannel_data(s_pica_f, 8, 'k', fs, 'Fetal-based PiCA Results');
plot_multichannel_data(xden_pica_f, 8, 'k', fs, 'fECG after denoising by fetal-based PiCA');
plot_multichannel_data(s_pica_mf, 8, 'b', fs, 'Maternal-Fetal based PiCA Results');
