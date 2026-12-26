function [index, rank] = sqi_pseudo_periodicity(x, ff, fs, varargin)
% sqi_pseudo_periodicity - Signal quality index based on pseudo-periodicity measures.
%
%   The ECG is pseudo-periodic: its beats repeat with a slowly varying
%   period (the RR interval). For each channel i, the R-peaks are detected
%   on that channel (peak_det_local_search at the rough heart rate ff) and
%   the quality of the repetition at that rhythm is measured, either on the
%   beats of channel i alone or, as in periodic component analysis (PiCA,
%   Sameni et al. 2008), on the beat-to-beat covariance of all channels.
%   The channel means are removed first. With the R-peaks of channel i,
%   x0 = x(:, tt0) and x1 = x(:, tt1) are the samples of all channels at
%   the same cardiac phase of consecutive beats (synchronous_phase_samples),
%   C01 = x0*x1'/n (beat-to-beat covariance), C00 = x0*x0'/n (zero-lag),
%   C11 = x1*x1'/n, all symmetrized, and Bavg = (C00 + C11)/2. Since
%   |w'*C01*w| <= (w'*C00*w + w'*C11*w)/2 for every w (Cauchy-Schwarz and
%   AM-GM), the methods normalized by Bavg are in [-1, 1].
%
% Syntax:
%   [index, rank] = sqi_pseudo_periodicity(x, ff, fs)
%   [index, rank] = sqi_pseudo_periodicity(x, ff, fs, method, num_peak_det_itr, ranking_mode, plot_results)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   ff: Rough estimate of the heart rate (Hz), e.g. 72/60 = 1.2 for 72 bpm.
%   fs: Sampling frequency (Hz).
%   method (optional): 'STACKED_BEATS', 'AUTOCORR', 'GEVD', 'TRACE', 'EVD',
%       'GEVD-LEGACY' or 'TRACE-LEGACY'; see Methods. Default:
%       'STACKED_BEATS'
%   num_peak_det_itr (optional): Number of iterations of the peak detector.
%       Default: 1
%   ranking_mode (optional): Sorting order of the ranking ('ascend' or
%       'descend'). Default: 'descend'
%   plot_results (optional): Plot each channel with its detected R-peaks
%       (0 or 1). Default: 0
%
% Outputs:
%   index: Signal quality index of each channel (channels x 1; dimensionless:
%       a share in [0, 1] or a correlation in [-1, 1], see Methods). NaN for
%       a channel on which the index is undefined: a flat channel (zero
%       energy after mean removal, e.g. all zeros), a channel with a NaN
%       sample, or one on which fewer than two R-peaks are found.
%   rank: Channel numbers sorted by index in ranking_mode order
%       (channels x 1); the channels with a NaN index are last in either
%       order.
%
% Methods:
%   'STACKED_BEATS': the beats of channel i (windows of one mean RR interval,
%       made odd, around its R-peaks; event_stacker) are stacked, and the
%       index is the share of the leading eigenvalue of their Gram matrix:
%       how well one beat shape explains all beats.
%   'AUTOCORR': C01(i,i)/Bavg(i,i), the beat-to-beat correlation of
%       channel i itself, in [-1, 1] (1: perfectly repeating beats). The
%       only per-channel method: it does not depend on the other channels.
%   'GEVD': largest generalized eigenvalue of (C01, Bavg), the best
%       beat-to-beat correlation reached by any combination of channels
%       at the rhythm detected on channel i, in [-1, 1]. Computed with
%       gevd_spd (default relative floor sqrt(eps)): with linearly
%       dependent channels (e.g. the limb leads of a 12-lead ECG) Bavg is
%       singular and its eigenvalues below the floor are raised to it,
%       which keeps the result in [-1, 1].
%   'TRACE': trace(C01)/trace(Bavg), the beat-to-beat correlation of the
%       total power of all channels at that rhythm, in [-1, 1].
%   'EVD': share of the leading eigenvalue of C00 (power of the strongest
%       spatial direction). C01 is not used, so it does not measure
%       periodicity, and it is nearly the same for every channel.
%   'GEVD-LEGACY', 'TRACE-LEGACY': 'GEVD' and 'TRACE' as defined before
%       2026, normalized by C00 alone, for reproducing earlier results:
%       lambda_max/sum(lambda) of the generalized eigenvalues of (C01, C00),
%       which is unbounded on channels without ECG (e.g. 684.6 and -10.8),
%       and trace(C01)/trace(C00).
%   'GEVD' and 'TRACE' use all channels: they score the rhythm detected
%   on channel i, not the cleanliness of channel i (a noise channel whose
%   detected peaks fall near the true RR interval still scores high).
%   Use 'AUTOCORR' or 'STACKED_BEATS' to rank the channels themselves.
%   The R-peaks are detected with omit_close_peaks on, which removes
%   one-sample double detections; the -LEGACY methods detect them as
%   before 2026 (omit_close_peaks off).
%
% References:
%   R. Sameni, C. Jutten, M. B. Shamsollahi, Multichannel electrocardiogram
%   decomposition using periodic component analysis, IEEE Transactions on
%   Biomedical Engineering 2008;55(8):1935-1940, doi:10.1109/TBME.2008.919714.
%   R. Sameni, C. Jutten, M. B. Shamsollahi, A deflation procedure for
%   subspace decomposition, IEEE Transactions on Signal Processing
%   2010;58(4):2363-2374, doi:10.1109/TSP.2009.2037353.
%
% Revision History:
%   2019: First release
%   2023: Added other modes and renamed from deprecated version ChannelIndex13
%   2026: 'GEVD' and 'TRACE' normalized by the averaged power
%       Bavg = (C00 + C11)/2, bounded to [-1, 1] ('GEVD' was unbounded on
%       channels without ECG); new method 'AUTOCORR'; the earlier methods
%       kept as 'GEVD-LEGACY' and 'TRACE-LEGACY'. R-peaks detected with
%       omit_close_peaks on for all but the -LEGACY methods.
%   2026: 'GEVD' computed with gevd_spd (regularized Bavg): defined and in
%       [-1, 1] for linearly dependent channels (12-lead ECG).
%   2026 (v5.1.0): A flat channel (e.g. all zeros), a channel with a NaN
%       sample or with fewer than two detected R-peaks gets a NaN index
%       and is ranked last in either ranking mode (it was ranked first in
%       'descend' mode, and the default 'STACKED_BEATS' method errored).
%
% Authors:
%   Reza Sameni, 2019-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for optional input arguments and set default values
if nargin > 3 && ~isempty(varargin{1})
    method = varargin{1};
else
    method = 'STACKED_BEATS';
end

if nargin > 4 && ~isempty(varargin{2})
    num_peak_det_itr = varargin{2};
else
    num_peak_det_itr = 1;
end

% Check for sorting mode argument
if nargin > 5 && ~isempty(varargin{3})
    ranking_mode = varargin{3};
    if ~isequal(ranking_mode, 'ascend') && ~isequal(ranking_mode, 'descend')
        error('Undefined ranking mode. Please use ''ascend'' or ''descend''.');
    end
else
    ranking_mode = 'descend';
end

if nargin > 6 && ~isempty(varargin{4})
    plot_results = varargin{4};
else
    plot_results = 0;
end

if ~any(strcmp(method, {'STACKED_BEATS', 'EVD', 'GEVD', 'TRACE', 'AUTOCORR', 'GEVD-LEGACY', 'TRACE-LEGACY'}))
    error('undefined method');
end

L1 = size(x,1);

index = zeros(L1, 1);
% Zero-mean channels, so that the products below are covariances
x = x - mean(x,2);

% Omit one-sample double detections; the -LEGACY methods keep the earlier
% detection (omit_close_peaks off)
omit_close_peaks = ~any(strcmp(method, {'GEVD-LEGACY', 'TRACE-LEGACY'}));

for i = 1 : L1
    % A flat channel (no energy about its mean) or a NaN sample: no rhythm to measure
    if ~(sum(x(i,:).^2) > 0)
        index(i) = NaN;
        continue
    end
    % R-peaks detected on channel i set the rhythm at which all methods measure the repetition
    [peaks, peak_indexes] = peak_det_local_search(x(i,:), ff/fs, [], num_peak_det_itr, [], omit_close_peaks);
    % Fewer than two R-peaks: no pair of consecutive beats, the index is undefined
    if numel(peak_indexes) < 2
        index(i) = NaN;
        continue
    end
    if plot_results
        tt = (0:length(x(i, :))-1)/fs;
        figure
        plot(tt, x(i,:));
        hold on
        plot(tt(peak_indexes), x(i, peak_indexes), 'ro', 'markersize', 14);
        grid
        xlabel('time(s)');
        ylabel('Amplitude');
        title(['channel #', num2str(i)]);
    end

    % Sample pairs of equal cardiac phase in consecutive beats (periodic component analysis)
    [tt0, tt1] = synchronous_phase_samples(peaks);
    A = x(:,tt0)*x(:,tt1)'/length(tt0); % beat-to-beat (lag one beat) covariance
    B = x(:,tt0)*x(:,tt0)'/length(tt0); % zero-lag covariance (EVD)
    C11 = x(:,tt1)*x(:,tt1)'/length(tt0); % zero-lag covariance of the later beats

    A = (A + A') / 2;
    B = (B + B') / 2;
    % Averaged power: |w'*A*w| <= (w'*B*w + w'*C11*w)/2 (Cauchy-Schwarz and
    % AM-GM), so the generalized eigenvalues of (A, Bavg) are in [-1, 1]
    Bavg = (B + (C11 + C11') / 2) / 2;

    switch method
        case 'EVD'
            [~, D] = eig(B);
            eigs_sorted = sort(diag(D), 'descend');
            index(i) = eigs_sorted(1)/sum(eigs_sorted);
        case 'GEVD'
            % Shared GEVD step (gevd_spd, default relative floor): Bavg is
            % singular for linearly dependent channels (e.g. the limb leads
            % of a 12-lead ECG)
            [~, lambda] = gevd_spd(A, Bavg);
            index(i) = lambda(1);
        case 'TRACE'
            index(i) = trace(A)/trace(Bavg);
        case 'GEVD-LEGACY' % pre-2026 'GEVD' (unbounded)
            [~, D] = eig(A, B);
            eigs_sorted = sort(diag(D), 'descend');
            index(i) = eigs_sorted(1)/sum(eigs_sorted);
        case 'TRACE-LEGACY' % pre-2026 'TRACE'
            index(i) = trace(A)/trace(B);
        case 'AUTOCORR'
            index(i) = A(i, i)/Bavg(i, i);
        case 'STACKED_BEATS'
            % Beats of one mean RR interval (made odd for a centered window);
            % leading eigenvalue share of their Gram matrix
            event_width = round(mean(diff(peak_indexes)));
            if mod(event_width, 2) == 0
                event_width = event_width + 1;
            end
            stacked_beats = event_stacker(x(i, :), peak_indexes, event_width);
            [~, D] = eig(stacked_beats*stacked_beats');
            eigs_sorted = sort(diag(D), 'descend');
            index(i) = eigs_sorted(1)/sum(eigs_sorted);
        otherwise
            error('undefined method');
    end

end

% Rank the channels; an undefined (NaN) index is ranked last in either order
[~, rank] = sort(index, ranking_mode, 'MissingPlacement', 'last');
end
