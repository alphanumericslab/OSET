function [w, l5, d5] = wavedet_wt_excerpt(sig, fs, path, roundoff, qs_delay_fix)
% wavedet_wt_excerpt - The WT of an excerpt and the offsets of its first row (wavedet_3D.m:1221-1243)
%
%   w has one row per sample from l5 - 1 samples after the excerpt's first
%   sample (0 for 'mat') to d5 samples before its end, each scale shifted by
%   its own filter delay so that row j of every column is the WT centered at the
%   same sample.
%
%   roundoff (fix_wt_roundoff) sets to 0 the WT values below the floating-point
%   error bound of the FIR sum, L*eps*sum|q|*max|x| per scale, so that a flat
%   (quantized) stretch of the ECG has an exactly zero WT and the zero
%   crossings found there do not depend on the rounding of the filter
%   coefficients and of the summation.
%
% Syntax:
%   [w, l5, d5] = wavedet_wt_excerpt(sig, fs, path, roundoff, qs_delay_fix)
%
% Inputs:
%   sig - excerpt (vector)
%   fs - sampling frequency (Hz)
%   path - 'qspfilt5', 'mat' or 'general' (wavedet_filter_path)
%   roundoff - true: zero the WT below the round-off bound (default false)
%   qs_delay_fix - true: fix_qs_wt_delay for the 'mat' banks (default false)
%
% Outputs:
%   w - WT, rows = samples from samp1 = first sample + l5 - 1, columns = scales
%       1..5 (0 rows when the excerpt is shorter than the scale-5 filter)
%   l5 - length of the scale-5 filter (1 for 'mat', whose WT has the excerpt's
%        length)
%   d5 - delay of the scale-5 filter in samples (0 for 'mat')
%
% License:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular
%   signal processing. J Open Res Softw 2016;4:e8. doi:10.5334/jors.86
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python port (ecg-diagnosis project), kept in step with it
%
% Authors:
%   Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna (wavedet)
%   Mariano Llamedo Soria, Andres Demski (ecg-kit)
%   Reza Sameni, 2026: Python port, MATLAB port and migration to OSET
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4, roundoff = false; end
if nargin < 5, qs_delay_fix = false; end
sig = sig(:);
if strcmp(path, 'mat')
    filt = wavedet_qs_mat_filters(fs);
    w = wavedet_qs_wt(sig, filt, qs_delay_fix);
    coefs = {filt.b};
    % qs_wt compensates the delay itself and keeps the excerpt's length.
    l5 = 1; d5 = 0;
else
    q = wavedet_filters(fs, strcmp(path, 'general'));
    % Each filter is antisymmetric about its center: scale k is delayed by ds(k) samples.
    ls = cellfun(@numel, q);
    ds = floor((ls - 1) / 2);
    l5 = ls(5); d5 = ds(5);
    % Drop the transient of the longest filter (scale 5), then align every scale on the same samples.
    wt = wavedet_wavt5(sig, q);
    wt = wt(l5 : end, :);
    m = size(wt, 1) - d5;
    % An excerpt shorter than the scale-5 filter has no valid WT row.
    if m <= 0
        w = zeros(0, 5);
        return
    end
    w = zeros(m, 5);
    for k = 1 : 5
        w(:, k) = wt(ds(k) + 1 : ds(k) + m, k);
    end
    coefs = q;
end
% Floating-point error bound of an FIR sum per scale: length x eps x sum|b| x max|x|.
if roundoff && ~isempty(sig)
    xmax = max(abs(sig));
    for k = 1 : numel(coefs)
        b = coefs{k};
        tol = numel(b) * eps * sum(abs(b)) * xmax;
        w(abs(w(:, k)) <= tol, k) = 0;
    end
end
end
