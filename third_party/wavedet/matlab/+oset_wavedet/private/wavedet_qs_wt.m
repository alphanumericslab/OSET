function wt = wavedet_qs_wt(x, filters, fix_delay)
% wavedet_qs_wt - WT with ecg-kit's cached filter banks, delay-compensated (common/qs_wt.m)
%
%   qs_wt.m:104 drops 2*delay + cant_casc output samples: with two cascaded
%   stages the total delay is delay but the cascade has 2*delay + 1 taps, so
%   the WT comes out one sample early. fix_delay (param fix_qs_wt_delay) drops
%   2*delay + 1 samples, so that row j is the WT centred at sample j. The first
%   and last delay rows of each scale are zero (no full filter window).
%
% Syntax:
%   wt = wavedet_qs_wt(x, filters, fix_delay)
%
% Inputs:
%   x - signal (vector)
%   filters - struct array from wavedet_qs_mat_filters
%   fix_delay - true to centre the WT (default false)
%
% Outputs:
%   wt - numel(x) x numel(filters) WT, same length as x
%
% Licence:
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

if nargin < 3
    fix_delay = false;
end
x = x(:);
n = numel(x);
wt = zeros(n, numel(filters));
for ii = 1 : numel(filters)
    b = filters(ii).b;
    gd = filters(ii).gd;
    % Total delay of the cascade (rounded to a sample) and its number of stages.
    delay = floor(sum(gd) + 0.5);
    if fix_delay
        flen = 2 * delay + 1;
    else
        flen = 2 * delay + numel(gd);
    end
    % Causal output shifted back by the delay; the first and last delay rows are zero (no full window).
    aux = scipy_lfilter(b, 1, x).';
    c = [zeros(delay, 1); aux(flen : end); zeros(delay + 1, 1)];
    if numel(c) >= n
        wt(:, ii) = c(1 : n);
    else
        wt(:, ii) = [c; zeros(n - numel(c), 1)];
    end
end
end
