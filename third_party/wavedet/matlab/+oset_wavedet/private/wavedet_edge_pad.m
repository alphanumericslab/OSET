function [pad0, pad1] = wavedet_edge_pad(fs, path)
% wavedet_edge_pad - Samples added before and after the record (param pad_edges)
%
%   Without padding, beats near the ends of the record are lost: wavedet
%   discards or zeroes the WT rows where its filters are not fully inside
%   the record. The rows the original discards or zeroes: qspfilt5/general drop the
%   first l5-1 and last d5 WT samples (wavedet_3D.m:1223-1224) and skip beats
%   within 0.05 fs of the first row (:1455); 'mat' zeroes the first and last
%   delay rows of each scale (qs_wt.m:106). The record is padded with its edge
%   values (a flat baseline, whose WT is 0, so no wave is created there); each
%   pad covers the discarded rows plus one sample.
%
% Syntax:
%   [pad0, pad1] = wavedet_edge_pad(fs, path)
%
% Inputs:
%   fs - sampling frequency (Hz)
%   path - filter path of the WT: 'qspfilt5', 'mat' or 'general'
%
% Outputs:
%   pad0, pad1 - samples to add at the start and at the end
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: Python port (ecg-diagnosis project, R99) and MATLAB port of the
%       Python version, moved to OSET
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% 'mat': the largest delay over the scales (rounded group delay, as qs_wt), plus the 0.05 s beat guard at the start.
if strcmp(path, 'mat')
    filt = wavedet_qs_mat_filters(fs);
    dmax = max(arrayfun(@(e) floor(sum(e.gd) + 0.5), filt));
    pad0 = dmax + ceil(0.05 * fs);
    pad1 = dmax + 1;
else
    % FIR paths: the scale-5 filter length l5 at the start (l5 - 1 discarded rows + the 0.05 s beat guard,
    % plus one sample) and its delay d5 = floor((l5 - 1) / 2) at the end, plus one sample.
    q = wavedet_filters(fs, strcmp(path, 'general'));
    l5 = numel(q{5});
    pad0 = l5 + ceil(0.05 * fs);
    pad1 = floor((l5 - 1) / 2) + 1;
end
end
