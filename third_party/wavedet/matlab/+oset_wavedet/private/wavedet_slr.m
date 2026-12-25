function [out, kept] = wavedet_slr(marks, fs, p)
% wavedet_slr - Multilead marks from the single-lead marks by the single-lead rules (SLR.m, 10-mark case).
%
%   Method (single-lead rules; Laguna et al. 1994, Almeida et al. 2009): each
%   lead is delineated alone and the multilead mark of a beat is chosen from
%   the leads' marks. A peak is the median over the leads. An onset is the
%   earliest lead onset that at least k other leads confirm within a tolerance
%   delta after it, an end the latest lead end confirmed within delta before
%   it; the earlier (later) lead marks without that support are discarded.
%   delta is 4 ms for the P onset and end, 12 ms for the QRS onset and the T
%   onset and end, 10 ms for the QRS end (SLR.m). Beats seen in fewer than k+1
%   leads (SLR.m:185) and beats closer than refrper to the previous one
%   (SLR.m:200) are dropped. The beat synchronisation of SLR.m:184
%   (sincronizabeats.m) is the identity here, since all leads share the same R
%   peaks.
%
% Syntax:
%   [out, kept] = wavedet_slr(marks, fs, p)
%
% Inputs:
%   marks - n_beats x 10 x n_leads lead marks in samples (NaN where not
%           found), columns Pon P Poff QRSon qrs QRSoff Ton T Tprima Toff
%   fs - sampling frequency (Hz)
%   p - parameter struct (slr_k, refrper, fix_slr_ton)
%
% Outputs:
%   out - n_beats x 10 multilead marks in samples (NaN: not confirmed, or a
%         beat not kept)
%   kept - n_beats x 1 logical, the beats kept
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% References:
%   Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in
%   multilead ECG signals: validation with the CSE database. Comput Biomed Res
%   1994;27(1):45-60.
%   Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using
%   spatially projected leads from wavelet transform loops. IEEE Trans Biomed
%   Eng 2009;56(8):1996-2005. doi:10.1109/TBME.2009.2021658
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular
%   signal processing. J Open Res Softw 2016;4:e8. doi:10.5334/jors.86
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

nb = size(marks, 1);
nm = size(marks, 2);
qrs_col = 5; % column of the R peak in the marks
k = fix(p.slr_k); % an integer count, truncated as Python's int()
% Tolerances from ms to samples (ms per mark, SLR.m; NaN: a peak, not tested).
delta = [4 NaN 4 12 NaN 10 12 NaN NaN 12] * fs / 1000;
% Columns of the marks (SLR.m): the peaks P, qrs, T, T'.
peaks = [2 5 8 9];
% Columns of the marks: onsets Pon, QRSon, Ton; ends Poff, QRSoff, Toff. SLR.m:151 lists the onsets as
% [1 4 6], where 6 is the QRS end, so the T onset (7) is never set; fix_slr_ton uses 7 instead.
if p.fix_slr_ton
    onsets = [1 4 7];
else
    onsets = [1 4 6];
end
ends = [3 6 10];
nl = size(marks, 3);
qm = reshape(marks(:, qrs_col, :), nb, nl);
% Beats seen in fewer than k+1 leads are dropped (SLR.m:185).
kept = sum(~isnan(qm), 2) >= k + 1;
% Beats whose median R peak follows the previous kept beat within the refractory period are dropped.
idx = find(kept);
qmed = median(qm(idx, :), 2, 'omitnan');
drop = find(diff(qmed) < p.refrper * fs) + 1;
kept(idx(drop)) = false;
out = nan(nb, nm);
rows = find(kept);
% Peaks: the median over the leads.
for mk = peaks
    out(rows, mk) = median(reshape(marks(rows, mk, :), numel(rows), nl), 2, 'omitnan');
end
% Onsets and ends: the lead marks sorted from the outermost (earliest onset, latest end); the outermost is
% dropped while the k-th next one lies farther than delta from it. Fewer than k+1 marks: NaN.
jobs = [onsets, ends; false(1, numel(onsets)), true(1, numel(ends))];
for j = 1 : size(jobs, 2)
    mk = jobs(1, j);
    is_end = jobs(2, j);
    d = delta(mk);
    for b = rows.'
        kk = reshape(marks(b, mk, :), 1, []);
        kk = sort(kk(~isnan(kk)));
        if numel(kk) <= k
            out(b, mk) = NaN;
            continue
        end
        if is_end
            kk = fliplr(kk);
            while numel(kk) > k && kk(k + 1) < kk(1) - d
                kk(1) = [];
            end
        else
            while numel(kk) > k && kk(k + 1) > kk(1) + d
                kk(1) = [];
            end
        end
        % Only k marks left: no mark is confirmed by k others.
        if numel(kk) == k
            out(b, mk) = NaN;
        else
            out(b, mk) = kk(1);
        end
    end
end
end
