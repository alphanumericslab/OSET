function pos = wavedet_lead(x, fs, qrs, p)
% wavedet_lead - Single-lead wavedet with given R peaks (single-lead path of wavedet_3D.m)
%
%   The single-lead path of wavedet_3D.m (ecg-kit common/wavedet) with
%   external QRS marks (qrs_flag = 1): the excerpt loop, the WT, qrswavef,
%   twavef, pwavef and the consistency rules.
%
%   Method (wavedet_3D.m; Martinez et al. 2004): the record is processed in
%   overlapping excerpts (2^16 samples at 250 Hz by default) to bound the
%   memory of the WT; the overlaps cover the filter transient at both ends. In
%   each excerpt the QRS of every beat is delineated first, then the T wave
%   (its window starts after the QRS end) and the P wave (its window ends
%   before the QRS onset and starts after the previous beat's T end). The last
%   mark of an excerpt is carried to the next one, so that a beat in the
%   overlap is not annotated twice. Order rules then set to NaN the marks that
%   contradict the wave sequence P < QRS < T. Sample numbers are 1-based and
%   global.
%
% Syntax:
%   pos = wavedet_lead(x, fs, qrs, p)
%
% Inputs:
%   x - the lead's samples (padded record, vector)
%   fs - sampling frequency (Hz)
%   qrs - 1-based R samples (sorted, row)
%   p - parameter struct (ecg_delineate_wavedet)
%
% Outputs:
%   pos - struct of 1 x numel(qrs) rows: Pon P Pprima Poff Pscale Ptipo QRSon Q
%         R S Rprima QRSoff Ton T Tprima Toff Ttipo Tscale (1-based global
%         samples, or the morphology codes and scales; NaN where not found), and
%         qrs, the given R peaks. Errors with identifier wavedet:matlab where
%         MATLAB's wavedet raises (the caller then skips the lead, as
%         wavedet_interface.m); error ecg_delineate_wavedet:nsamp for an nsamp
%         shorter than the excerpt overlap.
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

% Every mark starts NaN (not found); a lead without beats returns them so.
fields = {'Pon', 'P', 'Pprima', 'Poff', 'Pscale', 'Ptipo', 'QRSon', 'Q', 'R', 'S', 'Rprima', ...
    'QRSoff', 'Ton', 'T', 'Tprima', 'Toff', 'Ttipo', 'Tscale'};
x = x(:);
n = numel(x);
qrs = double(qrs(:)).';
nb = numel(qrs);
pos = struct();
for k = 1 : numel(fields)
    pos.(fields{k}) = nan(1, nb);
end
pos.qrs = qrs;
if nb == 0
    return
end
path = wavedet_filter_path(fs, p);
% Overlaps (wavedet_3D.m:984-985 / 1024-1025, samples): at the start the scale-5 transient plus 2 s ('mat':
% 1 s), at the end the scale-5 delay ('mat': 1 s), so that every beat lies in the valid WT of some excerpt.
if strcmp(path, 'mat')
    begoverlap = fs; endoverlap = fs;
else
    qf = wavedet_filters(fs, strcmp(path, 'general'));
    l5 = numel(qf{5});
    begoverlap = l5 + 2 * fs;
    endoverlap = floor((l5 - 1) / 2);
end
% Excerpt length: 2^16 samples at 250 Hz, i.e. the same duration (about 262 s) at any fs.
if p.nsamp
    nsamp = double(p.nsamp); % an integer-class value would make the excerpt arithmetic integer
else
    nsamp = 2^16 / 250 * fs;
end
% The next excerpt starts nsamp + 1 - begoverlap - endoverlap samples later: a shorter excerpt would move the
% start backwards, so it is rejected rather than clipped.
nsamp_min = ceil(begoverlap + endoverlap);
if nsamp < nsamp_min
    error('ecg_delineate_wavedet:nsamp', ['nsamp = %g samples is shorter than the excerpt overlap: ' ...
        'at least %d samples at %g Hz (begoverlap + endoverlap)'], nsamp, nsamp_min, fs);
end
% Excerpt loop state: first/last sample of the excerpt, last valid WT sample, and the last annotation handed
% on (its sample and its type: 5 QRS, 6 QRSoff, 8 T, 9 Tprima, 10 Toff; 0 none yet).
inisamp = 1; endsamp = 0;
samp_end = 1;
ultimo_anot = 1; typ = 0;
while endsamp + 1 < n % loop while samples remain after the last excerpt (wavedet_3D.m:1039)
    firstnewsamp = samp_end;
    endsamp = min(inisamp + nsamp - 1, n);
    inisamp = round(inisamp); endsamp = round(endsamp); nsamp = round(nsamp);
    sig = x(inisamp : min(endsamp, n));
    [w, l5, d5] = wavedet_wt_excerpt(sig, fs, path, p.fix_wt_roundoff, p.fix_qs_wt_delay);
    % Global samples of the first and last WT rows; local sample = global - samp1 + 1.
    samp1 = inisamp + l5 - 1;
    samp_end = endsamp - d5;
    % Beats of this excerpt: from 1 s before the first new sample (the overlap, re-delineated with context),
    % and at least 0.05 s after the first WT row, up to the last WT row.
    first = max(firstnewsamp - ceil(fs), samp1 - 1 + ceil(fs * 0.05));
    sel = find(qrs >= first & qrs <= samp_end);
    if ~isempty(sel)
        iv = [sel(1), sel(end)];
        time = qrs(sel) - samp1 + 1;
        % QRS of every beat of the excerpt.
        q = wavedet_qrswavef(w, time, fs, p);
        for k = {'QRSon', 'Q', 'R', 'S', 'Rprima', 'QRSoff'}
            pos.(k{1})(sel) = q.(k{1}) + samp1 - 1;
        end
        % wavedet_3D.m:1587-1599: beats with no QRS onset peak shorten `intervalo` by the position
        % of the last such beat (fix_intervalo_nan_piconset)
        iv_end = iv(2);
        bad = find(isnan(q.piconset));
        if ~isempty(bad) && ~p.fix_intervalo_nan_piconset
            iv_end = iv(2) - bad(end);
        end
        % wavedet_3D.m:1647-1672: the first beat of the excerpt overlapping the last mark of the previous one.
        % While its QRS onset precedes the last mark handed on: after a T end or a QRS end, drop that mark or
        % this QRS onset, whichever lies farther from its own peak; after a T', T or R peak, drop the onset.
        i1 = iv(1);
        while pos.QRSon(i1) < ultimo_anot
            % The first beat of the record has no previous beat: MATLAB's wavedet fails on the index 0 here, and
            % the same error lets the caller skip the lead as wavedet_interface.m does.
            if i1 - 1 < 1
                error('wavedet:matlab', 'Index in position 1 is invalid.');
            end
            if typ == 10 % last mark a T end
                if (pos.qrs(i1) - pos.QRSon(i1)) < (pos.Toff(i1 - 1) - pos.T(i1 - 1))
                    pos.Toff(i1 - 1) = NaN;
                    if isnan(pos.Tprima(i1 - 1))
                        ultimo_anot = pos.T(i1 - 1); typ = 8;
                    else
                        ultimo_anot = pos.Tprima(i1 - 1); typ = 9;
                    end
                else
                    pos.QRSon(i1) = NaN;
                end
            elseif any(typ == [9 8 5]) % last mark a T', a T peak or an R peak
                pos.QRSon(i1) = NaN;
            else
                if (pos.qrs(i1) - pos.QRSon(i1)) < (pos.QRSoff(i1 - 1) - pos.qrs(i1 - 1))
                    % wavedet_3D.m:1665 writes a new field `qrsoff` (typo), QRSoff is kept (fix_qrsoff_typo)
                    if p.fix_qrsoff_typo
                        pos.QRSoff(i1 - 1) = NaN;
                    end
                    ultimo_anot = pos.qrs(i1 - 1); typ = 5;
                else
                    pos.QRSon(i1) = NaN;
                end
            end
        end
        % T wave, after the QRS (local S and QRS end of the beats).
        S_loc = pos.S(sel) - samp1 + 1;
        off_loc = pos.QRSoff(sel) - samp1 + 1;
        t = wavedet_twavef(w, time, S_loc, off_loc, pos.qrs, fs, p);
        for k = {'Ton', 'T', 'Tprima', 'Toff'}
            pos.(k{1})(sel) = t.(k{1}) + samp1 - 1;
        end
        pos.Ttipo(sel) = t.Ttipo;
        pos.Tscale(sel) = t.Tscale;
        pos = rules_after_t(pos);
        % P wave, before the QRS onset and after the previous beat's T end.
        pw = wavedet_pwavef(w, time, iv, pos, samp1, ultimo_anot, fs, p);
        for k = {'Pon', 'P', 'Poff', 'Pprima'}
            pos.(k{1})(sel) = pw.(k{1}) + samp1 - 1;
        end
        pos.Pscale(sel) = pw.Pscale;
        pos.Ptipo(sel) = pw.Ptipo;
        % wavedet_3D.m:1805-1841: last annotation of the excerpt, the latest mark found of its last beat (T end,
        % T', T peak or QRS end; else the R peak), handed to the next excerpt.
        if iv_end > 0
            j = min(iv_end, nb);
            found = false;
            % the annotation types of wavedet_3D.m
            keys = {'Toff', 'Tprima', 'T', 'QRSoff'};
            tys = [10 9 8 6];
            for kk = 1 : 4
                if ~isnan(pos.(keys{kk})(j))
                    ultimo_anot = pos.(keys{kk})(j); typ = tys(kk);
                    found = true;
                    break
                end
            end
            if ~found
                ultimo_anot = ceil(pos.qrs(j)); typ = 5; % whole sample at or after the R peak (wavedet_3D.m:1820)
            end
        end
    end
    % Next excerpt: overlapping this one by begoverlap + endoverlap - 1 samples.
    inisamp = endsamp + 2 - endoverlap - begoverlap;
end
pos = final_rules(pos, p);
end

function pos = rules_after_t(pos)
% wavedet_3D.m:1766-1776 (applied to every beat after the T-wave delineation of an excerpt).
% Order rules, each setting a mark to NaN (integer samples): a QRS onset less than 2 samples before the R wave
% (or after it); a QRS end less than 2 samples before the T onset or the T peak (or after them), or less than 2
% samples after the R peak or the R wave; a T end less than 2 samples after, or a T onset less than 2 samples
% before, the T peak (or beyond it); a QRS end or T end at or after the next beat's R peak (a QRS end also: at
% or after the next beat's R wave).
pos.QRSon(pos.R <= pos.QRSon + 1) = NaN;
pos.QRSoff(pos.QRSoff >= pos.Ton - 1) = NaN;
pos.QRSoff(pos.QRSoff >= pos.T - 1) = NaN;
pos.QRSoff(pos.QRSoff <= pos.qrs + 1) = NaN;
pos.QRSoff(pos.R >= pos.QRSoff - 1) = NaN;
pos.Toff(pos.Toff <= pos.T + 1) = NaN;
pos.Ton(pos.Ton >= pos.T - 1) = NaN;
% Against the next beat: only over the beats with an R peak.
m = sum(pos.qrs > 0);
if m > 1
    a = pos.QRSoff(1 : m - 1);
    a(a >= pos.R(2 : m)) = NaN;
    a(a >= pos.qrs(2 : m)) = NaN;
    pos.QRSoff(1 : m - 1) = a;
    b = pos.Toff(1 : m - 1);
    b(b >= pos.qrs(2 : m)) = NaN;
    pos.Toff(1 : m - 1) = b;
end
end

function pos = final_rules(pos, p)
% wavedet_3D.m:1862-1873 (+ fix_lead_order_rules: a QRS onset at or after the R peak, wavedet_interface.m:155).
% Final order rules of a lead: P marks at or after the R peak or the QRS onset, a P (T) onset at or after its
% peak and a P (T) end at or before its peak are set to NaN.
if p.fix_lead_order_rules
    pos.QRSon(pos.QRSon >= pos.qrs) = NaN;
end
for ref = {'qrs', 'QRSon'}
    for k = {'Pon', 'P', 'Pprima', 'Poff'}
        pos.(k{1})(pos.(k{1}) >= pos.(ref{1})) = NaN;
    end
end
pos.Pon(pos.Pon >= pos.P) = NaN;
pos.Poff(pos.Poff <= pos.P) = NaN;
pos.Ton(pos.Ton >= pos.T) = NaN;
pos.Toff(pos.Toff <= pos.T) = NaN;
end
