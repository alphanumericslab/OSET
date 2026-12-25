function out = wavedet_qrswavef(w, time, fs, p)
% wavedet_qrswavef - QRS delineation of wavedet (qrswavef.m)
%
%   Method (Martinez et al. 2004, secs. II-D.1 and II-D.2): around each R peak, the WT at
%   scale 2^2 has a pair of modulus maxima of opposite sign, the steepest slopes
%   before and after the main wave. Further significant maxima beyond them
%   (thresholds relative to the largest |WT| near the R peak) reveal the
%   neighbouring waves, whose peaks are the zero crossings of the WT at scale
%   2^1 between consecutive maxima. The waves are labelled Q, R, S, R' from the
%   polarity of the main wave and the waves found. The QRS onset (end) is
%   searched before the outer maximum of the first wave (after that of the last
%   wave) with the threshold factor of that wave. Time limits from the onset to
%   the first wave and from the last wave to the end then reject waves too far
%   from the main one. Sample numbers are 1-based and local to the WT excerpt
%   w. The fixes of the original are switched by params (see the defaults of
%   ecg_delineate_wavedet); with every fix off the port reproduces qrswavef.m.
%
%   Names follow the original: pa/pp the maxima before/after the R peak, za/zaa
%   the first/second zero crossing before the main wave, zp/zpp after it,
%   pantza/pantzaa the maxima before za/zaa, ppostzp/ppostzpp after zp/zpp (the
%   a-prefixed names are their WT values), dermax the largest |WT| at scale 2^2
%   within QRS_window of the R peak.
%
% Syntax:
%   out = wavedet_qrswavef(w, time, fs, p)
%
% Inputs:
%   w - WT excerpt (samples x 5 scales)
%   time - 1-based local R samples
%   fs - sampling frequency (Hz)
%   p - parameter struct (ecg_delineate_wavedet)
%
% Outputs:
%   out - struct of 1 x numel(time) rows (1-based local samples, NaN where not
%         found): QRSon, Q, R, S, Rprima, QRSoff, and piconset, the WT maximum
%         the onset was searched from. Errors (identifier wavedet:matlab) where
%         the original raises (an index outside the excerpt, an impossible
%         labelling).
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
%   2026: MATLAB port of the Python port (ecg-diagnosis project), kept in sync
%         with it (switchable fixes, help text and comments)
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

N = size(w, 1);
f = fs;
% Seconds to samples with MATLAB rounding.
R_ = @(s) round(s * f);
% Windows and thresholds; several windows of the original share one value (the aliases below).
QRS_window = p.QRS_window;
QRSon_window = p.QRSon_window;
QRSoff_window = p.QRSoff_window;
QRS_wtol_paa = p.QRS_wtol_paa;
QRS_wtol_za = p.QRS_wtol_za;
QRS_wtol_pantza = p.QRS_wtol_pantza;
QRS_wtol_pantza_crack = QRS_wtol_pantza;
QRS_wtol_zaa = QRS_wtol_pantza;
QRS_wtol_pantzaa = QRS_wtol_pantza;
QRS_wtol_ppp = p.QRS_wtol_ppp;
QRS_wtol_zp = p.QRS_wtol_zp;
QRS_wtol_ppostzp = p.QRS_wtol_ppostzp;
QRS_wtol_ppostzp_crack = p.QRS_window;
QRS_wtol_zpp = QRS_wtol_zp;
QRS_wtol_ppostzpp = QRS_wtol_ppostzp;
farza = p.farza; farzaa = p.farzaa; farzp = p.farzp; farzpp = p.farzpp;
firstwaverestriction = p.firstwaverestriction;
Qwaverestriction = p.Qwaverestriction;
Rwaverestriction = p.Rwaverestriction;
Rprimarestriction1 = p.Rprimarestriction1;
% qrswavef.m:198 reads Rprimarestriction1 for Rprimarestriction2 (fix_rprima_restriction2)
if p.fix_rprima_restriction2
    Rprimarestriction2 = p.Rprimarestriction2;
else
    Rprimarestriction2 = p.Rprimarestriction1;
end
Srestriction1 = p.Srestriction1; Srestriction2 = p.Srestriction2;
umbral = p.umbral; umbral1p = p.umbral1p; umbral1a = p.umbral1a;
umbral2a = p.umbral2a; umbral2p = p.umbral2p;
Kron = p.Kron; Kroff = p.Kroff; Kq = p.Kq; Ks = p.Ks;
% qrswavef.m:517,542: zero crossings after pp at scale 2 in the negative branch (fix_negative_qrs_zc_scale)
if p.fix_negative_qrs_zc_scale
    zc_neg = 1;
else
    zc_neg = 2;
end

nb = numel(time);
out = struct('QRSon', nan(1, nb), 'Q', nan(1, nb), 'R', nan(1, nb), 'S', nan(1, nb), ...
    'Rprima', nan(1, nb), 'QRSoff', nan(1, nb), 'piconset', nan(1, nb));
% variables that MATLAB keeps from one beat to the next (not reset at qrswavef.m:231)
pantza = []; apantza = []; pantzaa = []; apantzaa = [];
ppostzp = []; appostzp = []; ppostzpp = []; appostzpp = [];
w2 = @(i) wavedet_col(w, i, 2);
seg = @(a, b, s) wavedet_seg(w, a, b, s);
tr = @wavedet_tr;
zc = @wavedet_zerocros;
mm = @wavedet_modmax;

for ib = 1 : nb
    qrs = time(ib);
    R = []; Q = []; S = []; Rprima = []; za = []; zaa = []; zp = []; zpp = [];
    % Every QRS threshold is relative to dermax, the largest |W2| within QRS_window of the R peak.
    dermax = max(abs(seg(max(qrs - R_(QRS_window), 1), min(N, qrs + R_(QRS_window)), 2)));
    if p.fix_flat_beat && ~(dermax > 0)
        % no slope at all around the R peak (flat or disconnected lead): the relative thresholds
        % umbral*dermax ... are 0 and the original returns QRSon = qrs-2, QRSoff = qrs+2 (fix_flat_beat)
        continue
    end
    % Main pair of maxima: the W2 peak nearest before the R peak (pa) and nearest after it (pp).
    pa = wavedet_picant(seg(max(qrs - R_(QRS_window), 1), qrs, 2), qrs);
    pp = wavedet_picpost(seg(qrs, min(N, qrs + R_(QRS_window)), 2), qrs);
    apa = w2(pa);
    app = w2(pp);
    % The two slopes of a wave have opposite signs. If pa and pp do not, the nearest opposite-sign maximum
    % after pp (pp2) or before pa (pa2) replaces one of them: the one present, or the larger in modulus.
    if tr(sign(apa) == sign(app))
        paux = mm(seg(pp + 1, min(pp + R_(QRS_window), N), 2), 0, -sign(app));
        if ~isempty(paux), pp2 = pp + paux(1); else, pp2 = []; end
        paux = mm(flipud(seg(max(1, pa - R_(QRS_wtol_paa)), pa - 1, 2)), 0, -sign(apa));
        if ~isempty(paux)
            % qrswavef.m:251 pa2 = pp - paux(1); the window ends at pa-1 (fix_pa2_reference)
            if p.fix_pa2_reference
                pa2 = pa - paux(1);
            else
                pa2 = pp - paux(1);
            end
        else
            pa2 = [];
        end
        if isempty(pp2)
            if ~isempty(pa2)
                pa = pa2;
                apa = w2(pa2);
            end
        else
            if isempty(pa2)
                pp = pp2;
                app = w2(pp2);
            elseif abs(w2(pp2)) > abs(w2(pa2))
                pp = pp2;
                app = w2(pp2);
            else
                pa = pa2;
                apa = w2(pa2);
            end
        end
    end
    % Farther maxima of the same sign above umbral*dermax (a notched slope) move pa back and pp forward to
    % the farthest one.
    thr = umbral * dermax;
    paa = mm(flipud(seg(max(1, pa - R_(QRS_wtol_paa)), pa - 1, 2)), thr, sign(w2(pa)));
    % same-sign slope beyond pp: a notched (cracked) R wave (qrswavef.m:283); the fix() of the original acts on
    % a whole number here, so it is a no-op
    ppp = mm(seg(pp + 1, fix(min(pp + R_(QRS_wtol_ppp), N)), 2), thr, sign(w2(pp)));
    if ~isempty(paa)
        paa = pa - paa(end);
        pa = paa;
        apa = max(w2(paa), apa);
    end
    if ~isempty(ppp)
        ppp = pp + ppp(end);
        pp = ppp;
        app = max(app, w2(ppp));
    end

    if tr((apa > 0) & (app < 0)) % positive QRS: qRs, Rsr, rsR
        % Wave before the R wave: za, the W1 zero crossing before pa, with pantza, the negative W2 maximum
        % before it (the downslope of a Q wave).
        za = pa - zc(flipud(seg(max(1, pa - R_(QRS_wtol_za)), pa - 1, 1)));
        if ~isempty(za)
            paux = mm(flipud(seg(max(1, za - R_(QRS_wtol_pantza)), za, 2)), 0, -1);
            if ~isempty(paux), pantza = za - paux(1) + 1; else, pantza = []; end
            apantza = w2(pantza);
            % A farther same-sign maximum above umbral2a*dermax (a split slope) moves pantza back; its value
            % keeps the larger modulus.
            paux = mm(flipud(seg(max(1, pantza - R_(QRS_wtol_pantza_crack)), pantza - 1, 2)), ...
                umbral2a * dermax, sign(w2(pantza)));
            if ~isempty(paux)
                paux = pantza - paux(end);
                pantza = paux;
                apantza = sign(w2(paux)) * max(abs(apantza), abs(w2(paux)));
            end
            % No wave there when that slope has the wrong sign or is not significant (below umbral1a*dermax).
            if tr((apantza > 0) | (abs(apantza) < umbral1a * dermax)) || isempty(pantza)
                za = [];
            end
            % A second wave before it: zaa, the zero crossing before pantza, with a positive slope pantzaa
            % above umbral2a*dermax.
            if ~isempty(za)
                zaa = pantza - zc(flipud(seg(max(1, pantza - R_(QRS_wtol_zaa)), pantza - 1, 1)));
                if ~isempty(zaa)
                    paux = mm(flipud(seg(max(1, zaa - R_(QRS_wtol_pantzaa)), zaa, 2)), 0, +1);
                    if ~isempty(paux), pantzaa = zaa - paux(1) + 1; else, pantzaa = []; end
                    apantzaa = w2(pantzaa);
                    if tr((apantzaa < 0) | (abs(apantzaa) < umbral2a * dermax)) || isempty(pantzaa)
                        zaa = [];
                    end
                end
            end
        end
        % Wave after the R wave, the mirror of the search before it: zp, the W1 zero crossing after pp,
        % with ppostzp, the positive W2 maximum after it (the upslope of an S wave), checked against
        % umbral2p (split slope) and umbral1p (significance); then a second wave zpp after ppostzp.
        zp = pp + zc(seg(pp + 1, min(N, pp + R_(QRS_wtol_zp)), 1));
        if ~isempty(zp)
            paux = mm(seg(zp, min(N, zp + R_(QRS_wtol_ppostzp)), 2), 0, +1);
            if ~isempty(paux), ppostzp = zp + paux(1) - 1; else, ppostzp = []; end
            appostzp = w2(ppostzp);
            paux = mm(seg(ppostzp + 1, min(N, ppostzp + R_(QRS_wtol_ppostzp_crack)), 2), ...
                umbral2p * dermax, sign(w2(ppostzp)));
            if ~isempty(paux)
                paux = ppostzp + paux(end);
                ppostzp = paux;
                appostzp = sign(w2(paux)) * max(abs(appostzp), abs(w2(paux)));
            end
            if tr((appostzp < 0) | (abs(appostzp) < umbral1p * dermax)) || isempty(ppostzp)
                zp = [];
            end
            if ~isempty(zp)
                zpp = ppostzp + zc(seg(ppostzp + 1, min(N, ppostzp + R_(QRS_wtol_zpp)), 1));
                if ~isempty(zpp)
                    paux = mm(seg(zpp, min(N, zpp + R_(QRS_wtol_ppostzpp)), 2), 0, -1);
                    if ~isempty(paux), ppostzpp = zpp + paux(1) - 1; else, ppostzpp = []; end
                    appostzpp = w2(ppostzpp);
                    if tr((appostzpp > 0) | (abs(appostzpp) < umbral2p * dermax)) || isempty(ppostzpp)
                        zpp = [];
                    end
                end
            end
        end
        % A single wave farther than farza (farzp) from the R peak, or a second wave farther than farzaa
        % (farzpp) from the first, is dropped.
        if tr(isempty(zaa) & ((qrs - za) > R_(farza))), za = []; end
        if tr(~isempty(zaa) & ((za - zaa) > R_(farzaa))), zaa = []; end
        if tr(isempty(zpp) & ((zp - qrs) > R_(farzp))), zp = []; end
        if tr(~isempty(zpp) & ((zpp - zp) > R_(farzpp))), zpp = []; end
        % Labels from the waves found. No wave before: R S R'. Only waves before: R S R' (two) or Q R (one).
        % Both sides: of zaa and zpp only the one with the larger slope is kept, then Q R S or R S R' by the
        % slopes; when a zero crossing falls on the R peak itself, Q R or R S by the sign of the slope.
        if isempty(za)
            R = qrs; S = zp; Rprima = zpp;
        elseif isempty(zp)
            if ~isempty(zaa)
                R = zaa; S = za; Rprima = qrs;
            else
                Q = za; R = qrs;
            end
        else
            if ~isempty(zpp) && ~isempty(zaa)
                if abs(apantzaa) > abs(appostzpp)
                    zpp = [];
                else
                    zaa = [];
                end
            end
            if ~isempty(zpp) && isempty(zaa)
                if abs(appostzpp) > abs(apantza)
                    R = qrs; S = zp; Rprima = zpp;
                else
                    Q = za; R = qrs; S = zp;
                end
            elseif ~isempty(zaa) && isempty(zpp)
                if abs(apantzaa) > abs(appostzp)
                    R = zaa; S = za; Rprima = qrs;
                else
                    Q = za; R = qrs; S = zp;
                end
            elseif za ~= qrs && zp ~= qrs
                Q = za; R = qrs; S = zp;
            else
                if za == qrs
                    if tr(apantza < 0)
                        Q = za; R = zp;
                    else
                        R = za; S = zp;
                    end
                else
                    if tr(appostzp < 0)
                        R = qrs; S = zp;
                    else
                        Q = qrs; R = zp;
                    end
                end
            end
        end
    else % negative QRS: Qrs, qrS, QS
        % The mirror of the positive branch: the waves around a negative main wave have the opposite slopes
        % (a positive maximum before za, a negative one after zp).
        za = pa - zc(flipud(seg(max(1, pa - R_(QRS_wtol_za)), pa - 1, 1)));
        if ~isempty(za)
            paux = mm(flipud(seg(max(1, za - R_(QRS_wtol_pantza)), za, 2)), 0, +1);
            if ~isempty(paux), pantza = za - paux(1) + 1; else, pantza = []; end
            apantza = w2(pantza);
            paux = mm(flipud(seg(max(1, pantza - R_(QRS_wtol_pantza_crack)), pantza - 1, 2)), ...
                umbral2a * dermax, sign(w2(pantza)));
            if ~isempty(paux)
                paux = pantza - paux(end);
                pantza = paux;
                apantza = sign(w2(paux)) * max(abs(apantza), abs(w2(paux)));
            end
            if tr((apantza < 0) | (abs(apantza) < umbral1a * dermax)) || isempty(pantza)
                za = [];
            end
            if ~isempty(za)
                zaa = pantza - zc(flipud(seg(max(1, pantza - R_(QRS_wtol_zaa)), pantza - 1, 1)));
                if ~isempty(zaa)
                    paux = mm(flipud(seg(max(1, zaa - R_(QRS_wtol_pantzaa)), zaa, 2)), 0, -1);
                    if ~isempty(paux), pantzaa = zaa - paux(1) + 1; else, pantzaa = []; end
                    apantzaa = w2(pantzaa);
                    if tr((apantzaa > 0) | (abs(apantzaa) < umbral2a * dermax)) || isempty(pantzaa)
                        zaa = [];
                    end
                end
            end
        end
        % Zero crossing after pp at scale zc_neg (1 with fix_negative_qrs_zc_scale, else 2 as the original).
        ind = zc(seg(pp + 1, min(N, pp + R_(QRS_wtol_zp)), zc_neg));
        if ~isempty(pp) && ~isempty(ind)
            zp = pp + ind;
        end
        if ~isempty(zp)
            paux = mm(seg(zp, min(N, zp + R_(QRS_wtol_ppostzp)), 2), 0, -1);
            if ~isempty(paux), ppostzp = zp + paux(1) - 1; else, ppostzp = []; end
            appostzp = w2(ppostzp);
            paux = mm(seg(ppostzp + 1, min(N, ppostzp + R_(QRS_wtol_ppostzp_crack)), 2), ...
                umbral2p * dermax, sign(w2(ppostzp)));
            if ~isempty(paux)
                paux = ppostzp + paux(end);
                ppostzp = paux;
                appostzp = sign(w2(paux)) * max(abs(appostzp), abs(w2(paux)));
            end
            if tr((appostzp > 0) | (abs(appostzp) < umbral1p * dermax)) || isempty(ppostzp)
                zp = [];
            end
            if ~isempty(zp)
                zpp = ppostzp + zc(seg(ppostzp + 1, min(N, ppostzp + R_(QRS_wtol_zpp)), zc_neg));
                if ~isempty(zpp)
                    paux = mm(seg(zpp, min(N, zpp + R_(QRS_wtol_ppostzpp)), 2), 0, +1);
                    if ~isempty(paux), ppostzpp = zpp + paux(1) - 1; else, ppostzpp = []; end
                    appostzpp = w2(ppostzpp);
                    if tr((appostzpp < 0) | (abs(appostzpp) < umbral2p * dermax)) || isempty(ppostzpp)
                        zpp = [];
                    end
                end
            end
        end
        % Distance limits as in the positive branch; the original compares here with unrounded samples.
        if tr(isempty(zaa) & ((qrs - za) > farza * f)), za = []; end
        if tr(~isempty(zaa) & ((za - zaa) > farzaa * f)), zaa = []; end
        if tr(isempty(zpp) & ((zp - qrs) > farzp * f)), zp = []; end
        if tr(~isempty(zpp) & ((zpp - zp) > farzpp * f)), zpp = []; end
        % Labels: no wave before: Q R S (S alone when nothing after either); only waves before: Q R S; both
        % sides: as in the positive branch, Q R S or R S R' by the slopes.
        if isempty(za)
            Q = qrs; R = zp; S = zpp;
            if isempty(zp) && isempty(zpp)
                Q = []; S = qrs;
            end
        elseif isempty(zp)
            Q = zaa; R = za; S = qrs;
        else
            if ~isempty(zpp) && ~isempty(zaa)
                if abs(apantzaa) > abs(appostzpp)
                    zpp = [];
                else
                    zaa = [];
                end
            end
            if ~isempty(zpp)
                if abs(appostzpp) > abs(apantza)
                    Q = qrs; R = zp; S = zpp;
                else
                    R = za; S = qrs; Rprima = zp;
                end
            elseif ~isempty(zaa)
                if abs(apantzaa) > abs(appostzp)
                    Q = zaa; R = za; S = qrs;
                else
                    R = za; S = qrs; Rprima = zp;
                end
            else
                R = za; S = qrs; Rprima = zp;
            end
        end
    end

    % Threshold factors by the first and last wave: Kq for a Q, Kron for an R or S first wave; Ks for an
    % S, Kroff for an R or R' last wave.
    Konset = Kq; Koffset = Ks;
    if ~isempty(Q)
        firstwave = Q;
    elseif ~isempty(R)
        firstwave = R; Konset = Kron;
    else
        firstwave = S; Konset = Kron;
    end
    if ~isempty(Rprima)
        lastwave = Rprima; Koffset = Kroff;
    elseif ~isempty(S)
        lastwave = S;
    else
        lastwave = R; Koffset = Kroff;
    end

    % The outer WT maximum of the first (last) wave, from which the onset (end) is searched. strict: a wave
    % with no maximum is the original's "Imposible Condition" error; otherwise the current maximum is kept.
    piconset = pic_on(firstwave, true, [], qrs, za, zaa, pa, pantza, pantzaa);
    picoffset = pic_off(lastwave, true, [], qrs, zp, zpp, pp, ppostzp, ppostzpp);
    % Onset within QRSon_window before the maximum, end within QRSoff_window after it.
    on = @(pic, K) wavedet_searchon(pic, seg(max(1, pic - R_(QRSon_window)), pic, 2), K);
    off = @(pic, K) wavedet_searchoff(pic, seg(pic, min(N, pic + R_(QRSoff_window)), 2), K);

    % Time limits: a first wave whose onset lies too far before the R peak (firstwaverestriction) or before
    % the wave itself (Qwaverestriction, Rwaverestriction) is dropped and the onset searched again from the
    % next wave; likewise for a last wave too far from the QRS end, or a QRS end too far after the R peak
    % (Rprimarestriction*, Srestriction*).
    qrson = on(piconset, Konset);
    if tr((firstwave == Q) & (Q ~= qrs))
        if (qrs - qrson) >= firstwaverestriction * f || (Q - qrson) >= Qwaverestriction * f
            firstwave = R;
            piconset = pic_on(firstwave, false, piconset, qrs, za, zaa, pa, pantza, pantzaa);
            qrson = on(piconset, Kron);
            Q = [];
        end
    end
    if tr((firstwave == R) & (lastwave ~= R) & (qrs ~= R))
        if (qrs - qrson) > firstwaverestriction * f || (R - qrson) >= Rwaverestriction * f
            % The R wave dropped: the S becomes the first wave, or with an R' the waves shift (R' -> R, S -> Q).
            if isempty(Rprima)
                firstwave = S;
                R = [];
                k_new = Kron;
            else
                R = Rprima; Q = S; S = []; Rprima = [];
                firstwave = Q;
                k_new = Kq;
            end
            piconset = pic_on(firstwave, false, piconset, qrs, za, zaa, pa, pantza, pantzaa);
            % qrswavef.m:716 uses Ks (an offset constant) here (fix_onset_k_after_r_restriction)
            if p.fix_onset_k_after_r_restriction
                qrson = on(piconset, k_new);
            else
                qrson = on(piconset, Ks);
            end
        end
    end
    qrsoff = off(picoffset, Koffset);
    if tr((lastwave == Rprima) & (Rprima ~= qrs))
        if (qrsoff - qrs) > Rprimarestriction1 * f || (qrsoff - Rprima) > Rprimarestriction2 * f
            lastwave = S;
            picoffset = pic_off(lastwave, false, picoffset, qrs, zp, zpp, pp, ppostzp, ppostzpp);
            % qrswavef.m:738 keeps Koffset = Kroff of R' for the S wave (fix_offset_k_after_rprima_restriction)
            if p.fix_offset_k_after_rprima_restriction
                qrsoff = off(picoffset, Ks);
            else
                qrsoff = off(picoffset, Koffset);
            end
            Rprima = [];
        end
    end
    if tr((lastwave == S) & (firstwave ~= S) & (S ~= qrs))
        if (qrsoff - qrs) > Srestriction1 * f || (qrsoff - S) > Srestriction2 * f
            lastwave = R; %#ok<NASGU>
            picoffset = pic_off(R, false, picoffset, qrs, zp, zpp, pp, ppostzp, ppostzpp);
            qrsoff = off(picoffset, Kroff);
            S = [];
        end
    end
    % piconset is NaN when the first wave had no WT maximum (read by the excerpt loop, wavedet_3D.m:1587).
    out.piconset(ib) = nan_if_empty(piconset);
    out.QRSon(ib) = nan_if_empty(qrson);
    out.Q(ib) = nan_if_empty(Q);
    out.R(ib) = nan_if_empty(R);
    out.S(ib) = nan_if_empty(S);
    out.Rprima(ib) = nan_if_empty(Rprima);
    out.QRSoff(ib) = nan_if_empty(qrsoff);
end
end

function v = nan_if_empty(x)
% A point the original leaves empty ([]) is NaN in the per-beat output rows.
if isempty(x)
    v = NaN;
else
    v = x;
end
end

function pic = pic_on(fw, strict, current, qrs, za, zaa, pa, pantza, pantzaa)
% The WT maximum of the first wave (qrswavef.m): pa for the R peak itself, pantza for za, pantzaa for zaa.
if wavedet_tr(fw == qrs)
    pic = pa;
elseif wavedet_tr(fw == za)
    pic = pantza;
elseif wavedet_tr(fw == zaa)
    pic = pantzaa;
elseif strict
    error('wavedet:matlab', 'Imposible Condition');
else
    pic = current;
end
end

function pic = pic_off(lw, strict, current, qrs, zp, zpp, pp, ppostzp, ppostzpp)
% The WT maximum of the last wave (qrswavef.m): pp for the R peak itself, ppostzp for zp, ppostzpp for zpp.
if wavedet_tr(lw == qrs)
    pic = pp;
elseif wavedet_tr(lw == zp)
    pic = ppostzp;
elseif wavedet_tr(lw == zpp)
    pic = ppostzpp;
elseif strict
    error('wavedet:matlab', 'Imposible Condition');
else
    pic = current;
end
end
