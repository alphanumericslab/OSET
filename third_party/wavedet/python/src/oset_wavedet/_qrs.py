"""
_qrs - QRS delineation of wavedet (private): port of qrswavef.m (ecg-kit common/wavedet).

Sample numbers are 1-based and local to the WT excerpt `w` (rows = samples, columns = scales
1..5), as in the original. Fixes of the original are switched by params (see DEFAULTS in
ecg_delineate_wavedet.py); with every fix off the port reproduces qrswavef.m.

Method (Martinez et al. 2004, secs. II-D.1 and II-D.2): around each R peak, the WT at scale 2^2 has a pair of modulus
maxima of opposite sign, the steepest slopes before and after the main wave. Further significant maxima beyond
them (thresholds relative to the largest |WT| near the R peak) reveal the neighbouring waves, whose peaks are
the zero crossings of the WT at scale 2^1 between consecutive maxima. The waves are labelled Q, R, S, R' from
the polarity of the main wave and the waves found. The QRS onset (end) is searched before the outer maximum of
the first wave (after that of the last wave) with the threshold factor of that wave. Time limits from the onset
to the first wave and from the last wave to the end then reject waves too far from the main one.

Names follow the original: pa/pp the maxima before/after the R peak, za/zaa the first/second zero crossing
before the main wave, zp/zpp after it, pantza/pantzaa the maxima before za/zaa, ppostzp/ppostzpp after zp/zpp
(the a-prefixed names are their WT values), dermax the largest |WT| at scale 2^2 within QRS_window of the R peak.

Third-party code: derived from ecg-kit (https://github.com/marianux/ecg-kit).

Revision History:
    2002-2012: MATLAB (wavedet, ecg-kit)
    2026: Python port (ecg-diagnosis project); migrated to OSET with method help and in-code comments

Authors:
    Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna (wavedet)
    Mariano Llamedo Soria, Andres Demski (ecg-kit)
    Reza Sameni, 2026: Python port and migration to OSET

References:
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation
    on standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
    Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular signal processing. J Open
    Res Softw 2016;4:e8. doi:10.5334/jors.86

Licence:
    GPL-2.0 (the licence of ecg-kit; full text in the LICENSE file of the oset-wavedet package,
    third_party/wavedet/LICENSE).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import math

import numpy as np

from ._mat import (
    E,
    MatlabError,
    add,
    col,
    eq,
    first,
    ge,
    gt,
    last,
    lt,
    m_and,
    m_or,
    mabs,
    mmax,
    mmin,
    modmax,
    mround,
    ne,
    picant,
    picpost,
    sc_or,
    searchoff,
    searchon,
    seg,
    sign,
    sub,
    truth,
    zerocros,
)


def qrswavef(w, time, fs, p):
    """Delineate the QRS of each beat (qrswavef.m).

    w: the WT excerpt (rows = samples, columns = scales 1..5); time: 1-based local R samples; fs: Hz; p: the
    params. Returns a dict of lists, one value per beat (1-based local samples, NaN where not found): QRSon, Q,
    R, S, Rprima, QRSoff, and piconset, the WT maximum the onset was searched from. Raises MatlabError where
    the original raises (an index outside the excerpt, an impossible labelling).
    """
    N = w.shape[0]
    f = fs
    # Seconds to samples with MATLAB rounding.
    R_ = lambda s: mround(s * f)
    # Windows and thresholds; several windows of the original share one value (the aliases below).
    QRS_window = p["QRS_window"]
    QRSon_window, QRSoff_window = p["QRSon_window"], p["QRSoff_window"]
    QRS_wtol_paa, QRS_wtol_za = p["QRS_wtol_paa"], p["QRS_wtol_za"]
    QRS_wtol_pantza = p["QRS_wtol_pantza"]
    QRS_wtol_pantza_crack = QRS_wtol_zaa = QRS_wtol_pantzaa = QRS_wtol_pantza
    QRS_wtol_ppp, QRS_wtol_zp = p["QRS_wtol_ppp"], p["QRS_wtol_zp"]
    QRS_wtol_ppostzp = p["QRS_wtol_ppostzp"]
    QRS_wtol_ppostzp_crack = p["QRS_window"]
    QRS_wtol_zpp, QRS_wtol_ppostzpp = QRS_wtol_zp, QRS_wtol_ppostzp
    farza, farzaa, farzp, farzpp = p["farza"], p["farzaa"], p["farzp"], p["farzpp"]
    firstwaverestriction = p["firstwaverestriction"]
    Qwaverestriction, Rwaverestriction = p["Qwaverestriction"], p["Rwaverestriction"]
    Rprimarestriction1 = p["Rprimarestriction1"]
    # qrswavef.m:198 reads Rprimarestriction1 for Rprimarestriction2 (fix_rprima_restriction2)
    Rprimarestriction2 = p["Rprimarestriction2"] if p["fix_rprima_restriction2"] else p["Rprimarestriction1"]
    Srestriction1, Srestriction2 = p["Srestriction1"], p["Srestriction2"]
    umbral, umbral1p, umbral1a = p["umbral"], p["umbral1p"], p["umbral1a"]
    umbral2a, umbral2p = p["umbral2a"], p["umbral2p"]
    Kron, Kroff, Kq, Ks = p["Kron"], p["Kroff"], p["Kq"], p["Ks"]
    # qrswavef.m:517,542: zero crossings after pp at scale 2 in the negative branch (fix_negative_qrs_zc_scale)
    zc_neg = 1 if p["fix_negative_qrs_zc_scale"] else 2

    out = {k: [] for k in ("QRSon", "Q", "R", "S", "Rprima", "QRSoff", "piconset")}
    # variables that MATLAB keeps from one beat to the next (not reset at qrswavef.m:231)
    pantza = apantza = pantzaa = apantzaa = E
    ppostzp = appostzp = ppostzpp = appostzpp = E

    def w2(i):
        return col(w, i, 2)

    for qrs in time:
        qrs = int(qrs)
        R = Q = S = Rprima = za = zaa = zp = zpp = E
        # Every QRS threshold is relative to dermax, the largest |W2| within QRS_window of the R peak.
        dermax = float(np.max(np.abs(seg(w, max(qrs - R_(QRS_window), 1), min(N, qrs + R_(QRS_window)), 2))))
        if p["fix_flat_beat"] and not dermax > 0:
            # no slope at all around the R peak (flat or disconnected lead): the relative thresholds
            # umbral*dermax ... are 0 and the original returns QRSon = qrs-2, QRSoff = qrs+2 (fix_flat_beat)
            for k in out:
                out[k].append(float("nan"))
            continue
        # Main pair of maxima: the W2 peak nearest before the R peak (pa) and nearest after it (pp).
        pa = picant(seg(w, max(qrs - R_(QRS_window), 1), qrs, 2), qrs)
        pp = picpost(seg(w, qrs, min(N, qrs + R_(QRS_window)), 2), qrs)
        apa = w2(pa)
        app = w2(pp)
        # The two slopes of a wave have opposite signs. If pa and pp do not, the nearest opposite-sign maximum
        # after pp (pp2) or before pa (pa2) replaces one of them: the one present, or the larger in modulus.
        if truth(eq(sign(apa), sign(app))):
            paux = modmax(seg(w, add(pp, 1), mmin(add(pp, R_(QRS_window)), N), 2), 0, -sign(app))
            pp2 = add(pp, first(paux)) if paux.size else E
            paux = modmax(seg(w, mmax(1, sub(pa, R_(QRS_wtol_paa))), sub(pa, 1), 2)[::-1], 0, -sign(apa))
            if paux.size:
                # qrswavef.m:251 pa2 = pp - paux(1); the window ends at pa-1 (fix_pa2_reference)
                pa2 = (pa if p["fix_pa2_reference"] else pp) - first(paux)
            else:
                pa2 = E
            if pp2 is None:
                if pa2 is not None:
                    pa = pa2
                    apa = w2(pa2)
            else:
                if pa2 is None:
                    pp = pp2
                    app = w2(pp2)
                else:
                    if abs(w2(pp2)) > abs(w2(pa2)):
                        pp = pp2
                        app = w2(pp2)
                    else:
                        pa = pa2
                        apa = w2(pa2)
        # Farther maxima of the same sign above umbral*dermax (a notched slope) move pa back and pp forward to
        # the farthest one.
        thr = umbral * dermax
        paa = modmax(seg(w, mmax(1, sub(pa, R_(QRS_wtol_paa))), sub(pa, 1), 2)[::-1], thr, sign(w2(pa)))
        # same-sign slope beyond pp: a notched (cracked) R wave (qrswavef.m:283); the fix() of the original acts on
        # a whole number here, so it is a no-op
        ppp = modmax(seg(w, add(pp, 1), _fix(mmin(add(pp, R_(QRS_wtol_ppp)), N)), 2), thr, sign(w2(pp)))
        if paa.size:
            paa = pa - last(paa)
            pa = paa
            apa = mmax(w2(paa), apa)
        if ppp.size:
            ppp = pp + last(ppp)
            pp = ppp
            app = mmax(app, w2(ppp))

        if truth(m_and(gt(apa, 0), lt(app, 0))):  # positive QRS: qRs, Rsr, rsR
            # Wave before the R wave: za, the W1 zero crossing before pa, with pantza, the negative W2 maximum
            # before it (the downslope of a Q wave).
            za = sub(pa, zerocros(seg(w, mmax(1, sub(pa, R_(QRS_wtol_za))), sub(pa, 1), 1)[::-1]))
            if za is not None:
                paux = modmax(seg(w, max(1, za - R_(QRS_wtol_pantza)), za, 2)[::-1], 0, -1)
                pantza = za - first(paux) + 1 if paux.size else E  # reversed w(..:za): index k is za - k + 1
                apantza = w2(pantza)
                # A farther same-sign maximum above umbral2a*dermax (a split slope) moves pantza back; its value
                # keeps the larger modulus.
                paux = modmax(seg(w, mmax(1, sub(pantza, R_(QRS_wtol_pantza_crack))), sub(pantza, 1), 2)[::-1],
                              umbral2a * dermax, sign(w2(pantza)))
                if paux.size:
                    paux = pantza - last(paux)
                    pantza = paux
                    apantza = sign(w2(paux)) * max(abs(apantza), abs(w2(paux)))
                # No wave there when that slope has the wrong sign or is not significant (below umbral1a*dermax).
                if truth(m_or(gt(apantza, 0), lt(mabs(apantza), umbral1a * dermax))) or pantza is None:
                    za = E
                # A second wave before it: zaa, the zero crossing before pantza, with a positive slope pantzaa
                # above umbral2a*dermax.
                if za is not None:
                    zaa = sub(pantza, zerocros(seg(w, max(1, pantza - R_(QRS_wtol_zaa)), pantza - 1, 1)[::-1]))
                    if zaa is not None:
                        paux = modmax(seg(w, max(1, zaa - R_(QRS_wtol_pantzaa)), zaa, 2)[::-1], 0, +1)
                        pantzaa = zaa - first(paux) + 1 if paux.size else E
                        apantzaa = w2(pantzaa)
                        if truth(m_or(lt(apantzaa, 0), lt(mabs(apantzaa), umbral2a * dermax))) or pantzaa is None:
                            zaa = E
            # Wave after the R wave, the mirror of the search before it: zp, the W1 zero crossing after pp,
            # with ppostzp, the positive W2 maximum after it (the upslope of an S wave), checked against
            # umbral2p (split slope) and umbral1p (significance); then a second wave zpp after ppostzp.
            zp = add(pp, zerocros(seg(w, add(pp, 1), mmin(N, add(pp, R_(QRS_wtol_zp))), 1)))
            if zp is not None:
                paux = modmax(seg(w, zp, min(N, zp + R_(QRS_wtol_ppostzp)), 2), 0, +1)
                ppostzp = zp + first(paux) - 1 if paux.size else E  # w(zp:..) starts at zp
                appostzp = w2(ppostzp)
                paux = modmax(seg(w, add(ppostzp, 1), mmin(N, add(ppostzp, R_(QRS_wtol_ppostzp_crack))), 2),
                              umbral2p * dermax, sign(w2(ppostzp)))
                if paux.size:
                    paux = ppostzp + last(paux)
                    ppostzp = paux
                    appostzp = sign(w2(paux)) * max(abs(appostzp), abs(w2(paux)))
                if truth(m_or(lt(appostzp, 0), lt(mabs(appostzp), umbral1p * dermax))) or ppostzp is None:
                    zp = E
                if zp is not None:
                    zpp = add(ppostzp, zerocros(seg(w, ppostzp + 1, min(N, ppostzp + R_(QRS_wtol_zpp)), 1)))
                    if zpp is not None:
                        paux = modmax(seg(w, zpp, min(N, zpp + R_(QRS_wtol_ppostzpp)), 2), 0, -1)
                        ppostzpp = zpp + first(paux) - 1 if paux.size else E
                        appostzpp = w2(ppostzpp)
                        if truth(m_or(gt(appostzpp, 0), lt(mabs(appostzpp), umbral2p * dermax))) or ppostzpp is None:
                            zpp = E
            # A single wave farther than farza (farzp) from the R peak, or a second wave farther than farzaa
            # (farzpp) from the first, is dropped.
            if truth(m_and(zaa is None, gt(sub(qrs, za), R_(farza)))):
                za = E
            if truth(m_and(zaa is not None, gt(sub(za, zaa), R_(farzaa)))):
                zaa = E
            if truth(m_and(zpp is None, gt(sub(zp, qrs), R_(farzp)))):
                zp = E
            if truth(m_and(zpp is not None, gt(sub(zpp, zp), R_(farzpp)))):
                zpp = E
            # Labels from the waves found. No wave before: R S R'. Only waves before: R S R' (two) or Q R (one).
            # Both sides: of zaa and zpp only the one with the larger slope is kept, then Q R S or R S R' by the
            # slopes; when a zero crossing falls on the R peak itself, Q R or R S by the sign of the slope.
            if za is None:
                R, S, Rprima = qrs, zp, zpp
            elif zp is None:
                if zaa is not None:
                    R, S, Rprima = zaa, za, qrs
                else:
                    Q, R = za, qrs
            else:
                if zpp is not None and zaa is not None:
                    if abs(apantzaa) > abs(appostzpp):
                        zpp = E
                    else:
                        zaa = E
                if zpp is not None and zaa is None:
                    if abs(appostzpp) > abs(apantza):
                        R, S, Rprima = qrs, zp, zpp
                    else:
                        Q, R, S = za, qrs, zp
                elif zaa is not None and zpp is None:
                    if abs(apantzaa) > abs(appostzp):
                        R, S, Rprima = zaa, za, qrs
                    else:
                        Q, R, S = za, qrs, zp
                elif za != qrs and zp != qrs:
                    Q, R, S = za, qrs, zp
                else:
                    if za == qrs:
                        if truth(lt(apantza, 0)):
                            Q, R = za, zp
                        else:
                            R, S = za, zp
                    else:
                        if truth(lt(appostzp, 0)):
                            R, S = qrs, zp
                        else:
                            Q, R = qrs, zp
        else:  # negative QRS: Qrs, qrS, QS
            # The mirror of the positive branch: the waves around a negative main wave have the opposite slopes
            # (a positive maximum before za, a negative one after zp).
            za = sub(pa, zerocros(seg(w, mmax(1, sub(pa, R_(QRS_wtol_za))), sub(pa, 1), 1)[::-1]))
            if za is not None:
                paux = modmax(seg(w, max(1, za - R_(QRS_wtol_pantza)), za, 2)[::-1], 0, +1)
                pantza = za - first(paux) + 1 if paux.size else E
                apantza = w2(pantza)
                paux = modmax(seg(w, mmax(1, sub(pantza, R_(QRS_wtol_pantza_crack))), sub(pantza, 1), 2)[::-1],
                              umbral2a * dermax, sign(w2(pantza)))
                if paux.size:
                    paux = pantza - last(paux)
                    pantza = paux
                    apantza = sign(w2(paux)) * max(abs(apantza), abs(w2(paux)))
                if truth(m_or(lt(apantza, 0), lt(mabs(apantza), umbral1a * dermax))) or pantza is None:
                    za = E
                if za is not None:
                    zaa = sub(pantza, zerocros(seg(w, max(1, pantza - R_(QRS_wtol_zaa)), pantza - 1, 1)[::-1]))
                    if zaa is not None:
                        paux = modmax(seg(w, max(1, zaa - R_(QRS_wtol_pantzaa)), zaa, 2)[::-1], 0, -1)
                        pantzaa = zaa - first(paux) + 1 if paux.size else E
                        apantzaa = w2(pantzaa)
                        if truth(m_or(gt(apantzaa, 0), lt(mabs(apantzaa), umbral2a * dermax))) or pantzaa is None:
                            zaa = E
            # Zero crossing after pp at scale zc_neg (1 with fix_negative_qrs_zc_scale, else 2 as the original).
            ind = zerocros(seg(w, add(pp, 1), mmin(N, add(pp, R_(QRS_wtol_zp))), zc_neg))
            if pp is not None and ind is not None:
                zp = pp + ind
            if zp is not None:
                paux = modmax(seg(w, zp, min(N, zp + R_(QRS_wtol_ppostzp)), 2), 0, -1)
                ppostzp = zp + first(paux) - 1 if paux.size else E
                appostzp = w2(ppostzp)
                paux = modmax(seg(w, add(ppostzp, 1), mmin(N, add(ppostzp, R_(QRS_wtol_ppostzp_crack))), 2),
                              umbral2p * dermax, sign(w2(ppostzp)))
                if paux.size:
                    paux = ppostzp + last(paux)
                    ppostzp = paux
                    appostzp = sign(w2(paux)) * max(abs(appostzp), abs(w2(paux)))
                if truth(m_or(gt(appostzp, 0), lt(mabs(appostzp), umbral1p * dermax))) or ppostzp is None:
                    zp = E
                if zp is not None:
                    zpp = add(ppostzp, zerocros(seg(w, ppostzp + 1, min(N, ppostzp + R_(QRS_wtol_zpp)), zc_neg)))
                    if zpp is not None:
                        paux = modmax(seg(w, zpp, min(N, zpp + R_(QRS_wtol_ppostzpp)), 2), 0, +1)
                        ppostzpp = zpp + first(paux) - 1 if paux.size else E
                        appostzpp = w2(ppostzpp)
                        if truth(m_or(lt(appostzpp, 0), lt(mabs(appostzpp), umbral2p * dermax))) or ppostzpp is None:
                            zpp = E
            # Distance limits as in the positive branch; the original compares here with unrounded samples.
            if truth(m_and(zaa is None, gt(sub(qrs, za), farza * f))):
                za = E
            if truth(m_and(zaa is not None, gt(sub(za, zaa), farzaa * f))):
                zaa = E
            if truth(m_and(zpp is None, gt(sub(zp, qrs), farzp * f))):
                zp = E
            if truth(m_and(zpp is not None, gt(sub(zpp, zp), farzpp * f))):
                zpp = E
            # Labels: no wave before: Q R S (S alone when nothing after either); only waves before: Q R S; both
            # sides: as in the positive branch, Q R S or R S R' by the slopes.
            if za is None:
                Q, R, S = qrs, zp, zpp
                if zp is None and zpp is None:
                    Q, S = E, qrs
            elif zp is None:
                Q, R, S = zaa, za, qrs
            else:
                if zpp is not None and zaa is not None:
                    if abs(apantzaa) > abs(appostzpp):
                        zpp = E
                    else:
                        zaa = E
                if zpp is not None:
                    if abs(appostzpp) > abs(apantza):
                        Q, R, S = qrs, zp, zpp
                    else:
                        R, S, Rprima = za, qrs, zp
                elif zaa is not None:
                    if abs(apantzaa) > abs(appostzp):
                        Q, R, S = zaa, za, qrs
                    else:
                        R, S, Rprima = za, qrs, zp
                else:
                    R, S, Rprima = za, qrs, zp

        # Threshold factors by the first and last wave: Kq for a Q, Kron for an R or S first wave; Ks for an
        # S, Kroff for an R or R' last wave.
        Konset, Koffset = Kq, Ks
        if Q is not None:
            firstwave = Q
        elif R is not None:
            firstwave, Konset = R, Kron
        else:
            firstwave, Konset = S, Kron
        if Rprima is not None:
            lastwave, Koffset = Rprima, Kroff
        elif S is not None:
            lastwave = S
        else:
            lastwave, Koffset = R, Kroff

        # The outer WT maximum of the first (last) wave, from which the onset (end) is searched. strict: a wave
        # with no maximum is the original's "Imposible Condition" error; otherwise the current maximum is kept.
        def pic_on(fw, strict):
            if truth(eq(fw, qrs)):
                return pa
            if truth(eq(fw, za)):
                return pantza
            if truth(eq(fw, zaa)):
                return pantzaa
            if strict:
                raise MatlabError("Imposible Condition")
            return piconset

        def pic_off(lw, strict):
            if truth(eq(lw, qrs)):
                return pp
            if truth(eq(lw, zp)):
                return ppostzp
            if truth(eq(lw, zpp)):
                return ppostzpp
            if strict:
                raise MatlabError("Imposible Condition")
            return picoffset

        piconset = E
        picoffset = E
        piconset = pic_on(firstwave, True)
        picoffset = pic_off(lastwave, True)

        # Onset within QRSon_window before the maximum, end within QRSoff_window after it.
        def on(pic, K):
            return searchon(pic, seg(w, mmax(1, sub(pic, R_(QRSon_window))), pic, 2), K)

        def off(pic, K):
            return searchoff(pic, seg(w, pic, mmin(N, add(pic, R_(QRSoff_window))), 2), K)

        # Time limits: a first wave whose onset lies too far before the R peak (firstwaverestriction) or before
        # the wave itself (Qwaverestriction, Rwaverestriction) is dropped and the onset searched again from the
        # next wave; likewise for a last wave too far from the QRS end, or a QRS end too far after the R peak
        # (Rprimarestriction*, Srestriction*).
        qrson = on(piconset, Konset)
        if truth(m_and(eq(firstwave, Q), ne(Q, qrs))):
            if sc_or(ge(sub(qrs, qrson), firstwaverestriction * f),
                     lambda: ge(sub(Q, qrson), Qwaverestriction * f)):
                firstwave = R
                piconset = pic_on(firstwave, False)
                qrson = on(piconset, Kron)
                Q = E
        if truth(m_and(eq(firstwave, R), ne(lastwave, R), ne(qrs, R))):
            if sc_or(gt(sub(qrs, qrson), firstwaverestriction * f),
                     lambda: ge(sub(R, qrson), Rwaverestriction * f)):
                # The R wave dropped: the S becomes the first wave, or with an R' the waves shift (R' -> R, S -> Q).
                if Rprima is None:
                    firstwave = S
                    R = E
                    k_new = Kron
                else:
                    R, Q, S, Rprima = Rprima, S, E, E
                    firstwave = Q
                    k_new = Kq
                piconset = pic_on(firstwave, False)
                # qrswavef.m:716 uses Ks (an offset constant) here (fix_onset_k_after_r_restriction)
                qrson = on(piconset, k_new if p["fix_onset_k_after_r_restriction"] else Ks)
        qrsoff = off(picoffset, Koffset)
        if truth(m_and(eq(lastwave, Rprima), ne(Rprima, qrs))):
            if sc_or(gt(sub(qrsoff, qrs), Rprimarestriction1 * f),
                     lambda: gt(sub(qrsoff, Rprima), Rprimarestriction2 * f)):
                lastwave = S
                picoffset = pic_off(lastwave, False)
                # qrswavef.m:738 keeps Koffset = Kroff of R' for the S wave (fix_offset_k_after_rprima_restriction)
                qrsoff = off(picoffset, Ks if p["fix_offset_k_after_rprima_restriction"] else Koffset)
                Rprima = E
        if truth(m_and(eq(lastwave, S), ne(firstwave, S), ne(S, qrs))):
            if sc_or(gt(sub(qrsoff, qrs), Srestriction1 * f),
                     lambda: gt(sub(qrsoff, S), Srestriction2 * f)):
                lastwave = R
                picoffset = pic_off(lastwave, False)
                qrsoff = off(picoffset, Kroff)
                S = E
        # piconset is NaN when the first wave had no WT maximum (read by the excerpt loop, wavedet_3D.m:1587).
        out["piconset"].append(float("nan") if piconset is None else float(piconset))
        for k, v in (("QRSon", qrson), ("Q", Q), ("R", R), ("S", S), ("Rprima", Rprima), ("QRSoff", qrsoff)):
            out[k].append(float("nan") if v is None else float(v))
    return out


def _fix(x):
    """MATLAB fix() (toward zero); [] stays []."""
    if x is None:
        return None
    return float(math.trunc(x)) if not math.isnan(x) else x
