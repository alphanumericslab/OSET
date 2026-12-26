"""
_lead - Single-lead wavedet (private): port of the single-lead path of wavedet_3D.m (ecg-kit
common/wavedet) with external QRS marks (qrs_flag = 1): the excerpt loop, the WT, qrswavef,
twavef, pwavef and the consistency rules. Sample numbers are 1-based and global here.

Method (wavedet_3D.m; Martinez et al. 2004): the record is processed in overlapping excerpts (2^16 samples at
250 Hz by default) to bound the memory of the WT; the overlaps cover the filter transient at both ends. In each
excerpt the QRS of every beat is delineated first, then the T wave (its window starts after the QRS end) and the
P wave (its window ends before the QRS onset and starts after the previous beat's T end). The last mark of an
excerpt is carried to the next one, so that a beat in the overlap is not annotated twice. Order rules then set to
NaN the marks that contradict the wave sequence P < QRS < T.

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

License:
    GPL-2.0 (the license of ecg-kit; full text in the LICENSE file of the oset-wavedet package,
    third_party/wavedet/LICENSE).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import math

import numpy as np

from ._filters import QS_MAT_RATES, QSPFILT5_RATES, qs_mat_filters, qs_wt, wavelet_filters, wavt5
from ._mat import MatlabError, mround
from ._pwave import pwavef
from ._qrs import qrswavef
from ._twave import twavef

FIELDS = ("Pon", "P", "Pprima", "Poff", "Pscale", "Ptipo", "QRSon", "Q", "R", "S", "Rprima", "QRSoff",
          "Ton", "T", "Tprima", "Toff", "Ttipo", "Tscale")
NAN = float("nan")
#: count: the scales of the wavelet transform (wavt5.m); scale 5 is the longest filter
N_SCALES = 5
#: s: beats within this of the first valid WT row are skipped (wavedet_3D.m:1455, 0.05 fs)
BEAT_EDGE_GUARD_S = 0.05
#: Hz: the default excerpt is 2^16 samples at this rate (wavedet_3D.m), scaled to fs
EXCERPT_FS_HZ = 250
#: the filter_bank names (wavedet_3D.m's banks and the general design; "auto" chooses among them)
FILTER_BANKS = ("auto", "qspfilt5", "mat", "general")


def filter_path(fs, p):
    """The filter bank used at fs: 'qspfilt5' (wavedet_3D.m:976-992), 'mat' (the cached banks,
    wavedet_3D.m:994-1027) or 'general'.

    p["filter_bank"] 'auto' takes qspfilt5 at its rates, else the cached bank, else the general design (the
    preference order of wavedet_3D.m, with 'general' in place of the online design). A named bank is used as
    given. ValueError for an unknown name, and for 'qspfilt5' or 'mat' at a rate they do not support (no silent
    fallback to the general bank).
    """
    fb = p["filter_bank"]
    if fb not in FILTER_BANKS:
        raise ValueError(f"unknown filter_bank {fb!r} (one of {', '.join(FILTER_BANKS)})")
    # Only an integer rate (to rounding error) has a qspfilt5 or cached bank.
    fs_i = int(np.round(fs))
    exact = abs(fs - fs_i) < 1e-9
    if fb == "auto":
        if exact and fs_i in QSPFILT5_RATES:
            return "qspfilt5"
        if exact and fs_i in QS_MAT_RATES:
            return "mat"
        return "general"
    if fb == "mat" and not (exact and fs_i in QS_MAT_RATES):
        raise ValueError(f"no cached ecg-kit filter bank for fs = {fs:g} Hz")
    if fb == "qspfilt5" and not (exact and fs_i in QSPFILT5_RATES):
        rates = "/".join(str(v) for v in QSPFILT5_RATES)
        raise ValueError(f"filter_bank 'qspfilt5' supports fs = {rates} Hz only, not {fs:g} Hz")
    return fb


def wt_excerpt(sig, fs, path, roundoff=False, qs_delay_fix=False):
    """The WT of an excerpt and the offsets of its first row: (w, l5, d5) (wavedet_3D.m:1221-1243).

    sig: the excerpt; path: the filter bank (filter_path). w has one row per sample from l5 - 1 samples after
    the excerpt's first sample (0 for 'mat') to d5 samples before its end, each scale shifted by its own filter
    delay so that row j of every column is the WT centered at the same sample. l5, d5: length and delay of the
    scale-5 filter (1 and 0 for 'mat', whose WT has the excerpt's length).

    roundoff (fix_wt_roundoff): set to 0 the WT values below the floating-point error bound of the FIR sum,
    L*eps*sum|q|*max|x| per scale, so that a flat (quantized) stretch of the ECG has an exactly zero WT and the
    zero crossings found there do not depend on the rounding of the filter coefficients and of the summation.
    """
    if path == "mat":
        filt = qs_mat_filters(fs)
        w = qs_wt(sig, filt, qs_delay_fix)
        coefs = [b for b, _ in filt]
        # qs_wt compensates the delay itself and keeps the excerpt's length.
        l5, d5 = 1, 0
    else:
        q = wavelet_filters(fs, path == "general")  # qspfilt5 or the general design
        # Each filter is antisymmetric about its center: scale k is delayed by ds[k] samples.
        ls = [v.size for v in q]
        ds = [(l - 1) // 2 for l in ls]
        l5, d5 = ls[N_SCALES - 1], ds[N_SCALES - 1]
        # Drop the transient of the longest filter (scale 5), then align every scale on the same samples.
        wt = wavt5(sig, q)[l5 - 1:, :]
        m = wt.shape[0] - d5
        # An excerpt shorter than the scale-5 filter has no valid WT row.
        if m <= 0:
            return np.zeros((0, N_SCALES)), l5, d5
        w = np.empty((m, N_SCALES))
        for k in range(N_SCALES):
            w[:, k] = wt[ds[k]: ds[k] + m, k]
        coefs = q
    # Floating-point error bound of an FIR sum per scale: length x eps x sum|b| x max|x|.
    if roundoff and sig.size:
        xmax = float(np.max(np.abs(sig)))
        for k, b in enumerate(coefs):
            tol = b.size * np.finfo(float).eps * float(np.sum(np.abs(b))) * xmax
            w[np.abs(w[:, k]) <= tol, k] = 0.0
    return w, l5, d5


def edge_pad(fs, path):
    """Samples to add before and after the record (pad_edges): the WT rows the original discards or zeroes.

    qspfilt5/general: wavedet_3D.m:1223-1224 drops the first l5-1 and last d5 WT samples and :1455 skips beats
    within 0.05 fs of the first row; 'mat': qs_wt.m:106 zeroes the first and last `delay` rows of each scale.
    The record is padded with its edge values (a flat baseline, whose WT is 0, so no wave is created there).
    Returns (pad before, pad after) in samples; each covers the discarded rows plus one sample.
    """
    if path == "mat":
        dmax = max(int(np.floor(np.sum(gd) + 0.5)) for _, gd in qs_mat_filters(fs))  # qs_wt's delay
        return dmax + math.ceil(BEAT_EDGE_GUARD_S * fs), dmax + 1
    l5 = wavelet_filters(fs, path == "general")[N_SCALES - 1].size
    return l5 + math.ceil(BEAT_EDGE_GUARD_S * fs), (l5 - 1) // 2 + 1


def overlaps(fs, path):
    """(begoverlap, endoverlap) of wavedet_3D.m:984-985 / 1024-1025, in samples.

    The overlap of consecutive excerpts: at the start the scale-5 transient plus 2 s ('mat': 1 s), at the end the
    scale-5 delay ('mat': 1 s), so that every beat lies in the valid WT of some excerpt with context around it.
    """
    if path == "mat":
        return fs, fs
    l5 = wavelet_filters(fs, path == "general")[N_SCALES - 1].size
    return l5 + 2 * fs, (l5 - 1) // 2


def wavedet_lead(x, fs, qrs, p):
    """Delineate one lead.

    x: the lead's samples (padded record); fs: Hz; qrs: 1-based R samples (sorted); p: the params. Returns a
    dict with one array over the beats per key of FIELDS (1-based global samples, or the morphology codes and
    scales; NaN where not found) and 'qrs', the given R peaks. Raises MatlabError where MATLAB would raise (the
    caller then skips the lead, as wavedet_interface.m), ValueError for an nsamp shorter than the overlap.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = x.size
    nb = qrs.size
    pos = {k: np.full(nb, NAN) for k in FIELDS}
    pos["qrs"] = qrs.astype(float).copy()
    if nb == 0:
        return pos
    path = filter_path(fs, p)
    begoverlap, endoverlap = overlaps(fs, path)
    # Excerpt length: 2^16 samples at 250 Hz, i.e. the same duration (about 262 s) at any fs.
    nsamp = p["nsamp"] if p["nsamp"] else 2 ** 16 / EXCERPT_FS_HZ * fs
    # The next excerpt starts nsamp + 1 - begoverlap - endoverlap samples later: a shorter excerpt would move the
    # start backwards (negative, the slice wraps to empty), so it is rejected rather than clipped.
    nsamp_min = math.ceil(begoverlap + endoverlap)
    if nsamp < nsamp_min:
        raise ValueError(f"nsamp = {nsamp:g} samples is shorter than the excerpt overlap: at least {nsamp_min} "
                         f"samples at {fs:g} Hz (begoverlap + endoverlap)")
    # Excerpt loop state: first/last sample of the excerpt, last valid WT sample, and the last annotation handed
    # on (its sample and its type: 5 QRS, 6 QRSoff, 8 T, 9 Tprima, 10 Toff; 0 none yet).
    inisamp, endsamp = 1, 0
    samp_end = 1
    ultimo_anot, typ = 1, 0
    while endsamp + 1 < n:  # loop while samples remain after the last excerpt (wavedet_3D.m:1039)
        firstnewsamp = samp_end
        endsamp = min(inisamp + nsamp - 1, n)
        inisamp, endsamp, nsamp = int(mround(inisamp)), int(mround(endsamp)), mround(nsamp)
        sig = x[inisamp - 1: min(endsamp, n)]  # 1-based inisamp..endsamp
        w, l5, d5 = wt_excerpt(sig, fs, path, p["fix_wt_roundoff"], p["fix_qs_wt_delay"])
        # Global samples of the first and last WT rows; local sample = global - samp1 + 1.
        samp1 = inisamp + l5 - 1
        samp_end = endsamp - d5
        # Beats of this excerpt: from 1 s before the first new sample (the overlap, re-delineated with context),
        # and at least 0.05 s after the first WT row, up to the last WT row.
        first = max(firstnewsamp - math.ceil(fs), samp1 - 1 + math.ceil(fs * BEAT_EDGE_GUARD_S))
        sel = np.nonzero((qrs >= first) & (qrs <= samp_end))[0]
        if sel.size:
            iv = [int(sel[0]) + 1, int(sel[-1]) + 1]  # 1-based beat numbers
            time = [int(v) for v in (qrs[sel] - samp1 + 1)]
            # QRS of every beat of the excerpt.
            q = qrswavef(w, time, fs, p)
            for k in ("QRSon", "Q", "R", "S", "Rprima", "QRSoff"):
                pos[k][sel] = np.asarray(q[k]) + samp1 - 1
            # Last beat whose marks are handed to the next excerpt. The original (wavedet_3D.m:1587-1599) subtracts
            # the position of the last beat with no QRS-onset maximum (piconset NaN) from it;
            # fix_intervalo_nan_piconset keeps the excerpt's last beat.
            iv_end = iv[1]
            bad = np.nonzero(np.isnan(q["piconset"]))[0]
            if bad.size and not p["fix_intervalo_nan_piconset"]:
                iv_end = iv[1] - (int(bad[-1]) + 1)
            # wavedet_3D.m:1647-1672: the first beat of the excerpt overlapping the last mark of the previous one.
            # While its QRS onset precedes the last mark handed on: after a T end or a QRS end, drop that mark or
            # this QRS onset, whichever lies farther from its own peak; after a T', T or R peak, drop the onset.
            i1 = iv[0] - 1  # 0-based index of the excerpt's first beat
            while pos["QRSon"][i1] < ultimo_anot:
                if i1 - 1 < 0:
                    raise MatlabError("Index in position 1 is invalid.")  # MATLAB's index 0 (no previous beat)
                if typ == 10:  # last mark a T end
                    if (pos["qrs"][i1] - pos["QRSon"][i1]) < (pos["Toff"][i1 - 1] - pos["T"][i1 - 1]):
                        pos["Toff"][i1 - 1] = NAN
                        if math.isnan(pos["Tprima"][i1 - 1]):
                            ultimo_anot, typ = pos["T"][i1 - 1], 8
                        else:
                            ultimo_anot, typ = pos["Tprima"][i1 - 1], 9
                    else:
                        pos["QRSon"][i1] = NAN
                elif typ in (9, 8, 5):  # last mark a T', a T peak or an R peak
                    pos["QRSon"][i1] = NAN
                else:
                    if (pos["qrs"][i1] - pos["QRSon"][i1]) < (pos["QRSoff"][i1 - 1] - pos["qrs"][i1 - 1]):
                        # Drop the previous QRS end. The original (wavedet_3D.m:1665) writes a new field `qrsoff`
                        # (typo), so QRSoff is kept; fix_qrsoff_typo drops it.
                        if p["fix_qrsoff_typo"]:
                            pos["QRSoff"][i1 - 1] = NAN
                        ultimo_anot, typ = pos["qrs"][i1 - 1], 5
                    else:
                        pos["QRSon"][i1] = NAN
            # T wave, after the QRS (local S and QRS end of the beats).
            S_loc = pos["S"][sel] - samp1 + 1
            off_loc = pos["QRSoff"][sel] - samp1 + 1
            t = twavef(w, time, S_loc, off_loc, pos["qrs"], fs, p)
            for k in ("Ton", "T", "Tprima", "Toff"):
                pos[k][sel] = np.asarray(t[k]) + samp1 - 1
            pos["Ttipo"][sel] = t["Ttipo"]
            pos["Tscale"][sel] = t["Tscale"]
            _rules_after_t(pos)
            # P wave, before the QRS onset and after the previous beat's T end.
            pw = pwavef(w, time, iv, pos, samp1, ultimo_anot, fs, p)
            for k in ("Pon", "P", "Poff", "Pprima"):
                pos[k][sel] = np.asarray(pw[k]) + samp1 - 1
            pos["Pscale"][sel] = pw["Pscale"]
            pos["Ptipo"][sel] = pw["Ptipo"]
            # wavedet_3D.m:1805-1841: last annotation of the excerpt, the latest mark found of its last beat (T end,
            # T', T peak or QRS end; else the R peak), handed to the next excerpt.
            if iv_end > 0:
                j = min(iv_end, nb) - 1  # 0-based index of the excerpt's last beat
                # the annotation types of wavedet_3D.m
                for key, ty in (("Toff", 10), ("Tprima", 9), ("T", 8), ("QRSoff", 6)):
                    if not math.isnan(pos[key][j]):
                        ultimo_anot, typ = pos[key][j], ty
                        break
                else:
                    ultimo_anot, typ = math.ceil(pos["qrs"][j]), 5  # whole sample (wavedet_3D.m:1820)
        # Next excerpt: overlapping this one by begoverlap + endoverlap - 1 samples.
        inisamp = endsamp + 2 - endoverlap - begoverlap
    _final_rules(pos, p)
    return pos


def _rules_after_t(pos):
    """wavedet_3D.m:1766-1776 (applied to every beat after the T-wave delineation of an excerpt).

    Order rules, in place on the lead's dict, each setting a mark to NaN (integer samples): a QRS onset less
    than 2 samples before the R wave (or after it); a QRS end less than 2 samples before the T onset or the
    T peak (or after them), or less than 2 samples after the R peak or the R wave; a T end less than 2 samples
    after, or a T onset less than 2 samples before, the T peak (or beyond it); a QRS end or T end at or after
    the next beat's R peak (a QRS end also: at or after the next beat's R wave).
    """
    with np.errstate(invalid="ignore"):
        pos["QRSon"][pos["R"] <= pos["QRSon"] + 1] = NAN
        pos["QRSoff"][pos["QRSoff"] >= pos["Ton"] - 1] = NAN
        pos["QRSoff"][pos["QRSoff"] >= pos["T"] - 1] = NAN
        pos["QRSoff"][pos["QRSoff"] <= pos["qrs"] + 1] = NAN
        pos["QRSoff"][pos["R"] >= pos["QRSoff"] - 1] = NAN
        pos["Toff"][pos["Toff"] <= pos["T"] + 1] = NAN
        pos["Ton"][pos["Ton"] >= pos["T"] - 1] = NAN
        # Against the next beat: only over the beats with an R peak.
        m = int(np.sum(pos["qrs"] > 0))
        if m > 1:
            mask = pos["QRSoff"][: m - 1] >= pos["R"][1:m]
            pos["QRSoff"][: m - 1][mask] = NAN
            mask = pos["QRSoff"][: m - 1] >= pos["qrs"][1:m]
            pos["QRSoff"][: m - 1][mask] = NAN
            mask = pos["Toff"][: m - 1] >= pos["qrs"][1:m]
            pos["Toff"][: m - 1][mask] = NAN


def _final_rules(pos, p):
    """wavedet_3D.m:1862-1873 (+ fix_lead_order_rules: a QRS onset at or after the R peak, wavedet_interface.m:155).

    Final order rules of a lead, in place: P marks at or after the R peak or the QRS onset, a P (T) onset at or
    after its peak and a P (T) end at or before its peak are set to NaN.
    """
    with np.errstate(invalid="ignore"):
        if p["fix_lead_order_rules"]:
            pos["QRSon"][pos["QRSon"] >= pos["qrs"]] = NAN
        for ref in ("qrs", "QRSon"):
            for k in ("Pon", "P", "Pprima", "Poff"):
                pos[k][pos[k] >= pos[ref]] = NAN
        pos["Pon"][pos["Pon"] >= pos["P"]] = NAN
        pos["Poff"][pos["Poff"] <= pos["P"]] = NAN
        pos["Ton"][pos["Ton"] >= pos["T"]] = NAN
        pos["Toff"][pos["Toff"] <= pos["T"]] = NAN
