"""
_slr - Multilead rules of wavedet (private): port of SLR.m (single-lead rules over all leads) and of the
multilead part of wavedet_interface.m (ecg-kit common/wavedet).

Method (single-lead rules; Laguna et al. 1994, Almeida et al. 2009): each lead is delineated alone and the
multilead mark of a beat is chosen from the leads' marks. A peak is the median over the leads. An onset is the
earliest lead onset that at least k other leads confirm within a tolerance delta after it, an end the latest
lead end confirmed within delta before it; the earlier (later) lead marks without that support are discarded.
delta is 4 ms for the P onset and end, 12 ms for the QRS onset and the T onset and
end, 10 ms for the QRS end (SLR.m).

Third-party code: derived from ecg-kit (https://github.com/marianux/ecg-kit).

Revision History:
    2002-2012: MATLAB (wavedet, ecg-kit)
    2026: Python port (ecg-diagnosis project); migrated to OSET with method help and in-code comments

Authors:
    Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna (wavedet)
    Mariano Llamedo Soria, Andres Demski (ecg-kit)
    Reza Sameni, 2026: Python port and migration to OSET

References:
    Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in multilead ECG signals:
    validation with the CSE database. Comput Biomed Res 1994;27(1):45-60.
    Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using spatially projected
    leads from wavelet transform loops. IEEE Trans Biomed Eng 2009;56(8):1996-2005.
    doi:10.1109/TBME.2009.2021658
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

import warnings

import numpy as np

from ._mat import mround

# column order of the marks matrix (SLR.m:148, wavedet_interface.m:36)
MARKS = ("Pon", "P", "Poff", "QRSon", "qrs", "QRSoff", "Ton", "T", "Tprima", "Toff")
NAN = float("nan")
#: ms: the tolerance delta of each mark of MARKS (SLR.m; NaN: a peak, not tested)
SLR_DELTA_MS = (4, NAN, 4, 12, NAN, 10, 12, NAN, NAN, 12)
#: column of the R peak in MARKS
QRS_COL = MARKS.index("qrs")


def _nanmedian(a, axis):
    """np.nanmedian without the warning for an all-NaN slice (its median is NaN)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(a, axis=axis)


def slr(marks, fs, p):
    """SLR.m for the 10-mark case: marks is (n_beats, 10, n_leads), beats aligned across leads.

    marks: lead marks in samples (NaN where not found); fs: Hz; p: the params (slr_k, refrper, fix_slr_ton).
    Returns (marks_slr (n_beats, 10), kept (bool per beat)); a beat not kept has NaN marks. The beat
    synchronisation of SLR.m:184 (sincronizabeats.m) is the identity here, since all leads share the same
    R peaks; beats closer than refrper to the previous one are dropped (SLR.m:200).
    """
    nb, nm, _nl = marks.shape
    k = int(p["slr_k"])
    # Tolerances from ms to samples.
    delta = np.array(SLR_DELTA_MS) * fs / 1000.0
    # 1-based columns of MARKS (SLR.m): the peaks P, qrs, T, T'.
    peaks = (2, 5, 8, 9)
    # 1-based columns of MARKS: onsets Pon, QRSon, Ton; ends Poff, QRSoff, Toff. The original's onsets = [1 4 6]
    # (SLR.m:151) lists the QRS end (6) instead of the T onset (7), which is then never set (fix_slr_ton).
    onsets = (1, 4, 7) if p["fix_slr_ton"] else (1, 4, 6)
    ends = (3, 6, 10)
    # Beats with an R peak in fewer than k+1 leads are dropped (SLR.m:185).
    kept = np.sum(~np.isnan(marks[:, QRS_COL, :]), axis=1) >= k + 1
    # Beats whose median R peak follows the previous kept beat within the refractory period are dropped.
    idx = np.nonzero(kept)[0]
    qmed = _nanmedian(marks[idx, QRS_COL, :], axis=1)
    with np.errstate(invalid="ignore"):
        drop = np.nonzero(np.diff(qmed) < p["refrper"] * fs)[0] + 1  # diff k compares beat k + 1 with beat k
    kept[idx[drop]] = False
    out = np.full((nb, nm), NAN)
    rows = np.nonzero(kept)[0]
    # Peaks: the median over the leads.
    for mk in peaks:
        out[rows, mk - 1] = _nanmedian(marks[rows, mk - 1, :], axis=1)
    # Onsets and ends: the lead marks sorted from the outermost (earliest onset, latest end); the outermost is
    # dropped while the k-th next one lies farther than delta from it. Fewer than k+1 marks: NaN.
    for mk, is_end in [(m, False) for m in onsets] + [(m, True) for m in ends]:
        for b in rows:
            kk = marks[b, mk - 1, :]
            kk = np.sort(kk[~np.isnan(kk)])
            if kk.size <= k:
                out[b, mk - 1] = NAN
                continue
            kk = list(kk[::-1]) if is_end else list(kk)
            d = delta[mk - 1]
            if is_end:
                while len(kk) > k and kk[k] < kk[0] - d:
                    kk.pop(0)
            else:
                while len(kk) > k and kk[k] > kk[0] + d:
                    kk.pop(0)
            # Only k marks left: no mark is confirmed by k others.
            out[b, mk - 1] = NAN if len(kk) == k else kk[0]
    return out, kept


def interface_rules(ml):
    """wavedet_interface.m:142-157: round the SLR marks, then 'trust more on peaks'.

    ml: dict of the multilead marks (arrays over the beats, samples), changed in place and returned. The median
    peaks may fall between samples and are rounded (MATLAB rounding); an onset at or after its peak, or an end at
    or before it, is set to NaN (the peak is kept).
    """
    for key in ml:
        ml[key] = mround(np.asarray(ml[key], dtype=float))
    with np.errstate(invalid="ignore"):
        ml["Ton"][ml["Ton"] >= ml["T"]] = NAN
        ml["Toff"][ml["Toff"] <= ml["T"]] = NAN
        ml["Pon"][ml["Pon"] >= ml["P"]] = NAN
        ml["Poff"][ml["Poff"] <= ml["P"]] = NAN
        ml["QRSon"][ml["QRSon"] >= ml["qrs"]] = NAN
        ml["QRSoff"][ml["QRSoff"] <= ml["qrs"]] = NAN
    return ml


def order_rules(ml):
    """The per-lead consistency rules of wavedet_3D.m:1767-1776 and 1862-1869 applied to the multilead marks
    (multilead_order_rules): P marks at or after the QRS onset or the R peak, a QRS end less than two samples before
    the T onset or T peak, and a QRS end or T end at or after the next R peak are set to NaN.

    ml: dict of the multilead marks, changed in place and returned."""
    with np.errstate(invalid="ignore"):
        for ref in ("qrs", "QRSon"):
            for k in ("Pon", "P", "Poff"):
                ml[k][ml[k] >= ml[ref]] = NAN
        ml["QRSoff"][ml["QRSoff"] >= ml["Ton"] - 1] = NAN  # less than 2 samples before, as wavedet_3D.m:1767
        ml["QRSoff"][ml["QRSoff"] >= ml["T"] - 1] = NAN
        # Next R peak of each beat (over the beats with a multilead R peak).
        q = ml["qrs"]
        nxt = np.full(q.size, NAN)
        good = np.nonzero(~np.isnan(q))[0]
        nxt[good[:-1]] = q[good[1:]]
        for k in ("QRSoff", "Toff"):
            ml[k][ml[k] >= nxt] = NAN
    return ml
