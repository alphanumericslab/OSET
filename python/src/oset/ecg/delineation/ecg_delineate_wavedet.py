"""
ecg_delineate_wavedet - Wavelet-based ECG delineator (wavedet) with given R peaks: P-wave, QRS and
T-wave onsets, peaks and ends per lead, and the multilead marks of the single-lead rules (SLR).

This function is the OSET entry point of the wavedet port of ecg-kit, which is kept in
third_party/wavedet/ with its own terms (see third_party/README.md) as the separate package oset-wavedet (import
oset_wavedet), an optional extra of OSET: from the root of a clone of the
repository (the folder that contains python/ and third_party/), pip install ./third_party/wavedet/python. This module holds no wavedet code: it
imports oset_wavedet when it is called (oset._optional.require_wavedet) and raises a
ModuleNotFoundError with the install command when the package is missing. The method, the parameters
(oset_wavedet.DEFAULTS) and the fixes made to the original are documented in
oset_wavedet.ecg_delineate_wavedet. The module attributes DEFAULTS, FIX_FLAGS and OUT_KEYS are those of
oset_wavedet, read on first access (same error when it is missing); read them with
``from oset.ecg.delineation.ecg_delineate_wavedet import DEFAULTS`` (the name
``oset.ecg.delineation.ecg_delineate_wavedet`` is the function, which has no such attributes).

Not the reference design: the reference design and implementation of wavedet are those of its authors
(Martinez et al. 2004) and of ecg-kit (https://github.com/marianux/ecg-kit). This code is a
reimplementation for OSET inspired by the ecg-kit code and the authors' published papers, made for
OSET's own comparisons (the 12-lead delineation fusion and the delineation benchmarks), with only the corrections those needed, each switchable (params["faithful"] = True
restores ecg-kit's behavior). It is not a standard or reference implementation of wavedet: results
obtained with it are those of this reimplementation, not of wavedet.

Revision History:
    2026: the wavedet port moved to third_party/wavedet/ (package oset_wavedet, optional extra
          wavedet); this module calls it
    2026 (v5.1.0): help: how to read DEFAULTS, FIX_FLAGS and OUT_KEYS

Authors:
    Reza Sameni, 2026

References:
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation
    on standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
    Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular signal processing. J Open
    Res Softw 2016;4:e8. doi:10.5334/jors.86
    Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using spatially projected
    leads from wavelet transform loops. IEEE Trans Biomed Eng 2009;56(8):1996-2005.
    doi:10.1109/TBME.2009.2021658
    Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in multilead ECG signals:
    validation with the CSE database. Comput Biomed Res 1994;27(1):45-60. doi:10.1006/cbmr.1994.1006
    (the single-lead rules)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

from oset._optional import require_wavedet


def ecg_delineate_wavedet(data, fs, ecg_rpeaks_index, params=None, leads=None):
    """Wavelet-based delineation (wavedet) of every beat, per lead and multilead.

    Calls oset_wavedet.ecg_delineate_wavedet, the wavedet port of ecg-kit (third_party/wavedet/,
    optional extra ``wavedet``), with the same arguments; see its docstring for the method,
    the parameters (oset_wavedet.DEFAULTS) and the output in full.

    Parameters
    ----------
    data : array_like
        ECG in uV, leads x samples, or one lead (vector); baseline wander already removed.
    fs : float
        Sampling frequency (Hz).
    ecg_rpeaks_index : array_like
        0-based R-peak samples (required), increasing.
    params : dict, optional
        Overrides of oset_wavedet.DEFAULTS. {'faithful': True} turns every fix off (the original's
        behavior).
    leads : sequence of int, optional
        Row indexes of the leads to delineate (default all).

    Returns
    -------
    dict
        Multilead marks (Pon, P, Poff, QRSon, R, QRSoff, Ton, T, Tprima, Toff; 0-based samples, NaN where
        not found), 'per_lead', 'multilead_mode', 'filter_bank' and 'params' (see
        oset_wavedet.ecg_delineate_wavedet).

    Raises
    ------
    ModuleNotFoundError
        The optional package oset_wavedet is not installed (the message gives the install command).
    ValueError
        For invalid inputs (see oset_wavedet.ecg_delineate_wavedet).

    Examples
    --------
    QT interval of every beat of a 12-lead ECG (leads x samples, uV, 500 Hz, baseline removed) with
    0-based R peaks from a QRS detector:

    >>> out = ecg_delineate_wavedet(ecg, 500, rpeaks)  # doctest: +SKIP
    >>> qt_ms = 1000 * (out["Toff"] - out["QRSon"]) / 500  # doctest: +SKIP
    """
    wavedet = require_wavedet("ecg_delineate_wavedet")
    return wavedet.ecg_delineate_wavedet(data, fs, ecg_rpeaks_index, params=params, leads=leads)


# the parameters of the port, read from oset_wavedet on first access (PEP 562), so that importing this module
# does not need the optional package
_FORWARDED = ("DEFAULTS", "FIX_FLAGS", "OUT_KEYS")


def __getattr__(name):
    if name in _FORWARDED:
        return getattr(require_wavedet(f"ecg_delineate_wavedet.{name}"), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
