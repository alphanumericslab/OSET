"""
oset_wavedet - The wavelet-based ECG delineator wavedet of ecg-kit, ported to Python (GPL-2.0).

The Python port of wavedet (Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha and Pablo
Laguna), as packaged in ecg-kit (https://github.com/marianux/ecg-kit; Mariano Llamedo Soria and Andres Demski),
with the fixes made in OSET, each behind a parameter (see ecg_delineate_wavedet.DEFAULTS). Python port:
Reza Sameni, 2026.

Licence:
    GPL-2.0, the licence of ecg-kit (full text: the LICENSE file of this package, third_party/wavedet/LICENSE).
    This package is kept under that licence in third_party/wavedet/ of the OSET repository, apart from OSET
    (BSD-3-Clause). OSET calls it through oset.ecg.delineation.ecg_delineate_wavedet, which imports it on
    demand: install it, from the root of a clone of the OSET repository (the folder that
    contains python/ and third_party/), with pip install ./third_party/wavedet/python.

Public names:
    ecg_delineate_wavedet: the delineator (see its docstring)
    DEFAULTS, FIX_FLAGS, OUT_KEYS: its parameters, fix flags and multilead output keys

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from .ecg_delineate_wavedet import DEFAULTS, FIX_FLAGS, OUT_KEYS, ecg_delineate_wavedet

__all__ = ["DEFAULTS", "FIX_FLAGS", "OUT_KEYS", "ecg_delineate_wavedet"]
__version__ = "1.0.0.dev0"
