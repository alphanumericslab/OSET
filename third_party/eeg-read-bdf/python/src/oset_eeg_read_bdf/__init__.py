"""
oset_eeg_read_bdf - The BioSemi BDF reader eeg_read_bdf of Gleb Tcheslavski, ported to Python.

eeg_read_bdf ("Copyleft by Gleb Tcheslavski"), as distributed with the ERP_Connectivity_EMG_Analysis toolbox,
with the fixes made in OSET (record length, header field widths). Python port: Reza Sameni, 2026.

Licence:
    Copyleft by Gleb Tcheslavski (the only licence statement of the original file; see the LICENSE file of
    this package, third_party/eeg-read-bdf/LICENSE). This package is kept under its author's terms in
    third_party/eeg-read-bdf/ of the OSET repository, apart from OSET (BSD-3-Clause). OSET calls it through
    oset.io.eeg_read_bdf, which imports it on demand: install it, from the root of a clone of the
    OSET repository (the folder that contains python/ and third_party/), with pip install ./third_party/eeg-read-bdf/python.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from .eeg_read_bdf import eeg_read_bdf

__all__ = ["eeg_read_bdf"]
__version__ = "1.0.0.dev0"
