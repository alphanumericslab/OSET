"""
spectral_component_analysis_ma - Spectral component analysis (SCA) with a multi-stage moving-average filter: alias of sca_ma (same arguments and outputs).

Revision History:
    2026: Alias of sca_ma (the implementation moved to sca_ma; this name is kept, not deprecated)

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.bss.spectral.sca_ma import sca_ma


def spectral_component_analysis_ma(x, f0, bw, order, legacy=False):
    """Spectral component analysis (SCA) with a multi-stage moving-average filter: alias of sca_ma (same arguments and outputs; see sca_ma).

    Parameters
    ----------
    x, f0, bw, order, legacy
        As in sca_ma.

    Returns
    -------
    y, W, A : ndarray
        As in sca_ma.
    """
    return sca_ma(x, f0, bw, order, legacy)
