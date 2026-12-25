"""
spectral_component_analysis_bp - Spectral component analysis (SCA) with bandpass filtering: alias of sca_bp (same arguments and outputs).

Revision History:
    2026: Alias of sca_bp (the implementation moved to sca_bp; this name is kept, not deprecated)

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.bss.spectral.sca_bp import sca_bp


def spectral_component_analysis_bp(x, fl, fu, method=None, legacy=False):
    """Spectral component analysis (SCA) with bandpass filtering: alias of sca_bp (same arguments and outputs; see sca_bp).

    Parameters
    ----------
    x, fl, fu, method, legacy
        As in sca_bp.

    Returns
    -------
    y, W, A : ndarray
        As in sca_bp.
    """
    return sca_bp(x, fl, fu, method, legacy)
