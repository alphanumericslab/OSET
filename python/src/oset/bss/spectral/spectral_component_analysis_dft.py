"""
spectral_component_analysis_dft - Spectral component analysis (SCA) in the Fourier domain: alias of sca_dft (same arguments and outputs).

Revision History:
    2026: Alias of sca_dft (the implementation moved to sca_dft; this name is kept, not deprecated)

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.bss.spectral.sca_dft import sca_dft


def spectral_component_analysis_dft(x, fl, fu, legacy=False):
    """Spectral component analysis (SCA) in the Fourier domain: alias of sca_dft (same arguments and outputs; see sca_dft).

    Parameters
    ----------
    x, fl, fu, legacy
        As in sca_dft.

    Returns
    -------
    y, W, A : ndarray
        As in sca_dft.
    """
    return sca_dft(x, fl, fu, legacy)
