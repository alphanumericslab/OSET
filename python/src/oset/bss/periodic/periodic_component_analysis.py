"""
periodic_component_analysis - Pseudo-periodic component analysis (PiCA): alias of pica (same arguments and outputs).

Revision History:
    2008: First release
    2023: Renamed from deprecated version PiCA
    2026: Alias of pica (the implementation moved to pica; this name is kept, not deprecated)

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.bss.periodic.pica import pica


def periodic_component_analysis(x, peaks1, peaks2=None, mode=None, legacy=False):
    """Pseudo-periodic component analysis (PiCA): alias of pica (same arguments and outputs; see pica).

    Parameters
    ----------
    x, peaks1, peaks2, mode, legacy
        As in pica.

    Returns
    -------
    y, W, A : ndarray
        As in pica.

    References
    ----------
    R. Sameni, C. Jutten, and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition
    using periodic component analysis," IEEE Transactions on Biomedical Engineering, vol. 55,
    no. 8, pp. 1935-1940, Aug. 2008, doi:10.1109/TBME.2008.919714.
    """
    return pica(x, peaks1, peaks2, mode, legacy)
