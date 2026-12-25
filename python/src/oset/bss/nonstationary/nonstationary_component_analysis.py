"""
nonstationary_component_analysis - Nonstationary component analysis (NSCA): alias of nsca
(same arguments and outputs).

Revision History:
    2026: Alias of nsca (the implementation moved to nsca; this name is kept, not deprecated,
        because it is used in published code).

Authors:
    Reza Sameni, 2014-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.bss.nonstationary.nsca import nsca


def nonstationary_component_analysis(x, I, J, mode=None, legacy=False):
    """Nonstationary component analysis (NSCA): alias of nsca (same arguments and outputs).

    Extracts the components whose energy is largest in the window ``I``
    relative to the reference window ``J``, by generalized eigenvalue
    decomposition of the second-order statistics of the two windows; see
    :func:`oset.bss.nonstationary.nsca.nsca` for the method, the modes, the
    notes and the references.

    Parameters
    ----------
    x, I, J, mode, legacy
        As in nsca.

    Returns
    -------
    y, W, A, B, C, lambda_ : ndarray
        As in nsca.
    """
    return nsca(x, I, J, mode, legacy)
