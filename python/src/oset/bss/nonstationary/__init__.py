"""Nonstationary component analysis (NSCA) (oset.bss.nonstationary).

MATLAB counterparts: matlab/tools/bss/nonstationary/. The functions are also available as oset.bss.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .nonstationary_component_analysis import nonstationary_component_analysis
from .nsca import nsca
from .sca_nsca import sca_nsca

__all__ = [
    "nonstationary_component_analysis",
    "nsca",
    "sca_nsca",
]
