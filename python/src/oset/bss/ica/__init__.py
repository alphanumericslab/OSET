"""Independent component analysis (JADE, EASI) and multidimensional ICA projectors (oset.bss.ica).

MATLAB counterparts: matlab/tools/bss/ica/. The functions are also available as oset.bss.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .easi import easi
from .jade_r import jade_r
from .mica_projectors import mica_projectors

__all__ = [
    "easi",
    "jade_r",
    "mica_projectors",
]
