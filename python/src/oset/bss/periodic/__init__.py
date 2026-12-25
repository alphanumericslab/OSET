"""Periodic component analysis (PiCA), AMUSE and the PiCA matrices (oset.bss.periodic).

MATLAB counterparts: matlab/tools/bss/periodic/. The functions are also available as oset.bss.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .amuse import amuse
from .calculate_time_lags import calculate_time_lags
from .periodic_component_analysis import periodic_component_analysis
from .pica import pica
from .pica_matrices import pica_matrices
from .pica_matrices_double_peaks import pica_matrices_double_peaks

__all__ = [
    "amuse",
    "calculate_time_lags",
    "periodic_component_analysis",
    "pica",
    "pica_matrices",
    "pica_matrices_double_peaks",
]
