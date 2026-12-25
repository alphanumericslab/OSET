"""Spectral component analysis (SCA) (oset.bss.spectral).

MATLAB counterparts: matlab/tools/bss/spectral/. The functions are also available as oset.bss.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .sca_bp import sca_bp
from .sca_dft import sca_dft
from .sca_ma import sca_ma
from .spectral_component_analysis_bp import spectral_component_analysis_bp
from .spectral_component_analysis_dft import spectral_component_analysis_dft
from .spectral_component_analysis_ma import spectral_component_analysis_ma

__all__ = [
    "sca_bp",
    "sca_dft",
    "sca_ma",
    "spectral_component_analysis_bp",
    "spectral_component_analysis_dft",
    "spectral_component_analysis_ma",
]
