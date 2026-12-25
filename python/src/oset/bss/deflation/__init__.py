"""Deflation by periodic component analysis and denoising (oset.bss.deflation).

MATLAB counterparts: matlab/tools/bss/deflation/. The functions are also available as oset.bss.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .deflation_pica_den_kf import deflation_pica_den_kf
from .deflation_pica_den_wden import deflation_pica_den_wden

__all__ = [
    "deflation_pica_den_kf",
    "deflation_pica_den_wden",
]
