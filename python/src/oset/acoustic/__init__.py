"""Acoustic and mechanical cardiac signals (phonocardiogram, seismocardiogram) (oset.acoustic).
MATLAB counterparts: matlab/tools/acoustic/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .peak_det_acoustic import peak_det_acoustic

__all__ = [
    "peak_det_acoustic",
]
