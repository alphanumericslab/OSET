"""Acoustic and mechanical cardiac signals (phonocardiogram, seismocardiogram, Doppler ultrasound) (oset.acoustic).
MATLAB counterparts: matlab/tools/acoustic/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .doppler_gen_cw import doppler_gen_cw
from .peak_det_acoustic import peak_det_acoustic

__all__ = [
    "doppler_gen_cw",
    "peak_det_acoustic",
]
