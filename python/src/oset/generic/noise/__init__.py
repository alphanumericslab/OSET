"""Noise generation (white, colored and real biosignal noise) (oset.generic.noise).

MATLAB counterparts: matlab/tools/generic/noise/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .biosignal_noise_gen import biosignal_noise_gen
from .colored_noise_gen import colored_noise_gen

__all__ = [
    "biosignal_noise_gen",
    "colored_noise_gen",
]
