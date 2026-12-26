"""Noise generation (white, colored, band-limited and real biosignal noise) (oset.generic.noise).

MATLAB counterparts: matlab/tools/generic/noise/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .bandlimited_noise_gen import bandlimited_noise_gen
from .biosignal_noise_gen import biosignal_noise_gen
from .colored_noise_gen import colored_noise_gen

__all__ = [
    "bandlimited_noise_gen",
    "biosignal_noise_gen",
    "colored_noise_gen",
]
