"""Random numbers: the seed of OSET's MATLAB-compatible random generator (oset.generic.random).

The OSET functions that draw random numbers use one MATLAB-compatible stream; rng(seed) seeds it as MATLAB's
rng(seed) does. MATLAB counterpart: the built-in rng. The function is also available as oset.generic.rng.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .rng import rng

__all__ = [
    "rng",
]
