"""The Open-Source Electrophysiological Toolbox (OSET).

Biosignal generation, modeling, processing and filtering.
https://github.com/alphanumericslab/OSET
"""

from . import bss, ecg, generic, io

# the release of this source tree (the same as python/pyproject.toml and CITATION.cff; checked by the unit tests)
__version__ = "5.0.0"

__all__ = ["__version__", "bss", "ecg", "generic", "io"]
