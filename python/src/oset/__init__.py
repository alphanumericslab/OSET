"""The Open-Source Electrophysiological Toolbox (OSET).

Biosignal generation, modeling, processing and filtering.
https://github.com/alphanumericslab/OSET
"""

import importlib

from . import bss, ecg, generic, io

# the release of this source tree (the same as python/pyproject.toml and CITATION.cff; checked by the unit tests)
__version__ = "5.1.0"

# the other domains are imported at their first use (oset.eeg, oset.sqi, ...), so that `import oset` does not
# load every domain and its dependencies
_LAZY_DOMAINS = ("acoustic", "bp", "eda", "eeg", "emg", "plot", "ppg", "resp", "sqi")

__all__ = ["__version__", "acoustic", "bp", "bss", "ecg", "eda", "eeg", "emg", "generic", "io", "plot", "ppg", "resp", "sqi"]


def __getattr__(name):
    """Import a domain subpackage at its first use as an attribute of the package (e.g. oset.eeg)."""
    if name in _LAZY_DOMAINS:
        return importlib.import_module(f"{__name__}.{name}")  # the import also sets the attribute
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(_LAZY_DOMAINS))
