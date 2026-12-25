"""Time-frequency analysis: instantaneous frequency, correlation and signal parameters, relative spectral power (oset.generic.time_frequency).

MATLAB counterparts: matlab/tools/generic/time_frequency/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ifm_correlator import ifm_correlator
from .instantaneous_correlation import instantaneous_correlation
from .instantaneous_signal_params import instantaneous_signal_params
from .relative_spectral_power import relative_spectral_power

__all__ = [
    "ifm_correlator",
    "instantaneous_correlation",
    "instantaneous_signal_params",
    "relative_spectral_power",
]
