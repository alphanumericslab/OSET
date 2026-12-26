"""Descriptive statistics: skewness and percentile-trimmed mean; lag correlations; BLUE fusion of several estimates (oset.generic.statistics).

MATLAB counterparts: matlab/tools/generic/statistics/ (same names, fusion_blue, fusion_blue_fit and
fusion_blue_load included). The functions are also available as oset.generic.<name>; FusionCalibrationError (the error of a
calibration that does not follow the schema of fusion_blue_fit, a ValueError) only here, not in __all__ (it is not
a function).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from ._fusion_blue_common import (
    FusionCalibrationError as FusionCalibrationError,  # importable here, not a function
)
from .fusion_blue import fusion_blue
from .fusion_blue_fit import fusion_blue_fit
from .fusion_blue_load import fusion_blue_load
from .masked_lag_correlation import masked_lag_correlation
from .mean_percentile import mean_percentile
from .skew import skew
from .sliding_lag_correlation import sliding_lag_correlation

__all__ = [
    "fusion_blue",
    "fusion_blue_fit",
    "fusion_blue_load",
    "masked_lag_correlation",
    "mean_percentile",
    "skew",
    "sliding_lag_correlation",
]
