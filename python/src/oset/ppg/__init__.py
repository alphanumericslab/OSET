"""Photoplethysmogram (PPG) processing (oset.ppg).
MATLAB counterparts: matlab/tools/ppg/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .fiducial_det_ppg import fiducial_det_ppg
from .ppg_interval_features import ppg_interval_features

__all__ = [
    "fiducial_det_ppg",
    "ppg_interval_features",
]
