"""Respiration signal processing (oset.resp).
MATLAB counterparts: matlab/tools/resp/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .resp_est_ecg import resp_est_ecg
from .resp_features import resp_features
from .resp_fusion_pca import resp_fusion_pca

__all__ = [
    "resp_est_ecg",
    "resp_features",
    "resp_fusion_pca",
]
