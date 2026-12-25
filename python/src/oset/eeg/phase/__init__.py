"""Instantaneous phase, frequency and amplitude (Hilbert, Z-PPP and TFP methods) and phase features (oset.eeg.phase).

MATLAB counterparts: matlab/tools/eeg/phase/. The functions are also available as oset.eeg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .phase_est import phase_est
from .phase_est_tfp import phase_est_tfp
from .phase_est_trad import phase_est_trad
from .phase_est_zppp import phase_est_zppp
from .phase_features import phase_features
from .phase_features_multi_ch import phase_features_multi_ch
from .phase_features_single_ch import phase_features_single_ch

__all__ = [
    "phase_est",
    "phase_est_tfp",
    "phase_est_trad",
    "phase_est_zppp",
    "phase_features",
    "phase_features_multi_ch",
    "phase_features_single_ch",
]
