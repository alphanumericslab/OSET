"""Electromyogram (EMG) processing: onset detection and quantification (oset.emg).
MATLAB counterparts: matlab/tools/emg/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .emg_onset import emg_onset
from .emg_quantification import emg_quantification
from .emg_trials_from_bdf import emg_trials_from_bdf

__all__ = [
    "emg_onset",
    "emg_quantification",
    "emg_trials_from_bdf",
]
