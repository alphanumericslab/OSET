"""EOG and other artifact removal (oset.eeg.artifacts).

MATLAB counterparts: matlab/tools/eeg/artifacts/. The functions are also available as oset.eeg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .eog_canceller_nsca import eog_canceller_nsca

__all__ = [
    "eog_canceller_nsca",
]
