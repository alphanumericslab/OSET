"""Pacemaker stimuli: detection, removal and classification (oset.ecg.pacing).

MATLAB counterparts: matlab/tools/ecg/pacing/ (none yet: Python only, see docs/language_gaps.csv). The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .pace_spike_classify import pace_spike_classify
from .pace_spike_detect import pace_spike_detect
from .pace_spike_remove import pace_spike_remove
from .pacing_analysis_12lead import pacing_analysis_12lead

__all__ = [
    "pace_spike_classify",
    "pace_spike_detect",
    "pace_spike_remove",
    "pacing_analysis_12lead",
]
