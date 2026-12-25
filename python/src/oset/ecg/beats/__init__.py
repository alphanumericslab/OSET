"""Average and robust weighted average beats (oset.ecg.beats).

MATLAB counterparts: matlab/tools/ecg/beats/. The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .avg_beat_calculator import avg_beat_calculator
from .avg_beat_calculator_phase_domain import avg_beat_calculator_phase_domain
from .avg_beat_multilead import avg_beat_multilead
from .avg_beat_trimmed_multilead import avg_beat_trimmed_multilead
from .beat_classify_12lead import beat_classify_12lead
from .beat_clustering_correlation import beat_clustering_correlation
from .beat_select_similar import beat_select_similar
from .wave_synchrony_index import wave_synchrony_index

__all__ = [
    "avg_beat_calculator",
    "avg_beat_calculator_phase_domain",
    "avg_beat_multilead",
    "avg_beat_trimmed_multilead",
    "beat_classify_12lead",
    "beat_clustering_correlation",
    "beat_select_similar",
    "wave_synchrony_index",
]
