"""ECG wave morphology of average beats: QRS waves, notches and slurs, delta wave, J wave, ST and T shapes, P notches, precordial transition, RS interval and epsilon wave (oset.ecg.morphology).

MATLAB counterparts: matlab/tools/ecg/morphology/ (none yet: Python only, see docs/language_gaps.csv). The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ecg_morphology_p_12lead import ecg_morphology_p_12lead
from .ecg_morphology_qrs_12lead import ecg_morphology_qrs_12lead
from .ecg_morphology_st_t_12lead import ecg_morphology_st_t_12lead
from .epsilon_wave_detect import epsilon_wave_detect
from .p_wave_notches import p_wave_notches
from .precordial_transition import precordial_transition
from .qrs_delta_wave import qrs_delta_wave
from .qrs_wave_segments import qrs_wave_segments
from .rs_interval import rs_interval
from .st_segment_shape import st_segment_shape
from .t_wave_morphology import t_wave_morphology
from .terminal_qrs_notch_slur import terminal_qrs_notch_slur
from .wave_notches import wave_notches

__all__ = [
    "ecg_morphology_p_12lead",
    "ecg_morphology_qrs_12lead",
    "ecg_morphology_st_t_12lead",
    "epsilon_wave_detect",
    "p_wave_notches",
    "precordial_transition",
    "qrs_delta_wave",
    "qrs_wave_segments",
    "rs_interval",
    "st_segment_shape",
    "t_wave_morphology",
    "terminal_qrs_notch_slur",
    "wave_notches",
]
