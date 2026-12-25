"""R-peak detection (oset.ecg.peak_detection).

MATLAB counterparts: matlab/tools/ecg/peak_detection/. The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .peak_det_adaptive_hr import peak_det_adaptive_hr
from .peak_det_amp_threshold import peak_det_amp_threshold
from .peak_det_gap_search import peak_det_gap_search
from .peak_det_intermed import peak_det_intermed
from .peak_det_likelihood import peak_det_likelihood
from .peak_det_likelihood_long_recs import peak_det_likelihood_long_recs
from .peak_det_local_search import peak_det_local_search
from .peak_det_matched_filter import peak_det_matched_filter
from .peak_det_matched_filter_pwr_env import peak_det_matched_filter_pwr_env
from .peak_det_matched_filter_robust import peak_det_matched_filter_robust
from .peak_det_matched_filter_segment import peak_det_matched_filter_segment
from .peak_det_modified_pan_tompkins import peak_det_modified_pan_tompkins
from .peak_det_pan_tompkins import peak_det_pan_tompkins
from .peak_det_refine_multilead import peak_det_refine_multilead
from .peak_det_reject_low_energy import peak_det_reject_low_energy
from .peak_det_simple import peak_det_simple
from .peak_det_top_local_maxima import peak_det_top_local_maxima
from .peak_det_two_stage_matched_filter import peak_det_two_stage_matched_filter

__all__ = [
    "peak_det_adaptive_hr",
    "peak_det_amp_threshold",
    "peak_det_gap_search",
    "peak_det_intermed",
    "peak_det_likelihood",
    "peak_det_likelihood_long_recs",
    "peak_det_local_search",
    "peak_det_matched_filter",
    "peak_det_matched_filter_pwr_env",
    "peak_det_matched_filter_robust",
    "peak_det_matched_filter_segment",
    "peak_det_modified_pan_tompkins",
    "peak_det_pan_tompkins",
    "peak_det_refine_multilead",
    "peak_det_reject_low_energy",
    "peak_det_simple",
    "peak_det_top_local_maxima",
    "peak_det_two_stage_matched_filter",
]
