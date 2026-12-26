"""ECG features (intervals, amplitudes, areas, slopes, reference levels, wave labels, QT correction, axes, polarity, HRV and heart rate fragmentation, SNR, SVD) and feature-extraction runners (oset.ecg.features).

MATLAB counterparts: matlab/tools/ecg/features/. The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ecg_amp_to_int_ratio_features import ecg_amp_to_int_ratio_features
from .ecg_angle_features import ecg_angle_features
from .ecg_angles import ecg_angles
from .ecg_area_amp_features import ecg_area_amp_features
from .ecg_axis_angle import ecg_axis_angle
from .ecg_features_12lead import ecg_features_12lead
from .ecg_features_phase_domain import ecg_features_phase_domain
from .ecg_features_time_domain import ecg_features_time_domain
from .ecg_fiducials_avg_amp import ecg_fiducials_avg_amp
from .ecg_frontal_axis import ecg_frontal_axis
from .ecg_hjorth_features import ecg_hjorth_features
from .ecg_hrv_features import ecg_hrv_features
from .ecg_mean_phase_beat import ecg_mean_phase_beat
from .ecg_polarity import ecg_polarity
from .ecg_qrs_wave_labels import ecg_qrs_wave_labels
from .ecg_reference_level import ecg_reference_level
from .ecg_snr_features import ecg_snr_features
from .ecg_svd_features import ecg_svd_features
from .ecg_time_intervals_features import ecg_time_intervals_features
from .ecg_wave_amplitude import ecg_wave_amplitude
from .ecg_wave_area import ecg_wave_area
from .ecg_wave_peaks import ecg_wave_peaks
from .ecg_wave_point import ecg_wave_point
from .ecg_wave_slope import ecg_wave_slope
from .ecg_wave_timing import ecg_wave_timing
from .extract_ecg_features import extract_ecg_features
from .extract_ecg_features_leadwise import extract_ecg_features_leadwise
from .extract_ecg_features_multileads import extract_ecg_features_multileads
from .heart_rate_fragmentation import heart_rate_fragmentation
from .heart_rate_variability import heart_rate_variability
from .hrf import hrf
from .hrv import hrv
from .load_and_preprocess_ecg import load_and_preprocess_ecg
from .preprocess_ecg_leads_for_leadwise_features import preprocess_ecg_leads_for_leadwise_features
from .preprocess_for_ecg_angle_features import preprocess_for_ecg_angle_features
from .qt_correction import qt_correction
from .st_level_model import st_level_model
from .t_wave_alternans_index import t_wave_alternans_index
from .vcg_at import vcg_at
from .vcg_loop_alignment import vcg_loop_alignment
from .vcg_magnitude import vcg_magnitude
from .vcg_max_vector import vcg_max_vector
from .vcg_mean_spatial_velocity import vcg_mean_spatial_velocity
from .vcg_mean_vector import vcg_mean_vector
from .vcg_plane_angle import vcg_plane_angle
from .vcg_rotation_index import vcg_rotation_index
from .vcg_spatial_velocity import vcg_spatial_velocity

__all__ = [
    "ecg_amp_to_int_ratio_features",
    "ecg_angle_features",
    "ecg_angles",
    "ecg_area_amp_features",
    "ecg_axis_angle",
    "ecg_features_12lead",
    "ecg_features_phase_domain",
    "ecg_features_time_domain",
    "ecg_fiducials_avg_amp",
    "ecg_frontal_axis",
    "ecg_hjorth_features",
    "ecg_hrv_features",
    "ecg_mean_phase_beat",
    "ecg_polarity",
    "ecg_qrs_wave_labels",
    "ecg_reference_level",
    "ecg_snr_features",
    "ecg_svd_features",
    "ecg_time_intervals_features",
    "ecg_wave_amplitude",
    "ecg_wave_area",
    "ecg_wave_peaks",
    "ecg_wave_point",
    "ecg_wave_slope",
    "ecg_wave_timing",
    "extract_ecg_features",
    "extract_ecg_features_leadwise",
    "extract_ecg_features_multileads",
    "heart_rate_fragmentation",
    "heart_rate_variability",
    "hrf",
    "hrv",
    "load_and_preprocess_ecg",
    "preprocess_ecg_leads_for_leadwise_features",
    "preprocess_for_ecg_angle_features",
    "qt_correction",
    "st_level_model",
    "t_wave_alternans_index",
    "vcg_at",
    "vcg_loop_alignment",
    "vcg_magnitude",
    "vcg_max_vector",
    "vcg_mean_spatial_velocity",
    "vcg_mean_vector",
    "vcg_plane_angle",
    "vcg_rotation_index",
    "vcg_spatial_velocity",
]

# deprecated: the earlier OSET implementation of the heart rate fragmentation indexes, kept so that
# earlier results can be reproduced; it warns (DeprecationWarning) and computes as before. Use hrf.
from ._deprecated import heart_rate_fragmentation0 as heart_rate_fragmentation0
