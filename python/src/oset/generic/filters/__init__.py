"""Filters by task: lowpass, bandpass and notch filters, Kalman and smoothness-prior filters, the extended Kalman filter and smoother of a state-space model, baseline wander removal, adaptive (LMS, RLS) and nonlinear (outlier, median, trimmed, saturation) filters (oset.generic.filters).

MATLAB counterparts: matlab/tools/generic/filters/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .adaptive_filter_lms import adaptive_filter_lms
from .adaptive_filter_lms_multi_lag import adaptive_filter_lms_multi_lag
from .adaptive_filter_rls import adaptive_filter_rls
from .arma_filter_kalman import arma_filter_kalman
from .baseline_filter import baseline_filter
from .baseline_knot_lines import baseline_knot_lines
from .baseline_sliding_window import baseline_sliding_window
from .baseline_sliding_window_twice import baseline_sliding_window_twice
from .bp_filter_complex_equiripple import bp_filter_complex_equiripple
from .bp_filter_complex_ma import bp_filter_complex_ma
from .bp_filter_complex_ma_alt import bp_filter_complex_ma_alt
from .bp_filter_complex_ma_fixed_tap import bp_filter_complex_ma_fixed_tap
from .bp_filter_dft import bp_filter_dft
from .bp_filter_dft_varlen import bp_filter_dft_varlen
from .bp_filter_dft_windowed import bp_filter_dft_windowed
from .butterworth_filter_zero_phase import butterworth_filter_zero_phase
from .common_mode_noise_canceller import common_mode_noise_canceller
from .equalizer_filter_design import equalizer_filter_design
from .freq_domain_equalizer import freq_domain_equalizer
from .lp_filter_kalman import lp_filter_kalman
from .lp_filter_zero_phase import lp_filter_zero_phase
from .lp_filter_zero_phase_2nd import lp_filter_zero_phase_2nd
from .notch_filter_cls import notch_filter_cls
from .notch_filter_iir import notch_filter_iir
from .notch_filter_kalman import notch_filter_kalman
from .notch_filter_kalman_adaptive import notch_filter_kalman_adaptive
from .notch_filter_kalman_ar import notch_filter_kalman_ar
from .notch_filter_sca import notch_filter_sca
from .outlier_filter import outlier_filter
from .outlier_filter_median import outlier_filter_median
from .saturation_tanh import saturation_tanh
from .sig_trend import sig_trend
from .smoothness_prior_filter_kalman import smoothness_prior_filter_kalman
from .smoothness_prior_filter_tikhonov import smoothness_prior_filter_tikhonov
from .state_space_filter_ekf import state_space_filter_ekf
from .tf_filter_kalman import tf_filter_kalman
from .trimmed_filter import trimmed_filter

__all__ = [
    "adaptive_filter_lms",
    "adaptive_filter_lms_multi_lag",
    "adaptive_filter_rls",
    "arma_filter_kalman",
    "baseline_filter",
    "baseline_knot_lines",
    "baseline_sliding_window",
    "baseline_sliding_window_twice",
    "bp_filter_complex_equiripple",
    "bp_filter_complex_ma",
    "bp_filter_complex_ma_alt",
    "bp_filter_complex_ma_fixed_tap",
    "bp_filter_dft",
    "bp_filter_dft_varlen",
    "bp_filter_dft_windowed",
    "butterworth_filter_zero_phase",
    "common_mode_noise_canceller",
    "equalizer_filter_design",
    "freq_domain_equalizer",
    "lp_filter_kalman",
    "lp_filter_zero_phase",
    "lp_filter_zero_phase_2nd",
    "notch_filter_cls",
    "notch_filter_iir",
    "notch_filter_kalman",
    "notch_filter_kalman_adaptive",
    "notch_filter_kalman_ar",
    "notch_filter_sca",
    "outlier_filter",
    "outlier_filter_median",
    "saturation_tanh",
    "sig_trend",
    "smoothness_prior_filter_kalman",
    "smoothness_prior_filter_tikhonov",
    "state_space_filter_ekf",
    "tf_filter_kalman",
    "trimmed_filter",
]
