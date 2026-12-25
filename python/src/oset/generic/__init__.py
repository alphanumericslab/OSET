"""General-purpose signal processing (oset.generic).

Subpackages:

    filters           Filters by task: lowpass, bandpass and notch filters, Kalman and smoothness-prior filters, baseline wander removal, adaptive (LMS, RLS) and nonlinear (outlier, median, trimmed, saturation) filters
    modeling          Signal and system modeling: time-varying AR models (Kalman), innovations filter design and polynomial fitting
    time_frequency    Time-frequency analysis: instantaneous frequency, correlation and signal parameters, relative spectral power
    events            Synchronous events (beats, trials): stacking, robust weighted averaging, cancellation and SNR
    statistics        Descriptive statistics: skewness and percentile-trimmed mean; BLUE fusion of several estimates
    machine_learning  Statistical learning: hidden Markov models (LSIM/CHMM training and decoding), Gaussian mixture densities, Markov chains and fuzzy c-means clustering
    linear_algebra    Subspaces, matrix decompositions and dimension estimation
    resampling        Resampling and time warping
    noise             Noise generation (white, colored and real biosignal noise)
    quantization      Quantization: data scaling, saturation and quantization, approximate quantizer, binary representation and rounding
    random            Random numbers: the seed of OSET's MATLAB-compatible random generator

Every function is also available directly in oset.generic (e.g. oset.generic.lp_filter_zero_phase).
MATLAB counterparts: matlab/tools/generic/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from . import (
    events,
    filters,
    linear_algebra,
    machine_learning,
    modeling,
    noise,
    quantization,
    random,
    resampling,
    statistics,
    time_frequency,
)
from .events import (
    event_canceller,
    event_snr,
    event_stacker,
    robust_weighted_average,
)
from .filters import (
    adaptive_filter_lms,
    adaptive_filter_lms_multi_lag,
    adaptive_filter_rls,
    arma_filter_kalman,
    baseline_filter,
    baseline_knot_lines,
    baseline_sliding_window,
    baseline_sliding_window_twice,
    bp_filter_complex_equiripple,
    bp_filter_complex_ma,
    bp_filter_complex_ma_alt,
    bp_filter_complex_ma_fixed_tap,
    bp_filter_dft,
    bp_filter_dft_varlen,
    bp_filter_dft_windowed,
    butterworth_filter_zero_phase,
    common_mode_noise_canceller,
    equalizer_filter_design,
    freq_domain_equalizer,
    lp_filter_kalman,
    lp_filter_zero_phase,
    lp_filter_zero_phase_2nd,
    notch_filter_cls,
    notch_filter_iir,
    notch_filter_kalman,
    notch_filter_kalman_adaptive,
    notch_filter_kalman_ar,
    notch_filter_sca,
    outlier_filter,
    outlier_filter_median,
    saturation_tanh,
    sig_trend,
    smoothness_prior_filter_kalman,
    smoothness_prior_filter_tikhonov,
    tf_filter_kalman,
    trimmed_filter,
)
from .linear_algebra import (
    cartesian_spherical_transform,
    column_subspace_angle,
    dimension_estimation,
    generalized_svd,
    laplacian_eigenmap,
    polar_decomposition,
    random_mat_max_col_space_ang,
    rotation_matrix_3d,
    subspace_mapping,
    subspace_principal_angles,
)
from .machine_learning import (
    amp_seq_to_stm,
    chmm_cartesian_product,
    em_lsim,
    fuzzy_c_means,
    gmm_pdf,
    gmm_pdf_fast,
    im_para_eqhmm,
    markov_model_next_state_gen,
    viterbi_chmm,
)
from .modeling import (
    polynomial_fit,
    spatio_temp_innovs_flt_designer,
    tvar_identify_kalman,
    tvar_identify_kalman_adaptive,
)
from .noise import (
    biosignal_noise_gen,
    colored_noise_gen,
)
from .quantization import (
    approximate_quantizer,
    data_scaling_quantization,
    double_to_binary,
    mround,
)
from .random import rng
from .resampling import (
    linear_warp,
    polyphase_decimate_causal,
    warping_transform,
)
from .statistics import (
    fusion_blue,
    fusion_blue_fit,
    fusion_blue_load,
    masked_lag_correlation,
    mean_percentile,
    skew,
)
from .time_frequency import (
    ifm_correlator,
    instantaneous_correlation,
    instantaneous_signal_params,
    relative_spectral_power,
)

__all__ = [
    "adaptive_filter_lms",
    "adaptive_filter_lms_multi_lag",
    "adaptive_filter_rls",
    "amp_seq_to_stm",
    "approximate_quantizer",
    "arma_filter_kalman",
    "baseline_filter",
    "baseline_knot_lines",
    "baseline_sliding_window",
    "baseline_sliding_window_twice",
    "biosignal_noise_gen",
    "bp_filter_complex_equiripple",
    "bp_filter_complex_ma",
    "bp_filter_complex_ma_alt",
    "bp_filter_complex_ma_fixed_tap",
    "bp_filter_dft",
    "bp_filter_dft_varlen",
    "bp_filter_dft_windowed",
    "butterworth_filter_zero_phase",
    "cartesian_spherical_transform",
    "chmm_cartesian_product",
    "colored_noise_gen",
    "column_subspace_angle",
    "common_mode_noise_canceller",
    "data_scaling_quantization",
    "dimension_estimation",
    "double_to_binary",
    "em_lsim",
    "equalizer_filter_design",
    "event_canceller",
    "event_snr",
    "event_stacker",
    "events",
    "filters",
    "freq_domain_equalizer",
    "fusion_blue",
    "fusion_blue_fit",
    "fusion_blue_load",
    "fuzzy_c_means",
    "generalized_svd",
    "gmm_pdf",
    "gmm_pdf_fast",
    "ifm_correlator",
    "im_para_eqhmm",
    "instantaneous_correlation",
    "instantaneous_signal_params",
    "laplacian_eigenmap",
    "linear_algebra",
    "linear_warp",
    "lp_filter_kalman",
    "lp_filter_zero_phase",
    "lp_filter_zero_phase_2nd",
    "machine_learning",
    "markov_model_next_state_gen",
    "masked_lag_correlation",
    "mean_percentile",
    "modeling",
    "mround",
    "noise",
    "notch_filter_cls",
    "notch_filter_iir",
    "notch_filter_kalman",
    "notch_filter_kalman_adaptive",
    "notch_filter_kalman_ar",
    "notch_filter_sca",
    "outlier_filter",
    "outlier_filter_median",
    "polar_decomposition",
    "polynomial_fit",
    "polyphase_decimate_causal",
    "quantization",
    "random",
    "random_mat_max_col_space_ang",
    "relative_spectral_power",
    "resampling",
    "rng",
    "robust_weighted_average",
    "rotation_matrix_3d",
    "saturation_tanh",
    "sig_trend",
    "skew",
    "smoothness_prior_filter_kalman",
    "smoothness_prior_filter_tikhonov",
    "spatio_temp_innovs_flt_designer",
    "statistics",
    "subspace_mapping",
    "subspace_principal_angles",
    "tf_filter_kalman",
    "time_frequency",
    "trimmed_filter",
    "tvar_identify_kalman",
    "tvar_identify_kalman_adaptive",
    "viterbi_chmm",
    "warping_transform",
]
