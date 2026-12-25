"""ECG denoising: Gaussian processes, smoothness priors, Kalman filters, LTI smoothers and wavelets (oset.ecg.denoising).

MATLAB counterparts: matlab/tools/ecg/denoising/. The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ecg_den_ekf_smoother import ecg_den_ekf_smoother
from .ecg_den_lti_smoother import ecg_den_lti_smoother
from .ecg_den_phase_domain_gp import ecg_den_phase_domain_gp
from .ecg_den_seg_wise_smoother import ecg_den_seg_wise_smoother
from .ecg_den_seg_wise_smoother_adaptive import ecg_den_seg_wise_smoother_adaptive
from .ecg_den_seg_wise_smoother_filtfilt import ecg_den_seg_wise_smoother_filtfilt
from .ecg_den_smoothness_priors_kf import ecg_den_smoothness_priors_kf
from .ecg_den_time_domain_gp import ecg_den_time_domain_gp
from .ecg_den_wavelet import ecg_den_wavelet
from .ecg_prefilter_diagnostic import ecg_prefilter_diagnostic
from .optimal_smoothness_factor import optimal_smoothness_factor

__all__ = [
    "ecg_den_ekf_smoother",
    "ecg_den_lti_smoother",
    "ecg_den_phase_domain_gp",
    "ecg_den_seg_wise_smoother",
    "ecg_den_seg_wise_smoother_adaptive",
    "ecg_den_seg_wise_smoother_filtfilt",
    "ecg_den_smoothness_priors_kf",
    "ecg_den_time_domain_gp",
    "ecg_den_wavelet",
    "ecg_prefilter_diagnostic",
    "optimal_smoothness_factor",
]
