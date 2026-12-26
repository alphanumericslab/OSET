"""ECG modeling: sum-of-Gaussians (GMM) beat fitting, Gaussian kernel fitting, synthetic ECG and VCG generation (dynamical and Gaussian-mixture models), VCG construction from ECG leads and the electrode-to-lead matrix of the standard ECG (oset.ecg.modeling).

MATLAB counterparts: matlab/tools/ecg/modeling/. The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ecg_beat_fitter_gmm import ecg_beat_fitter_gmm
from .ecg_beat_fitter_gmm_auto import ecg_beat_fitter_gmm_auto
from .ecg_beat_fitter_gmm_auto_segments import ecg_beat_fitter_gmm_auto_segments
from .ecg_beat_fitter_gmm_gui import ecg_beat_fitter_gmm_gui
from .ecg_beat_fitter_gmm_optimize import ecg_beat_fitter_gmm_optimize
from .ecg_electrode_to_lead_matrix import ecg_electrode_to_lead_matrix
from .ecg_gen_from_phase import ecg_gen_from_phase
from .ecg_gen_gmm import ecg_gen_gmm
from .ecg_gen_inv_t_wave import ecg_gen_inv_t_wave
from .ecg_gen_rr_tachogram import ecg_gen_rr_tachogram
from .ecg_gen_stochastic import ecg_gen_stochastic
from .ecg_gen_twa import ecg_gen_twa
from .ecg_gen_warping import ecg_gen_warping
from .findknots import findknots
from .gaus_fit import gaus_fit
from .gaus_fit_log_poly import gaus_fit_log_poly
from .gaus_grad import gaus_grad
from .gaus_val import gaus_val
from .gaussian_mixture_model import gaussian_mixture_model
from .vcg_construction import vcg_construction
from .vcg_gen_abnormal import vcg_gen_abnormal
from .vcg_gen_direct_sum import vcg_gen_direct_sum
from .vcg_gen_state_space import vcg_gen_state_space
from .vcg_gen_stochastic import vcg_gen_stochastic
from .vcg_gen_var_hr import vcg_gen_var_hr

__all__ = [
    "ecg_beat_fitter_gmm",
    "ecg_beat_fitter_gmm_auto",
    "ecg_beat_fitter_gmm_auto_segments",
    "ecg_beat_fitter_gmm_gui",
    "ecg_beat_fitter_gmm_optimize",
    "ecg_electrode_to_lead_matrix",
    "ecg_gen_from_phase",
    "ecg_gen_gmm",
    "ecg_gen_inv_t_wave",
    "ecg_gen_rr_tachogram",
    "ecg_gen_stochastic",
    "ecg_gen_twa",
    "ecg_gen_warping",
    "findknots",
    "gaus_fit",
    "gaus_fit_log_poly",
    "gaus_grad",
    "gaus_val",
    "gaussian_mixture_model",
    "vcg_construction",
    "vcg_gen_abnormal",
    "vcg_gen_direct_sum",
    "vcg_gen_state_space",
    "vcg_gen_stochastic",
    "vcg_gen_var_hr",
]
