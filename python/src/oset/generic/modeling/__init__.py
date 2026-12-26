"""Signal and system modeling: time-varying AR models (Kalman), sliding-window linear dynamics and AR modal analysis, state-space model identification by expectation-maximization, sliding exponential fits, innovations filter design and polynomial fitting (oset.generic.modeling).

MATLAB counterparts: matlab/tools/generic/modeling/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .exponential_fit_sliding import exponential_fit_sliding
from .linear_dynamics_identify_ls import linear_dynamics_identify_ls
from .modal_analysis_ar import modal_analysis_ar
from .polynomial_fit import polynomial_fit
from .spatio_temp_innovs_flt_designer import spatio_temp_innovs_flt_designer
from .state_space_identify_em import state_space_identify_em
from .tvar_identify_kalman import tvar_identify_kalman
from .tvar_identify_kalman_adaptive import tvar_identify_kalman_adaptive

__all__ = [
    "exponential_fit_sliding",
    "linear_dynamics_identify_ls",
    "modal_analysis_ar",
    "polynomial_fit",
    "spatio_temp_innovs_flt_designer",
    "state_space_identify_em",
    "tvar_identify_kalman",
    "tvar_identify_kalman_adaptive",
]
