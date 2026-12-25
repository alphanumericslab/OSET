"""Signal and system modeling: time-varying AR models (Kalman), innovations filter design and polynomial fitting (oset.generic.modeling).

MATLAB counterparts: matlab/tools/generic/modeling/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .polynomial_fit import polynomial_fit
from .spatio_temp_innovs_flt_designer import spatio_temp_innovs_flt_designer
from .tvar_identify_kalman import tvar_identify_kalman
from .tvar_identify_kalman_adaptive import tvar_identify_kalman_adaptive

__all__ = [
    "polynomial_fit",
    "spatio_temp_innovs_flt_designer",
    "tvar_identify_kalman",
    "tvar_identify_kalman_adaptive",
]
