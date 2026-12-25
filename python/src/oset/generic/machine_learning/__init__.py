"""Statistical learning: hidden Markov models (LSIM/CHMM training and decoding), Gaussian mixture densities, Markov chains and fuzzy c-means clustering (oset.generic.machine_learning).

MATLAB counterparts: matlab/tools/generic/machine_learning/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .amp_seq_to_stm import amp_seq_to_stm
from .chmm_cartesian_product import chmm_cartesian_product
from .em_lsim import em_lsim
from .fuzzy_c_means import fuzzy_c_means
from .gmm_pdf import gmm_pdf
from .gmm_pdf_fast import gmm_pdf_fast
from .im_para_eqhmm import im_para_eqhmm
from .markov_model_next_state_gen import markov_model_next_state_gen
from .viterbi_chmm import viterbi_chmm

__all__ = [
    "amp_seq_to_stm",
    "chmm_cartesian_product",
    "em_lsim",
    "fuzzy_c_means",
    "gmm_pdf",
    "gmm_pdf_fast",
    "im_para_eqhmm",
    "markov_model_next_state_gen",
    "viterbi_chmm",
]
