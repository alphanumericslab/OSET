"""Similarity of source components and their one-to-one matching, to match the components of two separations (oset.bss.similarity).

MATLAB counterparts: matlab/tools/bss/similarity/ (same names). The functions are also available as
oset.bss.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .component_matching_greedy import component_matching_greedy
from .similarity_autocorr_spectral import similarity_autocorr_spectral
from .similarity_mutual_importance import similarity_mutual_importance
from .similarity_sync_avg_cov import similarity_sync_avg_cov

__all__ = [
    "component_matching_greedy",
    "similarity_autocorr_spectral",
    "similarity_mutual_importance",
    "similarity_sync_avg_cov",
]
