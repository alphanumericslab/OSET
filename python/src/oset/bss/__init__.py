"""Blind and semi-blind source separation (oset.bss).

Subpackages:

    ica            Independent component analysis (JADE, EASI) and multidimensional ICA projectors
    periodic       Periodic component analysis (PiCA), AMUSE and SOBI
    deflation      Deflation by periodic component analysis and denoising
    spectral       Spectral component analysis (SCA)
    nonstationary  Nonstationary component analysis (NSCA)
    similarity     Similarity of source components and their one-to-one matching, to match the components of two separations

Every function is also available directly in oset.bss (e.g. oset.bss.pica).
MATLAB counterparts: matlab/tools/bss/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from . import deflation, ica, nonstationary, periodic, similarity, spectral
from .deflation import (
    deflation_pica_den_kf,
    deflation_pica_den_wden,
)
from .ica import (
    easi,
    jade_r,
    mica_projectors,
)
from .nonstationary import (
    nonstationary_component_analysis,
    nsca,
    sca_nsca,
)
from .periodic import (
    amuse,
    calculate_time_lags,
    periodic_component_analysis,
    pica,
    pica_matrices,
    pica_matrices_double_peaks,
    sobi,
)
from .similarity import (
    component_matching_greedy,
    similarity_autocorr_spectral,
    similarity_mutual_importance,
    similarity_sync_avg_cov,
)
from .spectral import (
    sca_bp,
    sca_dft,
    sca_ma,
    spectral_component_analysis_bp,
    spectral_component_analysis_dft,
    spectral_component_analysis_ma,
)

__all__ = [
    "amuse",
    "calculate_time_lags",
    "component_matching_greedy",
    "deflation",
    "deflation_pica_den_kf",
    "deflation_pica_den_wden",
    "easi",
    "ica",
    "jade_r",
    "mica_projectors",
    "nonstationary",
    "nonstationary_component_analysis",
    "nsca",
    "periodic",
    "periodic_component_analysis",
    "pica",
    "pica_matrices",
    "pica_matrices_double_peaks",
    "sca_bp",
    "sca_dft",
    "sca_ma",
    "sca_nsca",
    "similarity",
    "similarity_autocorr_spectral",
    "similarity_mutual_importance",
    "similarity_sync_avg_cov",
    "sobi",
    "spectral",
    "spectral_component_analysis_bp",
    "spectral_component_analysis_dft",
    "spectral_component_analysis_ma",
]
