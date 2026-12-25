"""Subspaces, matrix decompositions and dimension estimation (oset.generic.linear_algebra).

MATLAB counterparts: matlab/tools/generic/linear_algebra/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .cartesian_spherical_transform import cartesian_spherical_transform
from .column_subspace_angle import column_subspace_angle
from .dimension_estimation import dimension_estimation
from .generalized_svd import generalized_svd
from .laplacian_eigenmap import laplacian_eigenmap
from .polar_decomposition import polar_decomposition
from .random_mat_max_col_space_ang import random_mat_max_col_space_ang
from .rotation_matrix_3d import rotation_matrix_3d
from .subspace_mapping import subspace_mapping
from .subspace_principal_angles import subspace_principal_angles

__all__ = [
    "cartesian_spherical_transform",
    "column_subspace_angle",
    "dimension_estimation",
    "generalized_svd",
    "laplacian_eigenmap",
    "polar_decomposition",
    "random_mat_max_col_space_ang",
    "rotation_matrix_3d",
    "subspace_mapping",
    "subspace_principal_angles",
]
