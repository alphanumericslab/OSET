# oset.generic.linear_algebra: Python

Subspaces, matrix decompositions and dimension estimation.

Python subpackage `oset.generic.linear_algebra`; the MATLAB counterparts are in [matlab/tools/generic/linear_algebra/](../../../../../matlab/tools/generic/linear_algebra/).

```python
from oset.generic.linear_algebra import cartesian_spherical_transform
```

## Functions (11)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `cartesian_spherical_transform` | Transform between Cartesian and n-dimensional spherical coordinates | [x](../../../../../matlab/tools/generic/linear_algebra/cartesian_spherical_transform.m) | [cartesian_spherical_transform.py](../linear_algebra/cartesian_spherical_transform.py) | [nb](../../../../notebooks/generic/example_linear_algebra.ipynb) · [m](../../../../../matlab/examples/generic/example_linear_algebra.m) | numerical (<= 1e-12) | Reza Sameni |
| `column_subspace_angle` | Pairwise angles between the columns of two matrices, with summary statistics | [x](../../../../../matlab/tools/generic/linear_algebra/column_subspace_angle.m) | [column_subspace_angle.py](../linear_algebra/column_subspace_angle.py) | [nb](../../../../notebooks/generic/example_linear_algebra.ipynb) · [m](../../../../../matlab/examples/generic/example_linear_algebra.m) | numerical (<= 1e-12) | Reza Sameni |
| `dimension_estimation` | Estimate the signal subspace dimension of noisy multichannel data | [x](../../../../../matlab/tools/generic/linear_algebra/dimension_estimation.m) | [dimension_estimation.py](../linear_algebra/dimension_estimation.py) | [nb](../../../../notebooks/eeg/example_eog_removal.ipynb) · [m](../../../../../matlab/examples/eeg/example_eog_removal.m) | numerical (<= 1e-12) | Reza Sameni |
| `generalized_svd` | Generalized singular value decomposition with row and column metrics | [x](../../../../../matlab/tools/generic/linear_algebra/generalized_svd.m) | [generalized_svd.py](../linear_algebra/generalized_svd.py) | [nb](../../../../notebooks/generic/example_generalized_svd.ipynb) · [m](../../../../../matlab/examples/generic/example_generalized_svd.m) | numerical (<= 1e-12) | Reza Sameni |
| `gevd_spd` | Generalized eigenvalue decomposition of a symmetric-definite matrix pair, in descending order | [x](../../../../../matlab/tools/generic/linear_algebra/gevd_spd.m) | - | [m](../../../../../matlab/examples/generic/example_linear_algebra.m) | MATLAB only | Reza Sameni |
| `laplacian_eigenmap` | Laplacian eigenmap embedding of a set of positive definite matrices | [x](../../../../../matlab/tools/generic/linear_algebra/laplacian_eigenmap.m) | [laplacian_eigenmap.py](../linear_algebra/laplacian_eigenmap.py) | [nb](../../../../notebooks/ecg/example_laplacian_eigenmap.ipynb) · [m](../../../../../matlab/examples/ecg/example_laplacian_eigenmap.m) | numerical (<= 1e-12) | Reza Sameni |
| `polar_decomposition` | Polar decomposition of a square (complex) matrix | [x](../../../../../matlab/tools/generic/linear_algebra/polar_decomposition.m) | [polar_decomposition.py](../linear_algebra/polar_decomposition.py) | [nb](../../../../notebooks/generic/example_linear_algebra.ipynb) · [m](../../../../../matlab/examples/generic/example_linear_algebra.m) | numerical (<= 1e-12) | Reza Sameni |
| `random_mat_max_col_space_ang` | Random matrix pair with a bounded principal angle between their column subspaces | [x](../../../../../matlab/tools/generic/linear_algebra/random_mat_max_col_space_ang.m) | [random_mat_max_col_space_ang.py](../linear_algebra/random_mat_max_col_space_ang.py) | [nb](../../../../notebooks/generic/tutorial_linear_algebra.ipynb) · [m](../../../../../matlab/examples/modeling/example_ecg_gen_fetal_maternal_var_hr.m) | numerical (<= 1e-12) | Reza Sameni |
| `rotation_matrix_3d` | 3D rotation matrix from rotation angles around the x, y and z axes | [x](../../../../../matlab/tools/generic/linear_algebra/rotation_matrix_3d.m) | [rotation_matrix_3d.py](../linear_algebra/rotation_matrix_3d.py) | [nb](../../../../notebooks/modeling/example_ecg_gen_fetal_maternal.ipynb) · [m](../../../../../matlab/examples/modeling/example_ecg_gen_fetal_maternal.m) | numerical (<= 1e-12) | Reza Sameni |
| `subspace_mapping` | Diagonal scaling and orthogonal rotation that map one matrix onto another | [x](../../../../../matlab/tools/generic/linear_algebra/subspace_mapping.m) | [subspace_mapping.py](../linear_algebra/subspace_mapping.py) | [nb](../../../../notebooks/generic/example_subspace_mapping.ipynb) · [m](../../../../../matlab/examples/generic/example_subspace_mapping.m) | numerical (<= 1e-12) | Reza Sameni |
| `subspace_principal_angles` | Principal angles (cosines) and principal vectors between two column subspaces | [x](../../../../../matlab/tools/generic/linear_algebra/subspace_principal_angles.m) | [subspace_principal_angles.py](../linear_algebra/subspace_principal_angles.py) | [nb](../../../../notebooks/generic/example_linear_algebra.ipynb) · [m](../../../../../matlab/examples/generic/example_linear_algebra.m) | numerical (<= 1e-12) | Reza Sameni |

**Examples** links the first Python notebook (*nb*) and the first MATLAB example (*m*) that use the function; all of them are listed in the [function gallery](../../../../../docs/function-gallery.md).

*Generated by `devtools/folder_readmes.py` from the function headers and `devtools/function_index.csv`; do not edit by hand.*
