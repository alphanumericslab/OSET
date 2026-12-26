"""Items 154, 160 and 162 of the 2026-12-22 review round (MATLAB twin: matlab/tests/unit/test_t3_items_154_160_162.m).

- 154: the VCG window measures read any vector (1-D, 1 x n or n x 1) as one lead, as MATLAB; a matrix stays leads x
  samples (never transposed). Python read a k x 1 array as k leads of one sample.
- 160: st_segment_shape's coved needs a J elevation of at least coved_min_elev_uV (with 200 uV: Brugada type 1,
  'coved ST-segment elevation >= 2 mm', Antzelevitch et al. 2016, p. 3; since 5.1.0 the default is the 50 uV of
  brugada_min_elev_uV and 200 is an option); the saddle-back keeps brugada_min_elev_uV (50 uV).
- 162: ecg_morphology_qrs_12lead's R_notched_or_slurred is a notched or slurred R of any width; it was the same as
  R_broad_notched_slurred.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest
from _ecg_12lead_inputs import LEADS, inputs

from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.features.vcg_at import vcg_at
from oset.ecg.features.vcg_max_vector import vcg_max_vector
from oset.ecg.features.vcg_mean_spatial_velocity import vcg_mean_spatial_velocity
from oset.ecg.features.vcg_mean_vector import vcg_mean_vector
from oset.ecg.features.vcg_spatial_velocity import vcg_spatial_velocity
from oset.ecg.morphology import ecg_morphology_qrs_12lead
from oset.ecg.morphology.st_segment_shape import st_segment_shape

FS_VCG = 250.0              # Hz
LOOP = [1.0, 2.0, 3.0]      # one lead of three samples (amplitude unit of the loop)


# ---- item 154 ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("shape", [(3,), (1, 3), (3, 1)])
def test_154_any_vector_is_one_lead(shape):
    """A k x 1 loop is one lead of k samples (MATLAB vcg_mean_vector([1;2;3], 1, 3) = 2), as 1-D and 1 x n."""
    v = np.reshape(LOOP, shape)
    np.testing.assert_allclose(vcg_mean_vector(v, 0, 2), [2.0])
    np.testing.assert_allclose(vcg_mean_vector(v, 0, 0), [1.0])
    np.testing.assert_allclose(vcg_at(v, 1.5), [2.5])
    k, m = vcg_max_vector(v, 0, 2)
    assert k == 2 and np.allclose(m, [3.0])
    assert vcg_mean_spatial_velocity(v, FS_VCG, 0, 2) == pytest.approx(250.0)
    np.testing.assert_allclose(vcg_spatial_velocity(v, FS_VCG), [250.0, 250.0, 250.0])


def test_154_matrix_untouched():
    """A 3 x n loop is read as leads x samples, as before (no transposition of a 3 x 3 or n x 3 matrix)."""
    vcg = np.array([[0.0, 2.0, 4.0, 6.0], [1.0, 1.0, 3.0, 3.0], [0.0, -1.0, -2.0, -3.0]])
    np.testing.assert_allclose(vcg_at(vcg, 1.25), [2.5, 1.5, -1.25])
    np.testing.assert_allclose(vcg_mean_vector(vcg, 0, 3), [3.0, 2.0, -1.5])
    sq = np.arange(9.0).reshape(3, 3)
    np.testing.assert_allclose(vcg_at(sq, 1.0), sq[:, 1])
    np.testing.assert_allclose(vcg_at(vcg.T, 1.0), vcg.T[:, 1])       # 4 x 3: four leads of three samples


# ---- item 160 ---------------------------------------------------------------------------------------------------

FS_ST = 500.0               # Hz
N_ST = 400                  # samples of the beat
J_ST = 100                  # J point, 0-based sample (MATLAB 101)
TP_ST = 200                 # T peak, 0-based sample (MATLAB 201)
T_UV = -300.0               # uV: the negative T peak of a coved ST
DOME_POWER = 3.0            # unitless: 1 - u^3 stays high, then falls (a convex, 'domed' ST)


def _coved_beat(j_uv):
    """A beat whose ST falls from `j_uv` at J (held before J) to T_UV at the T peak along a convex dome."""
    u = np.clip((np.arange(N_ST) - J_ST) / (TP_ST - J_ST), 0.0, 1.0)
    return T_UV + (j_uv - T_UV) * (1.0 - u ** DOME_POWER)


def _brugada(x, params=None):
    return st_segment_shape(x, FS_ST, J_ST, params, t_peak=TP_ST)["brugada"]


def test_160_coved_needs_200_uv():
    # Item 160 with the 5.1.0 decision: the 200 uV type 1 floor is an option of the shape (coved_min_elev_uV = 200,
    # the 5.0.0 default); by default the coved shape takes the 50 uV floor of brugada_min_elev_uV
    low_j_uv, high_j_uv = 120.0, 250.0           # uV: between the type 2 and type 1 floors; above type 1
    type1 = {"coved_min_elev_uV": 200.0}
    assert _brugada(_coved_beat(low_j_uv), type1) == "other"
    assert _brugada(_coved_beat(high_j_uv), type1) == "coved"
    assert _brugada(_coved_beat(low_j_uv)) == "coved"
    assert _brugada(_coved_beat(low_j_uv), {"coved_min_elev_uV": 50.0}) == "coved"


def test_160_saddleback_keeps_its_floor():
    j_uv, trough_uv, t_uv = 120.0, 70.0, 300.0   # uV: J, the elevated trough, the positive T peak
    dip = 40                                     # samples from J to the trough
    m = np.arange(N_ST) - J_ST
    x = np.interp(m, [0, dip, TP_ST - J_ST], [j_uv, trough_uv, t_uv])
    assert _brugada(x) == "saddleback"


# ---- item 162 ---------------------------------------------------------------------------------------------------

@pytest.mark.filterwarnings("ignore:the fusion's calibration")
def test_162_r_notched_or_slurred_any_width():
    """ecg_0007 (10 s): narrow notched R waves in I, III and aVL; aVR's is broad as well."""
    x, fs = inputs("ecg_0007_10s")
    q = ecg_morphology_qrs_12lead(ecg_delineate_12lead(x, fs, list(LEADS)), fs)
    ns, broad_ns, broad = (dict(zip(q["leads"], q[k])) for k in
                           ("R_notched_or_slurred", "R_broad_notched_slurred", "broad_r"))
    assert [ld for ld in LEADS if ns[ld]] == ["I", "III", "aVR", "aVL"]
    assert [ld for ld in LEADS if broad_ns[ld]] == ["aVR"]
    for ld in LEADS:
        assert broad_ns[ld] == (broad[ld] and ns[ld])
