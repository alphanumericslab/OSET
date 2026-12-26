"""Unit tests of ecg_electrode_to_lead_matrix: the lead definitions (Einthoven, Goldberger, Wilson), the lead
subsets, the pseudo-inverse, and, on the 12-lead sample record ecg_0006, the consistency of the recorded leads with
the matrix and the known effects of a simulated right arm / left arm electrode swap. Mirrored by
matlab/tests/unit/test_ecg_electrode_to_lead_matrix.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from oset.ecg.modeling import ecg_electrode_to_lead_matrix

pytestmark = pytest.mark.unit


def test_lead_definitions():
    A, Ai = ecg_electrode_to_lead_matrix()
    assert A.shape == (12, 9) and Ai.shape == (9, 12)
    assert np.allclose(A.sum(axis=1), 0) and np.linalg.matrix_rank(A) == 8
    assert np.allclose(A[1], A[0] + A[2])  # Einthoven: II = I + III
    assert np.allclose(A[3:6].sum(axis=0), 0)  # Goldberger: aVR + aVL + aVF = 0
    e = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0])  # RA, LA, LL, V1-V6
    wct = 7 / 3
    assert np.allclose(A @ e, [1, 3, 2, 1 - 3, 2 - 2.5, 4 - 1.5, 8 - wct, 16 - wct, 32 - wct, 64 - wct, 128 - wct,
                               256 - wct])


def test_subsets_and_pseudo_inverse():
    A = ecg_electrode_to_lead_matrix(12)[0]
    for n, rows in ((2, [0, 1]), (3, [0, 1, 2]), (6, range(6)), (8, [0, 1, *range(6, 12)])):
        B, Bi = ecg_electrode_to_lead_matrix(n)
        assert np.array_equal(B, A[list(rows), :B.shape[1]]) and np.allclose(Bi, np.linalg.pinv(B))
        # the leads give the electrode potentials relative to their average
        e = np.random.default_rng(n).standard_normal((B.shape[1], 5))
        assert np.allclose(Bi @ B @ e, e - e.mean(axis=0))


def test_bad_input():
    for n in (1, 4, 15, 12.5, "12"):
        with pytest.raises(ValueError, match="num_leads must be 2, 3, 6, 8 or 12"):
            ecg_electrode_to_lead_matrix(n)


def test_real_record_and_simulated_swap():
    rec = sio.loadmat(Path(__file__).resolve().parents[3] / "datasets" / "sample-data" / "ecg_0006.mat")
    ecg = rec["data"].astype(float)  # I, II, III, aVR, aVL, aVF, V1-V6 (ADC units)
    A, Ai = ecg_electrode_to_lead_matrix(12)
    # the recorded leads are in the range of A, up to the rounding of the stored integer samples
    electrodes = Ai @ ecg
    assert np.max(np.abs(A @ electrodes - ecg)) <= 2.0
    # right arm / left arm swap: I is inverted, II and III and aVR and aVL are exchanged, aVF and V1-V6 are kept
    swapped = A @ electrodes[[1, 0, 2, 3, 4, 5, 6, 7, 8]]
    clean = A @ electrodes
    assert np.allclose(swapped[0], -clean[0]) and np.allclose(swapped[[1, 2]], clean[[2, 1]])
    assert np.allclose(swapped[[3, 4]], clean[[4, 3]]) and np.allclose(swapped[5:], clean[5:])
    # the eight independent leads rebuild the twelve
    A8, A8i = ecg_electrode_to_lead_matrix(8)
    assert np.allclose(A @ (A8i @ clean[[0, 1, 6, 7, 8, 9, 10, 11]]), clean)
