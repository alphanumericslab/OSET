"""Regression tests of the v5.1.0 RS complex of rs_interval (ecg-diagnosis review F6): by default the definition of
Brugada et al. 1991 (doi:10.1161/01.CIR.83.5.1649: 'Complexes with QR, QRS, QS, monophasic R, or rSR morphology
are not considered RS complexes'; 'The interval from the onset of the R wave to the deepest part of the S wave'),
the 5.0.0 behavior as rs_definition "any_r_then_s", and the same two readings in QRS_bizarre of
ecg_morphology_qrs_12lead (bizarre_rs_definition; the longest RS interval of V1-V6 against 100 ms). The complexes are
synthetic sums of Gaussian waves split by qrs_wave_segments. Mirrored by matlab/tests/unit/test_v510_rs_interval.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.morphology import ecg_morphology_qrs_12lead, qrs_wave_segments, rs_interval

pytestmark = pytest.mark.unit

FS = 500.0          # Hz
N = 300             # samples of a beat
ON, OFF = 100, 160  # QRS onset and offset (0-based samples)

# Synthetic complexes: (amplitude uV, center sample, width samples) of each Gaussian wave, and the expected labels
COMPLEXES = {
    "RS": ([(900, 115, 4), (-700, 132, 4)], ["R", "S"]),
    "rS": ([(150, 112, 3), (-900, 128, 5)], ["R", "S"]),
    "qRS": ([(-150, 110, 3), (900, 122, 4), (-500, 136, 4)], ["Q", "R", "S"]),
    "QR": ([(-400, 112, 4), (900, 128, 4)], ["Q", "R"]),
    "QS": ([(-900, 128, 8)], ["QS"]),
    "R": ([(900, 128, 6)], ["R"]),
    "rSR'": ([(200, 110, 3), (-500, 122, 4), (800, 138, 4)], ["R", "S", "R'"]),
}
# name: RS complex by "brugada", by "any_r_then_s" (the 5.0.0 behavior)
EXPECTED = {"RS": (True, True), "rS": (True, True), "qRS": (False, True), "QR": (False, False),
            "QS": (False, False), "R": (False, False), "rSR'": (False, True)}


def _gauss(waves):
    # Sum of Gaussian waves (amplitude uV, center sample, width samples)
    k = np.arange(N)
    return sum(a * np.exp(-0.5 * ((k - mu) / sd) ** 2) for a, mu, sd in waves)


def _beat(name):
    return _gauss(COMPLEXES[name][0])


def _waves(name):
    waves = qrs_wave_segments(_beat(name), FS, ON, OFF)["waves"]
    assert [w["name"] for w in waves] == COMPLEXES[name][1]     # the labels of the 12-lead QRS morphology
    return waves


def _s_ms(waves):
    # QRS onset to the nadir of the first S wave (ms)
    s = next(w for w in waves if w["name"] == "S")
    return 1000.0 * (s["peak"] - ON) / FS


@pytest.mark.parametrize("name", list(COMPLEXES))
def test_rs_complex_of_brugada_1991_is_the_default(name):
    waves = _waves(name)
    res = rs_interval(waves, ON, FS)
    assert res == pytest.approx(rs_interval(waves, ON, FS, "brugada"), nan_ok=True)
    assert set(res) == {"rs", "interval_ms"}
    assert res["rs"] is EXPECTED[name][0]
    if res["rs"]:
        assert res["interval_ms"] == _s_ms(waves)       # R-wave onset (the QRS onset) to the S nadir
    else:
        assert np.isnan(res["interval_ms"])


@pytest.mark.parametrize("name", list(COMPLEXES))
def test_any_r_then_s_is_the_5_0_0_behaviour(name):
    waves = _waves(name)
    res = rs_interval(waves, ON, FS, "any_r_then_s")
    assert res["rs"] is EXPECTED[name][1]
    if res["rs"]:
        assert res["interval_ms"] == _s_ms(waves)       # from the QRS onset: a Q wave is part of the interval
    else:
        assert np.isnan(res["interval_ms"])


def test_interval_of_a_constructed_rs_complex():
    # R onset at sample 100, S nadir at sample 132: 32 samples at 500 Hz = 64 ms
    waves = [{"name": "R", "sign": 1, "peak": 115}, {"name": "S", "sign": -1, "peak": 132}]
    for definition in ("brugada", "any_r_then_s"):
        res = rs_interval(waves, 100, FS, definition)
        assert res["rs"] is True and res["interval_ms"] == 64.0
    assert rs_interval(waves, 100, 360.5)["interval_ms"] == pytest.approx(1000.0 * 32 / 360.5)   # fs not an integer
    # the split of the synthetic RS complex has its S nadir on sample 132 too
    assert rs_interval(_waves("RS"), ON, FS)["interval_ms"] == 64.0


def test_no_wave_and_unknown_definition():
    for definition in ("brugada", "any_r_then_s"):
        res = rs_interval([], ON, FS, definition)
        assert res["rs"] is False and np.isnan(res["interval_ms"])
    with pytest.raises(ValueError, match="rs_definition"):
        rs_interval(_waves("RS"), ON, FS, "other")


# ---- QRS_bizarre of ecg_morphology_qrs_12lead: no RS complex in V1-V6, or the longest RS interval above 100 ms

PRECORDIAL = ("V1", "V2", "V3", "V4", "V5", "V6")


def _delineation(beats):
    # A delineation built by hand: the average beats of V1-V6 (uV) with the same QRS points (0-based)
    pts = {"qrs_onset": ON, "qrs_offset": OFF}
    return {"leads": PRECORDIAL, "ecg_filtered": np.zeros((6, 2000)), "r_peaks": np.array([500, 1000, 1500]),
            "dominant": np.array([True] * 3), "avg_beat": np.asarray(beats, dtype=float),
            "beat_labels": np.zeros(3, int), "beat_lags": np.zeros(3, int), "cluster_corr": np.ones(3), "info": {},
            "named_points": {"beats": [{}, {}, {}], "leads": [dict(pts) for _ in PRECORDIAL], "global": {},
                             "own": {}}}


def _bizarre(beats, **kwargs):
    return ecg_morphology_qrs_12lead(_delineation(beats), FS, **kwargs)["QRS_bizarre"]


def test_bizarre_qrs_without_an_rs_complex_in_any_precordial_lead():
    # qRS in every precordial lead: no RS complex by Brugada et al. 1991 (ventricular origin); with the 5.0.0
    # reading every lead has an RS complex with a short interval (72 ms)
    beats = [_beat("qRS")] * 6
    assert _bizarre(beats) is True
    assert _bizarre(beats, bizarre_rs_definition="brugada") is True
    assert _bizarre(beats, bizarre_rs_definition="any_r_then_s") is False
    # QR, QS, monophasic R and rSR' only: no RS complex either
    assert _bizarre([_beat(n) for n in ("QR", "QS", "R", "rSR'", "QS", "R")]) is True


def test_bizarre_qrs_reads_the_longest_rs_interval():
    # short RS complexes in V1-V6: not bizarre under both definitions
    assert _bizarre([_beat("RS")] * 3 + [_beat("rS")] * 3) is False
    assert _bizarre([_beat("RS")] * 6, bizarre_rs_definition="any_r_then_s") is False
    # one lead with a long RS complex (R onset 100, S nadir 155: 110 ms): the longest interval decides
    long_rs = _gauss([(900, 118, 5), (-600, 155, 4)])
    waves = qrs_wave_segments(long_rs, FS, ON, OFF)["waves"]
    assert rs_interval(waves, ON, FS) == {"rs": True, "interval_ms": 110.0}
    beats = [_beat("RS")] * 5 + [long_rs]
    assert _bizarre(beats) is True
    assert _bizarre(beats, bizarre_rs_interval_ms=110.0) is False     # 'more than': 110 ms is not above 110 ms
    # a wide qRS (QRS onset to the S nadir 110 ms) beside short RS complexes: its interval is not an RS interval
    # by Brugada et al. 1991; the 5.0.0 reading measured it from the Q onset and found it above 100 ms
    wide = _gauss([(-150, 106, 2), (900, 120, 4), (-600, 155, 4)])   # q at 106, R at 120, S nadir at 155
    w = qrs_wave_segments(wide, FS, ON, OFF)["waves"]
    assert [x["name"] for x in w] == ["Q", "R", "S"]
    assert rs_interval(w, ON, FS, "any_r_then_s") == {"rs": True, "interval_ms": 110.0}
    beats = [_beat("RS")] * 5 + [wide]
    assert _bizarre(beats) is False
    assert _bizarre(beats, bizarre_rs_definition="any_r_then_s") is True


def test_bizarre_rs_definition_unknown():
    with pytest.raises(ValueError, match="bizarre_rs_definition"):
        _bizarre([_beat("RS")] * 6, bizarre_rs_definition="other")
