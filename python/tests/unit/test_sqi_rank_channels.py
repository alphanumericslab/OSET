"""sqi_rank_channels: weighted vote between signal quality indexes (mirrors test_sqi_rank_channels.m)."""

import numpy as np
import pytest

from oset.sqi import sqi_level_crossing, sqi_rank_channels

pytestmark = pytest.mark.unit

FS = 250.0


def _saturation(x):
    """Legacy saturation test of ECGChannelRanking (percent of samples near the max and the min)."""
    return (sqi_level_crossing(x, 0.95 * x.max(axis=1), x.max(axis=1))[0]
            + sqi_level_crossing(x, x.min(axis=1), 0.95 * x.min(axis=1))[0])


def _ecg_set(fs):
    """The indexes and weights of ECGChannelRanking (without ChannelIndex6)."""
    return [
        {"name": _saturation, "weight": 1, "threshold": 30, "threshold_side": "above"},
        {"name": "sqi_fetal_band_energy", "args": [fs], "weight": 2, "better": "higher"},
        {"name": "sqi_power_fluctuation", "args": [0.2 * fs], "weight": 1, "better": "higher"},
        {"name": "sqi_power_fluctuation", "args": [3 * fs], "weight": 0.5, "better": "lower"},
        {"name": "sqi_negentropy", "weight": 0.5, "better": "higher"},
        {"name": "sqi_zero_crossing", "weight": 0.5, "better": "lower"},
    ]


def _const(v):
    """An SQI that returns fixed values (one per channel), whatever x."""
    return lambda x: np.asarray(v, dtype=float)


@pytest.fixture(scope="module")
def channels():
    """0: clean ECG-like pulses; 1: the same in noise; 2: noise; 3: clipped (saturated); 4: flat."""
    rs = np.random.default_rng(1)
    n = int(8 * FS)
    t = np.arange(n) / FS
    ecg = sum(np.exp(-((t - c) / 0.01) ** 2) for c in np.arange(0.4, 8, 0.8))
    return np.vstack([ecg + 0.02 * rs.standard_normal(n), ecg + 0.5 * rs.standard_normal(n),
                      rs.standard_normal(n), np.clip(ecg + 0.3 * rs.standard_normal(n), -0.2, 0.2),
                      np.zeros(n)])


def test_ecg_set_clean_first_bad_last(channels):
    ranking, score, details = sqi_rank_channels(channels, _ecg_set(FS))
    assert ranking[0] == 0
    assert set(ranking[-3:]) == {2, 3, 4}
    assert ranking[-1] == 4  # flat: NaN indexes and saturated
    # the saturation test fails the clipped and flat channels only
    np.testing.assert_array_equal(details["rank"][:, 0], [1, 1, 1, 5, 5])
    assert score.shape == (5,) and details["index"].shape == (5, 6) and details["rank"].shape == (5, 6)


def test_score_formula(channels):
    sqis = _ecg_set(FS)
    ranking, score, details = sqi_rank_channels(channels, sqis)
    r = details["rank"]
    expected = ((r[:, 0] - 1) + 2 * (r[:, 1] - 1) + (r[:, 2] - 1) + 0.5 * (r[:, 3] - 1)
                + 0.5 * (r[:, 4] - 1) + 0.5 * (r[:, 5] - 1)) / 5.5
    np.testing.assert_allclose(score, expected, rtol=0, atol=1e-14)
    np.testing.assert_array_equal(ranking, np.argsort(expected, kind="stable"))
    # every column of rank is a permutation of 1..channels, except the threshold column
    for k in range(1, 6):
        np.testing.assert_array_equal(np.sort(r[:, k]), np.arange(1, 6))


def test_lower_and_higher():
    x = np.zeros((4, 10))
    v = [3.0, 0.0, 7.0, 1.0]
    _, _, d_hi = sqi_rank_channels(x, [{"name": _const(v), "weight": 1, "better": "higher"}])
    _, _, d_lo = sqi_rank_channels(x, [{"name": _const(v), "weight": 1, "better": "lower"}])
    np.testing.assert_array_equal(d_hi["rank"][:, 0], [2, 4, 1, 3])
    np.testing.assert_array_equal(d_lo["rank"][:, 0], [3, 1, 4, 2])
    # 'lower' on an index = the legacy decreasing sort of 1./index (zero -> Inf, ranked first)
    with np.errstate(divide="ignore"):
        inv = 1 / np.asarray(v)
    _, _, d_inv = sqi_rank_channels(x, [{"name": _const(inv), "weight": 1, "better": "higher"}])
    np.testing.assert_array_equal(d_lo["rank"], d_inv["rank"])


def test_threshold_rule():
    x = np.zeros((5, 10))
    v = [10.0, 30.0, 31.0, np.nan, -5.0]
    _, _, d = sqi_rank_channels(x, [{"name": _const(v), "weight": 1, "threshold": 30,
                                     "threshold_side": "above"}])
    np.testing.assert_array_equal(d["rank"][:, 0], [1, 1, 5, 5, 1])  # strict; NaN fails
    _, _, d = sqi_rank_channels(x, [{"name": _const(v), "weight": 1, "threshold": 10,
                                     "threshold_side": "below"}])
    np.testing.assert_array_equal(d["rank"][:, 0], [1, 1, 1, 5, 5])
    np.testing.assert_array_equal(d["index"][:, 0], v)


def test_ties_and_nan():
    x = np.zeros((4, 10))
    v = [1.0, np.nan, 1.0, 0.0]
    _, _, d = sqi_rank_channels(x, [{"name": _const(v), "weight": 1, "better": "higher"}])
    np.testing.assert_array_equal(d["rank"][:, 0], [1, 4, 2, 3])  # ties: channel order; NaN last
    _, _, d = sqi_rank_channels(x, [{"name": _const(v), "weight": 1, "better": "lower"}])
    np.testing.assert_array_equal(d["rank"][:, 0], [2, 4, 3, 1])
    # equal scores keep the channel order
    ranking, score, _ = sqi_rank_channels(x, [{"name": _const([2.0, 2.0, 2.0, 2.0]), "weight": 1,
                                               "better": "higher"},
                                              {"name": _const([2.0, 2.0, 2.0, 2.0]), "weight": 1,
                                               "better": "lower"}])
    np.testing.assert_array_equal(ranking, [0, 1, 2, 3])
    np.testing.assert_array_equal(score, [0, 1, 2, 3])


def test_weights():
    x = np.zeros((3, 10))
    a = {"name": _const([1.0, 2.0, 3.0]), "weight": 1, "better": "higher"}  # ranks 3 2 1
    b = {"name": _const([1.0, 2.0, 3.0]), "weight": 3, "better": "lower"}  # ranks 1 2 3
    ranking, score, _ = sqi_rank_channels(x, [a, b])
    np.testing.assert_allclose(score, [(2 + 0) / 4, (1 + 3) / 4, (0 + 6) / 4])
    np.testing.assert_array_equal(ranking, [0, 1, 2])
    # only the relative weights matter
    ranking2, score2, _ = sqi_rank_channels(x, [{**a, "weight": 10}, {**b, "weight": 30}])
    np.testing.assert_allclose(score2, score)
    np.testing.assert_array_equal(ranking2, ranking)


def test_vector_input_any_orientation(channels):
    sqis = [{"name": "sqi_negentropy", "weight": 1, "better": "higher"}]
    r1, _, d1 = sqi_rank_channels(channels[0], sqis)
    r2, _, d2 = sqi_rank_channels(channels[0].reshape(-1, 1), sqis)
    np.testing.assert_array_equal(r1, [0])
    np.testing.assert_array_equal(r1, r2)
    np.testing.assert_array_equal(d1["index"], d2["index"])


def test_numeric_args_array(channels):
    a = [{"name": "sqi_power_fluctuation", "args": [50.0], "weight": 1, "better": "higher"}]
    b = [{"name": "sqi_power_fluctuation", "args": np.array([50.0]), "weight": 1, "better": "higher"}]
    np.testing.assert_array_equal(sqi_rank_channels(channels, a)[2]["index"],
                                  sqi_rank_channels(channels, b)[2]["index"])


@pytest.mark.parametrize("entry, message", [
    ({"name": "sqi_negentropy", "weight": 0, "better": "higher"}, "weight"),
    ({"name": "sqi_negentropy", "weight": -1, "better": "higher"}, "weight"),
    ({"name": "sqi_negentropy", "weight": np.inf, "better": "higher"}, "weight"),
    ({"name": "sqi_negentropy", "weight": 1, "better": "up"}, "better"),
    ({"name": "sqi_negentropy", "weight": 1}, "better"),
    ({"name": "sqi_no_such_function", "weight": 1, "better": "higher"}, "unknown function"),
    ({"name": 3, "weight": 1, "better": "higher"}, "name"),
    ({"name": "sqi_negentropy", "better": "higher"}, "weight"),
    ({"name": "sqi_negentropy", "weight": 1, "threshold": 1}, "threshold_side"),
    ({"name": "sqi_negentropy", "weight": 1, "threshold": np.nan, "threshold_side": "above"},
     "threshold"),
    ({"name": "sqi_negentropy", "weight": 1, "better": "higher", "args": "abc"}, "args"),
    ({"name": _const([1.0, 2.0]), "weight": 1, "better": "higher"}, "returned 2 values"),
])
def test_errors(channels, entry, message):
    with pytest.raises(ValueError, match=message):
        sqi_rank_channels(channels, [entry])


def test_empty_list_is_an_error(channels):
    with pytest.raises(ValueError, match="non-empty"):
        sqi_rank_channels(channels, [])
