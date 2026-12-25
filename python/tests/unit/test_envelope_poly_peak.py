"""Unit tests of oset.ecg.delineation.envelope_poly_peak (moved out of half_gaussian_bounds, OSET review item 65).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib

import numpy as np

from oset.ecg.delineation.envelope_poly_peak import envelope_poly_peak

N = 200                 # samples
PEAK = 110              # sample of the hump's maximum
SD = 15.0               # samples, width of the hump
LOBE_SHIFT = 12         # samples: the two lobes of a biphasic envelope, either side of PEAK


def _gauss(t, mu, sd):
    return np.exp(-0.5 * ((t - mu) / sd) ** 2)


def test_peak_of_one_hump():
    t = np.arange(N, dtype=float)
    k = envelope_poly_peak(_gauss(t, PEAK, SD), PEAK - 3 * SD, PEAK + 3 * SD)
    assert isinstance(k, int) and abs(k - PEAK) <= 1


def test_two_lobes_give_one_peak_between_them():
    t = np.arange(N, dtype=float)
    env = _gauss(t, PEAK - LOBE_SHIFT, SD / 3) + _gauss(t, PEAK + LOBE_SHIFT, SD / 3)
    k = envelope_poly_peak(env, PEAK - 3 * SD, PEAK + 3 * SD)
    assert PEAK - LOBE_SHIFT < k < PEAK + LOBE_SHIFT


def test_short_segment_is_none_and_reexport():
    order = 4                                   # polynomial order: a segment needs order + 2 samples
    env = np.ones(N)
    assert envelope_poly_peak(env, 10, 10 + order) is None
    assert importlib.import_module("oset.ecg.delineation.half_gaussian_bounds").envelope_poly_peak is envelope_poly_peak
