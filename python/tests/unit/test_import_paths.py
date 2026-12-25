"""Import paths of the oset package.

oset.ecg.peak_detection.<function> is the canonical location of the ECG peak detectors, and every
function of a subpackage is also exported by its domain. OSET v5 is the first official Python
release (the earlier oset 0.1 package was an unannounced preview): the former import paths
(oset.generic.lp_filter, notch_filter, polyphase_resampling, tanh_saturation, the one-function
subpackages baseline_sliding_window and common_mode_noise_canceller) and the renamed functions
(tanh_saturation, tikhonov_regularization) do not exist in Python; only MATLAB keeps deprecated
wrappers.
"""

import importlib
import warnings

import pytest

import oset.ecg
import oset.generic

CANONICAL = ["peak_det_amp_threshold", "peak_det_local_search", "peak_det_matched_filter",
             "peak_det_matched_filter_robust", "peak_det_modified_pan_tompkins", "peak_det_pan_tompkins",
             "peak_det_simple"]
REMOVED_PATHS = ["oset.generic.lp_filter", "oset.generic.lp_filter.lp_filter_zero_phase",
                 "oset.generic.lp_filter.tikhonov_regularization", "oset.generic.notch_filter",
                 "oset.generic.notch_filter.notch_filter_cls", "oset.generic.polyphase_resampling",
                 "oset.generic.polyphase_resampling.polyphase_decimate_causal",
                 "oset.generic.tanh_saturation", "oset.generic.baseline_sliding_window",
                 "oset.generic.baseline_sliding_window.baseline_sliding_window",
                 "oset.generic.common_mode_noise_canceller",
                 "oset.generic.common_mode_noise_canceller.common_mode_noise_canceller",
                 "oset.generic._deprecated"]


@pytest.mark.parametrize("name", CANONICAL)
def test_peak_detection_paths_are_canonical(name):
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        mod = importlib.import_module(f"oset.ecg.peak_detection.{name}")
    assert getattr(mod, name) is getattr(oset.ecg, name) is getattr(oset.ecg.peak_detection, name)


def test_subpackages_and_domain_level_names_agree():
    for dom in (oset.ecg, oset.generic):
        for sub in [s for s in dom.__all__ if not callable(getattr(dom, s))]:
            for name in getattr(dom, sub).__all__:
                assert getattr(dom, name) is getattr(getattr(dom, sub), name), (sub, name)


def test_pan_tompkins_module_path():
    mod = importlib.import_module("oset.ecg.peak_detection.peak_det_pan_tompkins")
    assert mod.peak_det_pan_tompkins is oset.ecg.peak_det_pan_tompkins


@pytest.mark.parametrize("path", REMOVED_PATHS)
def test_preview_import_paths_do_not_exist(path):
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module(path)


@pytest.mark.parametrize("name", ["tanh_saturation", "tikhonov_regularization"])
def test_renamed_functions_have_no_python_alias(name):
    assert not hasattr(oset.generic, name)
    assert not hasattr(oset.generic.filters, name)
