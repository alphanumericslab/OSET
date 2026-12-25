"""Item 170: peak_det_two_stage_matched_filter needs no MATLAB toolbox.

It calls peak_det_matched_filter_pwr_env with 8 arguments, so that function's default 'CAUSAL' mode is used and its
only toolbox call (filtfilt, in mode 'NON-CAUSAL') is never reached; its own `type` argument is the trimmed_filter
mode. It is therefore not in devtools/matlab_toolboxes.csv and its MATLAB help has no Requirements section. Mirrored by
matlab/tests/unit/test_t1_toolbox_requirements.m.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import csv
from pathlib import Path

NEW = Path(__file__).resolve().parents[3]
MFILE = NEW / "matlab" / "tools" / "ecg" / "peak_detection" / "peak_det_two_stage_matched_filter.m"


def test_two_stage_matched_filter_has_no_toolbox_row():
    rows = csv.DictReader((NEW / "devtools" / "matlab_toolboxes.csv").open(encoding="utf-8"))
    assert all(r["function"] != "peak_det_two_stage_matched_filter" for r in rows)


def test_two_stage_matched_filter_help_has_no_requirements():
    assert "% Requirements:" not in MFILE.read_text(encoding="utf-8")
