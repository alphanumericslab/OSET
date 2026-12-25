"""Item 174: the defaults of the repeating-RR-pattern parameters live in one place per language and equal the defaults
of atrial_activity_12lead, which rhythm_analysis_12lead uses when its atrial input carries no params.

Checks the Python constant against the Python signature, and the MATLAB atrial12_constants rr_pattern_defaults against
the MATLAB arguments block of atrial_activity_12lead and against the Python values (the MATLAB sources are parsed, so
one test covers both languages).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import inspect
import re
from pathlib import Path

from oset.ecg.rhythm.atrial_activity_12lead import RR_PATTERN_DEFAULTS, atrial_activity_12lead

RHYTHM = Path(__file__).resolve().parents[3] / "matlab" / "tools" / "ecg" / "rhythm"


def test_python_constant_equals_the_signature_defaults():
    sig = inspect.signature(atrial_activity_12lead).parameters
    assert {k: sig[k].default for k in RR_PATTERN_DEFAULTS} == RR_PATTERN_DEFAULTS


def test_matlab_defaults_equal_the_arguments_block_and_python():
    args = (RHYTHM / "atrial_activity_12lead.m").read_text()
    const = (RHYTHM / "private" / "atrial12_constants.m").read_text()
    block = re.search(r"rr_pattern_defaults = struct\((.*?)\);", const, re.DOTALL).group(1).replace("...", " ")
    matlab_const = {k: float(v) for k, v in re.findall(r"'(\w+)',\s*([-\d.]+)", block)}
    for k, v in RR_PATTERN_DEFAULTS.items():
        m = re.search(rf"opts\.{k} \(1,1\) double = ([-\d.]+)", args)
        assert m is not None, k
        assert float(m.group(1)) == matlab_const[k] == float(v), k
