"""Cross-language parity: Python outputs vs MATLAB golden data (tests/reference)."""

import numpy as np
import pytest
from reference import compare_outputs, decode_arg, expected_error, golden, load_cases, resolve

from oset._compat import replay_random

CASES = load_cases()


@pytest.mark.parity
@pytest.mark.parametrize("case", CASES, ids=[c.id for c in CASES])
def test_parity(case):
    func = resolve(case.python)
    args = [decode_arg(a) for a in case.args]
    if case.expect_error:  # a ValueError or IndexError whose message matches the case's "error_match"
        problem = expected_error(case, func, args)
        assert problem is None, problem
        return
    ref = golden(case)
    if case.random is None:
        with np.errstate(all="ignore"):
            res = func(*args)
    else:  # replay MATLAB's random draws
        with np.errstate(all="ignore"), replay_random(
                *(ref.get(f"rng_{k}") for k in ("rand", "randn", "randi"))) as rr:
            res = func(*args)
        assert not rr.left, f"MATLAB random draws not consumed: {rr.left}"
    problems = compare_outputs(case, res, ref)
    assert not problems, "; ".join(problems)
