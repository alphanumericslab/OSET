"""Cross-language parity: Python outputs vs MATLAB golden data (tests/reference)."""

import numpy as np
import pytest
from reference import compare, decode_arg, golden, load_cases, resolve

from oset._compat import replay_random

CASES = load_cases()


@pytest.mark.parity
@pytest.mark.parametrize("case", CASES, ids=[c.id for c in CASES])
def test_parity(case):
    func = resolve(case.python)
    args = [decode_arg(a) for a in case.args]
    if case.expect_error:
        with pytest.raises((ValueError, IndexError)):
            func(*args)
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
    res = res if isinstance(res, tuple) else (res,)
    problems = [msg for o, r in zip(case.outputs, res)
                if o["compare"] != "skip" and (msg := compare(r, ref[f"out_{o['name']}"], o))]
    assert not problems, "; ".join(problems)
