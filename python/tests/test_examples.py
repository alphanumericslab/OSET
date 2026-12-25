"""Paired examples: the Python examples reproduce the MATLAB example results
(tests/reference/examples/parity.json; the MATLAB outputs are stored in tests/reference/examples/)."""

import contextlib
import io
import json
import runpy
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio
from optional_deps import skip_without_optional

from oset._compat import replay_random, rng

ROOT = Path(__file__).resolve().parents[2]
SPEC = json.loads((ROOT / "tests" / "reference" / "examples" / "parity.json").read_text())["examples"]
REF = ROOT / "tests" / "reference" / "examples"
needs_data = pytest.mark.skipif(not (ROOT / "datasets").exists(), reason="datasets/ not available")


@pytest.mark.examples
@needs_data
@pytest.mark.parametrize("spec", SPEC, ids=[s["example"] for s in SPEC])
def test_example_matches_matlab(spec):
    ref_file = REF / (spec["example"].replace("/", "__") + ".mat")
    if not ref_file.exists():
        pytest.skip(f"no MATLAB reference {ref_file.name}")
    ref = sio.loadmat(ref_file)
    script = ROOT / spec.get("python", f"python/examples/{spec['example']}.py")
    skip_without_optional(script.read_text())  # WFDB examples need the optional WFDB-x
    sys.path.insert(0, str(script.parents[1]))
    rng(0)
    replay = contextlib.nullcontext()
    if spec.get("random"):  # replay MATLAB's rand/randn/randi draws (saved with the reference)
        replay = replay_random(**{k: ref[f"rng_{k}"] for k in ("rand", "randn", "randi")})
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()), np.errstate(all="ignore"), replay:
        warnings.simplefilter("ignore")
        g = runpy.run_path(str(script), run_name="__main__")
    if spec.get("random"):
        assert not replay.left, f"MATLAB draws not consumed by the Python example: {replay.left}"
    for mname, pname in spec["vars"].items():
        a, e = np.squeeze(np.asarray(g[pname], dtype=float)), np.squeeze(ref[mname].astype(float))
        assert a.shape == e.shape, f"{mname}: {a.shape} vs MATLAB {e.shape}"
        assert np.array_equal(np.isnan(a), np.isnan(e)), f"{mname}: NaN patterns differ"
        if np.any(~np.isnan(e)):  # NaN entries (e.g. removed beats) must match exactly
            d, scale = np.nanmax(np.abs(a - e)), np.nanmax(np.abs(e))
            rtol = spec.get("rtol_vars", {}).get(mname, spec["rtol"])  # per-variable tolerance
            assert d <= rtol * scale, f"{mname}: max rel diff {d / scale:.2e}"
