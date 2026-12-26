"""Paired examples: the Python examples reproduce the MATLAB example results
(tests/reference/examples/parity.json; the MATLAB outputs are stored in tests/reference/examples/).

Each listed variable is compared with reference.example_mismatch: same shape, same NaN pattern, same infinities
(position and sign), complex values as complex, finite values within rtol * max|MATLAB|. Every example that
exists in both languages must be listed, with its compared variables or with the reason why none is compared."""

import contextlib
import io
import json
import runpy
import sys
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pytest
import scipy.io as sio
from optional_deps import skip_without_optional
from reference import example_mismatch

from oset._compat import replay_random, rng

ROOT = Path(__file__).resolve().parents[2]
ALL_SPEC = json.loads((ROOT / "tests" / "reference" / "examples" / "parity.json").read_text())["examples"]
SPEC = [s for s in ALL_SPEC if s.get("vars")]  # the others are listed with the reason why nothing is compared
REF = ROOT / "tests" / "reference" / "examples"
needs_data = pytest.mark.skipif(not (ROOT / "datasets").exists(), reason="datasets/ not available")


@pytest.mark.examples
@needs_data
@pytest.mark.parametrize("spec", SPEC, ids=[s["example"] for s in SPEC])
def test_example_matches_matlab(spec):
    ref_file = REF / (spec["example"].replace("/", "__") + ".mat")
    assert ref_file.exists(), f"no MATLAB reference {ref_file.name} (tests/reference/example_reference.m)"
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
        # the default layout, whatever an earlier test set (the benchmark page style turns the constrained
        # layout on for its figures, which fig.tight_layout() after a colorbar does not accept)
        with matplotlib.rc_context({"figure.constrained_layout.use": False, "figure.autolayout": False}):
            g = runpy.run_path(str(script), run_name="__main__")
    if spec.get("random"):
        assert not replay.left, f"MATLAB draws not consumed by the Python example: {replay.left}"
    problems = [msg for mname, pname in spec["vars"].items()   # rtol_vars: per-variable tolerance
                if (msg := example_mismatch(mname, g[pname], ref[mname],
                                            spec.get("rtol_vars", {}).get(mname, spec["rtol"])))]
    assert not problems, "; ".join(problems)


def test_every_paired_example_is_compared_or_has_a_reason():
    """Every example that exists in both languages (matlab/examples/<domain>/example_<name>.m and
    python/examples/<domain>/example_<name>.py) is listed in tests/reference/examples/parity.json, either with
    the variables that are compared with MATLAB ("vars") or with empty "vars" and the "reason" why nothing is
    compared; and every listed example with variables has its MATLAB reference file."""
    problems = unlisted_examples(ROOT, ALL_SPEC)
    assert not problems, "\n".join(problems)


def unlisted_examples(root, spec):
    """The paired examples under `root` that the list `spec` (the "examples" of parity.json) does not account for."""
    listed = {s["example"]: s for s in spec}
    problems = []
    for script in sorted((root / "python" / "examples").glob("*/example_*.py")):
        name = f"{script.parent.name}/{script.stem}"
        if not (root / "matlab" / "examples" / f"{name}.m").exists():
            continue
        s = listed.get(name)
        if s is None:
            problems.append(f"{name}: a paired example that tests/reference/examples/parity.json does not list")
        elif not s.get("vars") and not str(s.get("reason", "")).strip():
            problems.append(f"{name}: listed without variables and without a \"reason\"")
    for s in spec:
        ref = root / "tests" / "reference" / "examples" / (s["example"].replace("/", "__") + ".mat")
        if s.get("vars") and not ref.exists():
            problems.append(f"{s['example']}: no MATLAB reference {ref.name} (tests/reference/example_reference.m)")
    return problems
