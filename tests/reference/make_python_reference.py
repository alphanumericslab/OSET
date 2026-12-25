"""Write the stored reference cases of the functions from ecg-diagnosis to python_data/.

Every case of python/tests/ecg_reference_cases.py is run (ecg_reference_cases.run_case) and its output saved in
python_data/<function>/<case>.mat together with the call that produced it (args, kwargs; format:
python/tests/stored_reference.py); the index map (which inputs and outputs are 0-based indexes) is written to
python_data/index_map.json. Run once, and again only when a function's behaviour is meant to change; the files are
committed, and python/tests/unit/test_stored_references.py compares the functions with them and repeats every
stored call. The MATLAB ports of these functions are tested against the same files.

With --from-stored-calls, the stored args and kwargs are kept and only the outputs are recomputed from them, so that
every file holds f(stored args) in the interpreter that runs it (tests/reference/python_data/PROVENANCE.md); files
whose output is unchanged are not rewritten.

Usage (from the repository root, with oset importable):
    python tests/reference/make_python_reference.py [--from-stored-calls] [function ...]

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import copy
import json
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python" / "tests"))

import ecg_reference_cases as cases_module
import stored_reference


def main(only=()):
    n = 0
    for func, case, thunk in cases_module.cases():
        if only and func not in only:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out, call = cases_module.run_case(func, thunk)
        stored_reference.save(stored_reference.REF_DATA / func / f"{case}.mat", out, call)
        n += 1
    write_index_map()
    print(f"{n} reference cases written to {stored_reference.REF_DATA}")


def from_stored_calls(only=()):
    n = 0
    for func, case, _thunk in cases_module.cases():
        path = stored_reference.REF_DATA / func / f"{case}.mat"
        call = stored_reference.load_call(path)
        if only and func not in only or call is None:
            continue
        stored = stored_reference.load(path)
        args, kwargs = call
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = cases_module.RESOLVE(func)(*copy.deepcopy(args), **copy.deepcopy(kwargs))
        out = _in_order_of(out, stored)
        try:
            stored_reference.compare(out, stored)
        except AssertionError:
            stored_reference.save(path, out, call)
            n += 1
    print(f"{n} reference outputs recomputed from their stored calls in {stored_reference.REF_DATA}")


def _in_order_of(out, stored):
    """`out` with its dict keys in the order of the stored output, so that a file changes only by its values."""
    if isinstance(out, dict) and isinstance(stored, dict) and set(out) == set(stored):
        return {k: _in_order_of(out[k], stored[k]) for k in stored}
    if isinstance(out, (list, tuple)) and isinstance(stored, list) and len(out) == len(stored):
        return type(out)(_in_order_of(a, b) for a, b in zip(out, stored))
    return out


def write_index_map():
    path = stored_reference.REF_DATA / "index_map.json"
    path.write_text(json.dumps(cases_module.index_map(), indent=1, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if "--from-stored-calls" in sys.argv[1:]:
        from_stored_calls(tuple(a for a in sys.argv[1:] if a != "--from-stored-calls"))
    else:
        main(tuple(sys.argv[1:]))
