"""Shared helpers of the Python examples: dataset paths and loaders."""

from pathlib import Path

import numpy as np
import scipy.io as sio

DATASETS = Path(__file__).resolve().parents[2] / "datasets"


def data_path(name: str) -> Path:
    """Path of a file anywhere under datasets/ (searched by name, like MATLAB's path)."""
    hits = sorted(DATASETS.rglob(name))
    if not hits:
        raise FileNotFoundError(f"{name} not found under {DATASETS}")
    return hits[0]


def load_mat(name: str) -> dict:
    """MATLAB load(name) (.mat added when missing), without the loadmat metadata."""
    fname = name if name.endswith(".mat") else f"{name}.mat"
    d = sio.loadmat(data_path(fname), squeeze_me=True, struct_as_record=False)
    return {k: v for k, v in d.items() if not k.startswith("__")}


def load_sample(name: str) -> dict:
    """Sample record of datasets/sample-data, as MATLAB load() returns it.

    data is a float 2-D array (channels x samples), fs a float and description a str; the other
    variables keep their MATLAB shapes, and channel_names (when present) becomes a list of str."""
    fname = name if name.endswith(".mat") else f"{name}.mat"
    d = {k: v for k, v in sio.loadmat(DATASETS / "sample-data" / fname).items() if not k.startswith("__")}
    rec = {k: np.asarray(v, dtype=float) for k, v in d.items() if v.dtype.kind in "iuf"}
    rec["fs"] = float(rec["fs"].ravel()[0])
    for k, v in d.items():
        if v.dtype.kind == "U":
            rec[k] = str(v.ravel()[0])
    if "channel_names" in rec:
        rec["channel_names"] = rec["channel_names"].split(",")
    return rec


def load_ecg_params(name: str, index: int) -> dict:
    """Gaussian ECG model parameters params{index} (MATLAB 1-based) of an ECG parameter file."""
    p = np.atleast_1d(load_mat(name)["params"])[index - 1]
    return {k: np.atleast_1d(np.asarray(getattr(p, k), dtype=float)) for k in ("a", "b", "theta")}
