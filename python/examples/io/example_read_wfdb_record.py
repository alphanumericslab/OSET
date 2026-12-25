"""Read a WFDB (PhysioNet) record with WFDB-x and convert it to an OSET MAT-file record.

The sample records of OSET (datasets/sample-data) are MAT-files with the variables `data`
(channels x samples), `fs` (Hz) and `description`, plus, for integer samples, `adc_gain`,
`adc_zero`, `units` and `channel_names`; the physical value is (data - adc_zero) / adc_gain, in
the unit of `units`. Many public databases (PhysioNet) distribute WFDB records instead: a text
header (.hea) and binary signal files (.dat). OSET reads them with WFDB-x (`import wfdbx`, a
required dependency of the Python package; https://wfdb-x.org).

This example writes the 12-lead PTB-XL record `ecg_0006` (int16 samples, 1000 ADC units per mV)
as a WFDB record (format 16) in a temporary folder, reads its header and its signals back with
WFDB-x, checks that the physical values (mV) equal those of the MAT-file record, and converts
the WFDB record back to an OSET record. Without WFDB-x the example prints a message and stops.

Python twin of matlab/examples/io/example_read_wfdb_record.m.
"""
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import scipy.io as sio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

try:
    import wfdbx
except ImportError:  # WFDB-x missing (pip install wfdb-x)
    wfdbx = None
    print("WFDB-x (Python package wfdbx) is not installed: the example is skipped")

# %% [markdown]
# ## The OSET record
# `ecg_0006` holds 16-bit ADC samples; `adc_gain` (ADC units per mV) and `adc_zero` give the
# physical values in mV.
# %%
rec = load_sample("ecg_0006")
data, fs = rec["data"], rec["fs"]                     # ADC units; Hz
x_mat = (data - rec["adc_zero"].T) / rec["adc_gain"].T  # mV
print(f"{data.shape[0]} channels, {data.shape[1]} samples at {fs:g} Hz ({data.shape[1] / fs:g} s)")

# %% [markdown]
# ## Write it as a WFDB record
# `wfdbx.write_record` writes the header `rec.hea` and the signal file `rec.dat` (format 16:
# 16-bit samples); the gain, the ADC resolution and the units of each signal go to the header.
# It takes the signals as samples x channels.
# %%
folder = Path(tempfile.mkdtemp())
if wfdbx is not None:
    wfdbx.write_record(str(folder / "rec"), data.T, fs, fmt=16, gains=rec["adc_gain"].ravel(),
                       adczeros=rec["adc_zero"].ravel().astype(int), adcres=16,
                       units=rec["units"].split(","), names=rec["channel_names"])
    print((folder / "rec.hea").read_text().splitlines()[0])   # record name, signals, fs, samples

# %% [markdown]
# ## Read the header and the signals with WFDB-x
# `wfdbx.read_header` reads the header only; `wfdbx.read_record` reads the signals, in ADC units
# or, with `physical=True`, in physical units ((adc - baseline) / gain), as samples x channels.
# %%
if wfdbx is not None:
    hdr = wfdbx.read_header(str(folder / "rec"))
    print(f"header: {hdr.nsig} signals, {hdr.nsamples} samples at {hdr.fs:g} Hz")
    wf = wfdbx.read_record(str(folder / "rec"), physical=True)
    x = wf.signals.T                                  # channels x samples, mV
    fs_header = wf.fs                                 # Hz
    same_data = np.array_equal(x, x_mat)
    print("units:", ",".join(wf.units), "| same values in mV as the MAT-file record:", same_data)

# %% [markdown]
# ## Convert the WFDB record to an OSET record
# The ADC samples (`physical=False`, the default) keep the record exact; the gains and baselines
# of the header become `adc_gain` and `adc_zero`. The record is saved as a MATLAB v4 MAT-file, the
# format of datasets/sample-data (int16 samples, as in datasets/sample-data; MATLAB's save -v4
# stores them as doubles, the same whole numbers).
# %%
if wfdbx is not None:
    adc = wfdbx.read_record(str(folder / "rec"))
    out = {"data": adc.signals.T.astype(np.int16), "fs": float(adc.fs),
           "description": "ecg_0006 written as a WFDB record and converted back (example)",
           "channel_names": ",".join(adc.names), "units": ",".join(adc.units),
           "adc_gain": np.array(adc.gains, dtype=float)[np.newaxis, :],
           "adc_zero": np.array(adc.baselines, dtype=float)[np.newaxis, :]}
    sio.savemat(folder / "rec.mat", out, format="4")
    back = sio.loadmat(folder / "rec.mat")
    same_record = np.array_equal(back["data"], data) and float(back["fs"][0, 0]) == fs
    print("the converted record equals ecg_0006:", same_record)
shutil.rmtree(folder)
