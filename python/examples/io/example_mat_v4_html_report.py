"""Reading MATLAB v4 MAT-files without MATLAB or SciPy, and writing an HTML report of the results.

The sample records of OSET are MATLAB v4 MAT-files, a simple format (a 20-byte header, the matrix name, then
the values column by column). `load_mat_v4` reads the first matrix of such a file with plain file reading, in
both languages: its values (as double), its name and its type code (0: full numeric matrix). Here it reads
the `data` matrix of three sample records, and the result is checked against MATLAB's `load` (SciPy's
`loadmat` in Python).

`html_generator` writes a minimal HTML report: a page header, then tables filled row by row ('H' header
cells, 'D' data cells); closing the report completes the HTML document. The report here lists, per record,
the matrix read, its size, its sampling frequency and the peak-to-peak range of its first channel.

What to look for: the same matrices as `load`; the report file, written in a temporary folder and printed.
Try opening the report in a browser (comment out the removal of the folder), or add a column with the heart
rate of each record.

Python twin of matlab/examples/io/example_mat_v4_html_report.m.
"""
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import data_path, load_sample

from oset.io import load_mat_v4
from oset.plot import html_generator

# %% [markdown]
# ## Reading MAT-files with load_mat_v4
# The first matrix of each file is `data` (channels x samples); `fs` (Hz) comes from the full load.
# %%
records = ["ecg_0001", "ecg_0006", "fetal_ecg_0001"]
rows = []
for r in records:
    val, name, mtype = load_mat_v4(str(data_path(f"{r}.mat")))
    rec = load_sample(r)
    same = np.array_equal(val, rec["data"])
    p2p = float(np.max(val[0]) - np.min(val[0]))
    print(f"{r}: matrix '{name}', type {int(mtype)}, {val.shape[0]} x {val.shape[1]}, fs = {rec['fs']:g} Hz, "
          f"same as load: {same}, peak-to-peak of channel 1: {p2p:g}")
    rows.append([r, str(name), f"{val.shape[0]} x {val.shape[1]}", f"{rec['fs']:g}", f"{p2p:g}"])

# %% [markdown]
# ## An HTML report of the results
# One table, a header row, then one row per record; the last row closes the table.
# %%
folder = tempfile.mkdtemp()
report = html_generator(folder, "report.html", "OSET report", "Sample records read by load_mat_v4")
report.add_table("Records")
report.add_table_row(["Record", "Matrix", "Size", "fs (Hz)", "Peak-to-peak, channel 1 (record units)"],
                     ["H"] * 5, False)
for k, row in enumerate(rows):
    report.add_table_row(row, ["D"] * 5, k == len(rows) - 1)
report.close()
html = Path(folder, "report.html").read_text()
print(f"report.html: {html.count('<tr>')} table rows, {html.count('<td>')} data cells")
print(html[html.index("<table"):html.index("</table>") + len("</table>")])
shutil.rmtree(folder)  # the temporary report
