# OSET examples: MATLAB

The MATLAB examples of OSET, one folder per domain. Every script has a Python twin with the same
name and the same narrated text in [../../python/examples/](../../python/examples/) (see its
README for how the examples are written, the sample records they use, the random numbers and
the comparison of both languages), and a notebook in
[../../python/notebooks/](../../python/notebooks/). WFDB (PhysioNet) records are read with [WFDB-x](https://wfdb-x.org):
[io/example_read_wfdb_record.m](io/example_read_wfdb_record.m) shows how, and how such a record is
converted to an OSET MAT-file record. The [function gallery](../../docs/function-gallery.md) lists,
for every OSET function, the examples and notebooks that use it.

```matlab
run('matlab/setup_oset.m')                          % from the repository root: toolbox, examples, datasets
run('matlab/examples/modeling/example_ecg_gen_twa1.m') % or open a script and run it section by section
```
