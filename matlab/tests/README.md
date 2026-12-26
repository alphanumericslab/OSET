# MATLAB tests

The MATLAB suite: the parity cases of [../../tests/reference/](../../tests/reference/) re-run in
MATLAB against the stored reference outputs (`test_parity.m`) and the unit tests (`unit/`). See
[../../tests/README.md](../../tests/README.md) for what is tested.

```matlab
run('matlab/tests/run_matlab_tests.m')   % from the repository root, on a clean path
```

The runner starts from `restoredefaultpath` and adds the toolbox with `setup_oset('nosave')`, for the session only.
When you run tests or test files by hand, do the same (`restoredefaultpath; addpath('matlab'); setup_oset('nosave')`,
then `addpath('tests/reference', 'matlab/tests', 'matlab/tests/unit')`): never `setup_oset` without `'nosave'` in a
development clone, because the default mode saves the MATLAB path (`savepath`).
