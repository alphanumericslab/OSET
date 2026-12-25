# MATLAB tests

The MATLAB suite: the parity cases of [../../tests/reference/](../../tests/reference/) re-run in
MATLAB against the stored reference outputs (`test_parity.m`) and the unit tests (`unit/`). See
[../../tests/README.md](../../tests/README.md) for what is tested.

```matlab
run('matlab/tests/run_matlab_tests.m')   % from the repository root, on a clean path
```
