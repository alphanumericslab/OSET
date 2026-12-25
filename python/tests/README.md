# Python tests

The pytest suite of the `oset` package: parity tests against the MATLAB reference data of
[../../tests/reference/](../../tests/reference/), unit tests (`unit/`), the paired examples
(`test_examples.py`), the notebooks (`test_notebooks.py`) and the code base gate
(`test_codebase.py`). `data/` holds the compatibility contract of ecg-diagnosis, a project that depends on OSET
(`unit/test_ecg_diagnosis_compat.py`; [data/README.md](data/README.md)). See [../../tests/README.md](../../tests/README.md) for what is tested.

```bash
pytest python/tests                  # from the repository root (no MATLAB needed)
```
