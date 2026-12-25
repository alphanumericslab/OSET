# oset-wavedet

The wavelet-based ECG delineator wavedet of ecg-kit (J. P. Martinez, R. Almeida, S. Olmos, A. P.
Rocha, P. Laguna; ecg-kit: M. Llamedo Soria, A. Demski), ported to Python with the fixes made in OSET
(R. Sameni, 2026). Licence: GPL-2.0 (LICENSE), the licence of ecg-kit.

A reimplementation for OSET inspired by the ecg-kit code and the authors' published papers, made
for OSET's comparisons (the 12-lead delineation fusion and the delineation
benchmarks), with only the corrections those needed (`params["faithful"] = True` restores ecg-kit's
behaviour); it is not a replacement for ecg-kit, and not a standard or reference implementation of
wavedet: the reference design and implementation are those of its authors and of ecg-kit. For the
original code, see <https://github.com/marianux/ecg-kit>.

An optional extra of OSET (`pip install ./third_party/wavedet/python`), called by
`oset.ecg.delineation.ecg_delineate_wavedet`; it can also be used on its own:

```python
from oset_wavedet import ecg_delineate_wavedet, DEFAULTS
out = ecg_delineate_wavedet(ecg, fs, rpeaks)   # ecg: leads x samples (uV), rpeaks: 0-based samples
```

Install from a clone of the OSET repository (from the repository root, the folder that contains `python/` and `third_party/`): `pip install ./third_party/wavedet/python`.
Source: <https://github.com/alphanumericslab/OSET> (`third_party/wavedet/`).
