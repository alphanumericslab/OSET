# oset-eeg-read-bdf

The BioSemi BDF reader `eeg_read_bdf` of Gleb Tcheslavski ("Copyleft by Gleb Tcheslavski"; see LICENSE),
ported to Python with the fixes made in OSET (R. Sameni, 2026). An optional extra of OSET
(`pip install ./third_party/eeg-read-bdf/python`), called by `oset.io.eeg_read_bdf`.

```python
from oset_eeg_read_bdf import eeg_read_bdf
data, num_chan, labels, txt, fs, gain, prefiltering, chan_dim = eeg_read_bdf("rec.bdf", "all", "n")
```

Install from a clone of the OSET repository (from the repository root, the folder that contains `python/` and `third_party/`): `pip install ./third_party/eeg-read-bdf/python`.
