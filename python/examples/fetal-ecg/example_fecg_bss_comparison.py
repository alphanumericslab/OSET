"""Fetal ECG extraction and denoising by PCA, ICA (JADE) and PiCA (maternal, fetal and both peaks).

Blind source separation (BSS) is the classical approach to non-invasive fetal ECG extraction from
multichannel abdominal recordings. This example compares three linear decompositions on the same
recording:

* PCA: orthogonal components ordered by their variance; the maternal ECG dominates the first ones,
  and the fetal ECG is usually not separated;
* ICA (JADE): statistically independent components; the maternal and fetal ECGs are usually in
  different components;
* PiCA (periodic component analysis): components ordered by their periodicity with respect to a
  given R-peak sequence. With the maternal R-peaks, the first components are maternal; with the
  fetal R-peaks, the first components are fetal; with both, the components are ordered by their
  periodicity with both rhythms.

What to look for: compare how the fetal ECG appears in each decomposition, and the fetal ECG
reconstructed from two components (by JADE and by the fetal PiCA). Note that the fetal JADE
component used for the fetal R-peaks was selected by visual inspection; PiCA, in contrast, ranks
the components automatically once the R-peaks are known.

Python twin of matlab/examples/fetal-ecg/example_fecg_bss_comparison.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r, pica
from oset.ecg import peak_det_local_search
from oset.generic.filters import lp_filter_zero_phase
from oset.plot import plot_multichannel_data

# %% [markdown]
# ## Data
# The 8 channels of the DaISy recording, with the baseline wander removed (lowpass at 1.5 Hz
# subtracted).
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
time = np.arange(data.shape[1]) / fs
x = data - lp_filter_zero_phase(data, 1.5 / fs)

# %% [markdown]
# ## PCA
# The eigenvectors of the covariance matrix (with a deterministic sign convention), sorted by
# decreasing eigenvalue.
# %%
# PCA
D, V = np.linalg.eigh(np.cov(x))
imax = np.argmax(np.abs(V), axis=0)
V = V * np.sign(V[imax, np.arange(V.shape[1])])
I_pca = np.argsort(-D, kind="stable")
lambdas = D[I_pca]
s_pca = V[:, I_pca].T @ x

# %% [markdown]
# ## ICA
# The fetal ECG is reconstructed from the fetal independent components 7 and 8.
# %%
# ICA (JADE)
W_jade = jade_r(x)
s_jade = W_jade @ x
A_jade = np.linalg.pinv(W_jade)
xden_jade = A_jade[:, [6, 7]] @ s_jade[[6, 7]]  # the fetal components (MATLAB 7 and 8)

# %% [markdown]
# ## Maternal and fetal R-peaks
# The maternal R-peaks on channel 6, and the fetal R-peaks on the fetal independent component.
# %%
# maternal and fetal R-peaks
mref = x[5]
mpeaks, Jm = peak_det_local_search(mref, 1.4 / fs)
fref = s_jade[6]  # CAUTION: COMPONENT SELECTED BY VISUAL INSPECTION
fpeaks, Jf = peak_det_local_search(fref, 2.2 / fs)

# %% [markdown]
# ## PiCA
# The fetal ECG is reconstructed from the two most fetal-periodic components.
# %%
# PiCA on the maternal, the fetal and both R-peak sequences
s_pica_m = pica(x, mpeaks)[0]
s_pica_f, W_pica_f, A_pica_f = pica(x, fpeaks)
xden_pica_f = A_pica_f[:, [0, 1]] @ s_pica_f[[0, 1]]
s_pica_mf = pica(x, mpeaks, fpeaks)[0]

# %% [markdown]
# ## Results
# The R-peak detections, the components of each method and the reconstructed fetal ECGs.
# %%
for ref, J, title in ((mref, Jm, "maternal R-peak detection"), (fref, Jf, "fetal R-peak detection")):
    plt.figure()
    plt.plot(time, ref)
    plt.plot(time[J], ref[J], "ro")
    plt.grid(True)
    plt.title(title)
plot_multichannel_data(x, 8, "b", fs, "Original data")
plot_multichannel_data(s_pca, 8, "g", fs, "PCA Results")
plt.figure()
plt.semilogy(lambdas, "bo")
plt.grid(True)
plt.title("eigenvalue distribution plot")
plot_multichannel_data(s_jade, 8, "r", fs, "JADE Results")
plot_multichannel_data(xden_jade, 8, "r", fs, "fECG after denoising by JADE")
plot_multichannel_data(s_pica_m, 8, "m", fs, "Maternal-based PiCA Results")
plot_multichannel_data(s_pica_f, 8, "k", fs, "Fetal-based PiCA Results")
plot_multichannel_data(xden_pica_f, 8, "k", fs, "fECG after denoising by fetal-based PiCA")
plot_multichannel_data(s_pica_mf, 8, "b", fs, "Maternal-Fetal based PiCA Results")
plt.show()
