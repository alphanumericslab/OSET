r"""The electrode-to-lead matrix of the standard ECG, used to simulate the effect of exchanged limb electrodes
on a 12-lead recording.

The 12 leads of the standard ECG are linear combinations of the potentials of nine electrodes: the right arm
(RA), the left arm (LA), the left leg (LL) and the six precordial electrodes (V1 to V6). With the electrode
potentials in a vector $e$ and the leads in a vector $x$,

$$x = A e,$$

where `ecg_electrode_to_lead_matrix` returns $A$ and its pseudo-inverse $A^{+}$. The pseudo-inverse maps a
recording back to its electrode potentials (relative to their average, which the leads do not see), so the
recording that *would have been obtained* with two electrodes exchanged is

$$x_{swap} = A P A^{+} x,$$

where $P$ permutes the electrodes. Exchanged limb electrodes are a common recording error, and each exchange
has a signature in the limb leads, which this example reproduces on a real 12-lead ECG.

What to look for: with the arm electrodes exchanged, lead I is inverted, leads II and III are exchanged, aVR and
aVL are exchanged, and aVF does not change; with the right arm and left leg electrodes exchanged, lead II is
inverted, leads I and III are exchanged and inverted, aVR and aVF are exchanged, and aVL does not change. The
precordial leads do not change in either case.

Reference: P. Kligfield et al. (2007), Recommendations for the standardization and interpretation of the
electrocardiogram: part I: the electrocardiogram and its technology, Circulation, 115(10), 1306-1324,
doi:10.1161/CIRCULATIONAHA.106.180200.

Python twin of matlab/examples/ecg/example_ecg_electrode_swap.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.modeling import ecg_electrode_to_lead_matrix

# %% [markdown]
# ## The matrix and the data
# The sample record ecg_0006 (PTB-XL, 12 leads in the order I, II, III, aVR, aVL, aVF, V1 to V6, 10 s at
# 500 Hz) is converted to mV with the ADC gains of the record. $A$ is 12 x 9 with rank 8: its rows sum to zero,
# and the 12 leads have only 8 independent combinations. `consistency` is the RMS difference (mV) between the
# recorded leads and their projection $A A^{+} x$ on the leads that nine electrodes can produce: it is at the
# level of the 1 uV resolution of the record, which shows that the recorded limb leads satisfy Einthoven's and
# Goldberger's relations.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]  # Hz
leads = (rec["data"] - rec["adc_zero"].T) / rec["adc_gain"].T  # mV
lead_names = rec["channel_names"]
t = np.arange(leads.shape[1]) / fs  # s
A, A_pinv = ecg_electrode_to_lead_matrix(12)
consistency = np.sqrt(np.mean((leads - A @ A_pinv @ leads) ** 2))  # mV
print(f"A: {A.shape[0]} x {A.shape[1]}, rank {np.linalg.matrix_rank(A)}")
print(f"RMS difference between the leads and their projection: {1e3 * consistency:.2f} uV")

# %% [markdown]
# ## Exchanging two electrodes
# The electrode columns are RA, LA, LL, V1 to V6. `swap_la_ra` and `swap_ra_ll` are the 12 x 12 matrices
# $A P A^{+}$ of the two exchanges, applied to the recorded leads.
# %%
electrodes = ["RA", "LA", "LL", "V1", "V2", "V3", "V4", "V5", "V6"]


def swap_matrix(first, second):
    """Lead-to-lead matrix of a recording with the electrodes first and second exchanged."""
    order = np.arange(len(electrodes))
    i, j = electrodes.index(first), electrodes.index(second)
    order[i], order[j] = j, i
    return A @ np.eye(len(electrodes))[order] @ A_pinv


swap_la_ra = swap_matrix("LA", "RA")
swap_ra_ll = swap_matrix("RA", "LL")
leads_la_ra = swap_la_ra @ leads  # mV
leads_ra_ll = swap_ra_ll @ leads  # mV

# %% [markdown]
# ## The signatures, numerically
# The largest difference (uV) between each lead of the exchanged recording and the lead (with its sign) that
# the textbook rule names.
# %%
x = dict(zip(lead_names, leads))
la_ra_rule = [-x["I"], x["III"], x["II"], x["aVL"], x["aVR"], x["aVF"]]
ra_ll_rule = [-x["III"], -x["II"], -x["I"], x["aVF"], x["aVL"], x["aVR"]]
err_la_ra = max(np.max(np.abs(leads_la_ra[k] - la_ra_rule[k])) for k in range(6))  # mV
err_ra_ll = max(np.max(np.abs(leads_ra_ll[k] - ra_ll_rule[k])) for k in range(6))  # mV
err_precordial = max(np.max(np.abs(leads_la_ra[6:] - leads[6:])), np.max(np.abs(leads_ra_ll[6:] - leads[6:])))
print(f"LA-RA exchange: largest difference from the rule {1e3 * err_la_ra:.2f} uV")
print(f"RA-LL exchange: largest difference from the rule {1e3 * err_ra_ll:.2f} uV")
print(f"precordial leads: largest change {1e3 * err_precordial:.2f} uV")

# %% [markdown]
# ## Arm electrodes exchanged
# The six limb leads over 2.5 s (mV): as recorded (gray) and with the LA and RA electrodes exchanged (red).
# What to look for: lead I is upside down (a negative P wave and QRS complex in lead I are the usual sign of
# this error), II and III have exchanged their waveforms, as have aVR and aVL; aVF is unchanged.
# %%


def plot_limb_leads(swapped, title):
    """The six limb leads as recorded and with two electrodes exchanged."""
    win = t < 2.5
    fig, ax = plt.subplots(2, 3, figsize=(13, 5.5), sharex=True, sharey=True, layout="constrained")
    for k, a in enumerate(ax.ravel()):
        a.plot(t[win], leads[k, win], color="0.6", linewidth=2.5, label="as recorded")
        a.plot(t[win], swapped[k, win], "r", linewidth=1, label="electrodes exchanged")
        a.set_title(f"lead {lead_names[k]}")
        a.grid(True)
    for a in ax[:, 0]:
        a.set_ylabel("amplitude (mV)")
    for a in ax[-1]:
        a.set_xlabel("time (s)")
    ax[0, 0].legend(loc="upper right", fontsize=8)
    fig.suptitle(title)


plot_limb_leads(leads_la_ra, "Limb leads with the left arm and right arm electrodes exchanged")

# %% [markdown]
# ## Right arm and left leg electrodes exchanged
# The same six leads with the RA and LL electrodes exchanged (red). What to look for: lead II is upside down,
# I and III are exchanged and upside down, aVR and aVF have exchanged their waveforms (aVR is now upright, which
# it never is in a correctly recorded sinus rhythm); aVL is unchanged.
# %%
plot_limb_leads(leads_ra_ll, "Limb leads with the right arm and left leg electrodes exchanged")
plt.show()
