"""
erp_quantification - ERP quantification: areas of the event-related desynchronization (ERD) and
synchronization (ERS) events relative to a reference period.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    reference period and trigger rounded to samples; events end before the next event; empty
    outputs when there is no ERD or ERS event; confidence band mean +/- cof_intv*std of the
    reference period (it was cof_intv*sqrt(std)); column-vector ERPs accepted; Python port.
    Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python implementation
    2026: Reference period rounded in samples (was in seconds); events do not include the
        first sample of the next event; empty outputs when there is no ERD or ERS event; error
        when the reference period or the trigger falls outside the ERP, as in MATLAB (the slice
        was empty or wrapped around)
    2026: Confidence band mean +/- cof_intv*std of the reference period (was cof_intv*sqrt(std),
        which depended on the units of erp); the quant_erp limitation documented

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

References:
    [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and
        functional connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    [2] G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG synchronization and
        desynchronization: basic principles," Clinical Neurophysiology, vol. 110, no. 11,
        pp. 1842-1857, 1999. https://doi.org/10.1016/s1388-2457(99)00141-8

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround


def _events(idx):
    """Split increasing indexes into events (runs of consecutive indexes): an event starts where
    the index jumps; no index gives no event."""
    if idx.size == 0:
        return []
    sep = np.flatnonzero(np.r_[0, np.diff(idx)] != 1)
    return [idx[sep[i]:(sep[i + 1] if i + 1 < len(sep) else len(idx))] for i in range(len(sep))]


def erp_quantification(erp, fs, trigger_time, ref_per=None, cof_intv=None):
    """Areas of the event-related desynchronization (ERD) and synchronization (ERS) events.

    ERD and ERS are the decrease and the increase of the power of an EEG rhythm (e.g. mu or beta
    over the motor cortex around a movement) relative to a reference period before the event
    [1, 2]. The input is the time course of that power, e.g. the trigger-averaged band power of
    trigger_avg_erp. The method:

    1. Reference: the mean m and the standard deviation s (normalized by N - 1, as in MATLAB)
       of erp over the reference period ref_per around the trigger define the confidence band
       m +/- cof_intv * s.
    2. Detection: after the trigger, the samples at or below the lower edge are ERD samples and
       those at or above the upper edge ERS samples; runs of consecutive samples form the
       events.
    3. Area: for each event, the sum of the distances between the band edge and erp over its
       samples, divided by the number of its samples plus one (see Notes).

    quant_erp expresses erp in percent of the reference mean.

    Parameters
    ----------
    erp : array_like
        ERP time course, a vector; for quant_erp, a positive quantity such as a band-power
        envelope (see Notes).
    fs : float
        Sampling frequency (Hz).
    trigger_time : float
        Trigger time (s from the start of erp); the trigger is MATLAB sample
        round(trigger_time * fs) (1-based, index round(trigger_time * fs) - 1 here).
    ref_per : array_like, optional
        Reference period [-a, -b] relative to the trigger (s): the MATLAB samples
        round((trigger_time - a) * fs) to round((trigger_time - b) * fs). Default [-1.3, -0.3].
    cof_intv : float, optional
        Half-width of the confidence band, in standard deviations of erp over the reference
        period: the band is mean +/- cof_intv * std. Default 3.

    Returns
    -------
    erd_area : list of float
        ERD event areas, one per event in time order (empty if there is no ERD event); units of
        erp.
    ers_area : list of float
        ERS event areas, likewise.
    quant_erp : ndarray
        erp in percent of its reference-period mean, (erp / mean) * 100.

    Raises
    ------
    ValueError
        For non-scalar fs, trigger_time or cof_intv, or a reference period or trigger outside
        erp.

    Notes
    -----
    - The "area" of an event of n samples is sum(|erp - edge|) / (n + 1): the mean distance to
      the band edge times n / (n + 1) (half of it for a one-sample event); it is not multiplied
      by the sampling interval.
    - The detection and the areas are invariant to the units of erp: scaling erp by c scales the
      band and the areas by c and leaves the event samples unchanged.
    - quant_erp divides by the reference-period mean, so it is meaningful only for a positive
      quantity such as a band-power envelope (the usual ERD/ERS input). For a zero-mean voltage
      ERP the mean is near zero and the percentages blow up or change sign; use erd_area and
      ers_area instead.

    Examples
    --------
    ERD/ERS of the beta-band ERP of synchronized trials (trigger_avg_erp):

    >>> erp, _, trig_sec, _ = trigger_avg_erp(eeg, fs, "beta", onset_time, 2)  # doctest: +SKIP
    >>> erd_area, ers_area, pct = erp_quantification(erp, fs, trig_sec)  # doctest: +SKIP
    """
    ref_per = np.array([-1.3, -0.3]) if ref_per is None else np.asarray(ref_per, dtype=float)
    cof_intv = 3 if cof_intv is None else cof_intv
    if not (np.isscalar(fs) and np.isscalar(trigger_time) and np.isscalar(cof_intv)):
        raise ValueError("fs, trigger time and confidence interval coeff. have to be scalars")
    x = np.asarray(erp, dtype=float).ravel()
    # reference period in MATLAB (1-based) samples, inside the ERP
    lo = int(mround((trigger_time + ref_per[0]) * fs))
    hi = int(mround((trigger_time + ref_per[1]) * fs))
    if lo < 1 or hi > len(x) or mround(trigger_time * fs) < 1:  # index errors in MATLAB
        raise ValueError("the reference period and the trigger must be within the ERP "
                         f"(samples {lo} to {hi} of {len(x)})")
    # mean and confidence band (mean +/- cof_intv*sigma) of the reference period
    seg = x[lo - 1:hi]
    ref_val = np.mean(seg)
    s = np.std(seg, ddof=1)
    band = (ref_val - cof_intv * s, ref_val + cof_intv * s)
    quant_erp = x / ref_val * 100
    # samples from the trigger below (ERD) or above (ERS) the band
    after = x[int(mround(trigger_time * fs)) - 1:]
    erd = np.flatnonzero(after <= band[0])
    ers = np.flatnonzero(after >= band[1])
    # areas: distance from the band edge to erp, summed over each event and divided by its
    # length + 1 (as in the original toolbox)
    erd_area = [float((band[0] * len(e) - np.sum(after[e])) / (len(e) + 1)) for e in _events(erd)]
    ers_area = [float((np.sum(after[e]) - band[1] * len(e)) / (len(e) + 1)) for e in _events(ers)]
    return erd_area, ers_area, quant_erp
