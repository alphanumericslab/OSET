"""
pace_spike_classify - Chamber of each pacemaker stimulus (atrial, ventricular,
biventricular) and the paced kind of each beat, from the timing of the stimuli
relative to the QRS complexes.

Each spike is attached to the first beat whose reference point (QRS onset when
given, else R peak) follows it by at most `max_lead_ms` (a spike may also fall up to
`after_ms` after the reference point, as in pseudo-fusion). The beats are searched on
their R peaks, which must be finite and increasing; the QRS onset only sets the window
(a QRS onset is assumed not to lie after its R peak). A ventricular stimulus is
followed at once by the QRS complex it captures; an atrial stimulus precedes it by an
AV delay. Hence, with the QRS onset q of the beat:
    ventricular   q - spike <= v_lead_ms (and >= -after_ms)
    atrial        v_lead_ms < q - spike <= max_lead_ms
With the R peak R only (no QRS onset), the paced QRS is wide and its R peak late, so
the last spike of the beat is ventricular when R - spike <= v_lead_r_ms; each earlier
spike is then atrial when it precedes the last one by more than `bv_ms`, else
ventricular. When the last spike is farther from R, all spikes of the beat keep an
unknown chamber. Two ventricular spikes not more than
`bv_ms` apart are the two stimuli of a biventricular pacemaker ('If two spikes were
recorded within 50ms of each other, they were deemed to be two ventricular spikes',
Jennings et al. 2009). A spike attached to no beat (e.g. a stimulus that does not
capture) has an unknown chamber.

A spike inside the QRS complex of a beat with a known QRS onset, i.e. more than
`after_ms` after that onset but not more than `after_ms` after the beat's R peak (the
QRS end is not an input, so the R peak bounds the QRS here), is attached to no beat
(unknown chamber): it is a late ventricular stimulus (pseudo-fusion, or one that falls
in the refractory period and does not capture), and attaching it to the next beat, as
an early atrial stimulus, would be wrong. With the R peak only (no QRS onset) no spike
can be told to lie inside the QRS, and the rule does not apply.

With the QRS offsets (`qrs_offsets`, optional) the rule covers the whole QRS: a spike more
than `after_ms` after the R peak of a beat and not after that beat's QRS offset (a stimulus
in the S wave of a wide QRS) is attached to no beat either. Without them (the default) such
a spike is attached to the next beat when that beat follows within `max_lead_ms`, and is
called atrial when its QRS onset is more than `v_lead_ms` away.

A spike inside a QRS (by either rule) has the timing of a ventricular stimulus that did
not capture the beat it lies in (pseudo-fusion). `in_qrs_chamber` names its chamber:
'unknown' (default; no source reviewed prints the rule, so the reading that claims least)
or 'ventricular'. Either way the spike is attached to no beat and the beat is not paced
by it.

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET, with a MATLAB port kept
        in sync.
    2026: The beat of a spike is searched on the R peaks (the QRS onsets, which may be
        missing for some beats, only set the window; a binary search on the mixed onsets
        and R peaks could miss a beat); R peaks that are not finite and increasing raise
        ValueError.
    2026: A spike inside the QRS of a beat (more than after_ms after its QRS onset, not more
        than after_ms after its R peak) is attached to no beat (unknown chamber); it was
        attached to the next beat, where it was called atrial whenever RR < max_lead_ms.
    2026 (v5.1.0): New optional input qrs_offsets: a spike after the R peak and not after the QRS
        offset of a beat is attached to no beat (without it, the default, nothing changes: such
        a spike is attached to the next beat).
    2026 (v5.1.0): New optional input in_qrs_chamber ('unknown' default, or 'ventricular'): the
        chamber of a spike inside a QRS (pseudo-fusion); the spike stays attached to no beat.

Authors:
    Reza Sameni, 2026: Python version and MATLAB port

References:
    M. Jennings, B. Devine, S. Luo, P. W. Macfarlane, Enhanced software based detection
    of implanted cardiac pacemaker stimuli, Computers in Cardiology 2009;36:833-836:
    two ventricular stimuli within 50 ms = biventricular pacing.
    J. A. A. Fairweather, P. Johnston, S. Luo, P. W. Macfarlane, Computer analysis of
    implanted cardiac pacemaker rhythm, Computers in Cardiology 2007;34:193-196:
    biventricular stimuli 2.28 to 10.95 ms apart, doi:10.1109/CIC.2007.4745454.
    The timing windows v_lead_ms, v_lead_r_ms, max_lead_ms and after_ms are design
    choices (not from a printed source).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def pace_spike_classify(spikes, r_peaks, fs, qrs_onsets=None, v_lead_ms=50.0, v_lead_r_ms=120.0,
                        max_lead_ms=400.0, after_ms=10.0, bv_ms=50.0, qrs_offsets=None,
                        in_qrs_chamber="unknown"):
    """Chamber of each pace spike and paced kind of each beat (method in the module docstring).

    Parameters
    ----------
    spikes : array_like of int
        0-based sample indexes of the pace spikes, increasing (e.g. from
        `pace_spike_detect`).
    r_peaks : array_like of int
        0-based R-peak sample of each beat, finite and increasing; otherwise ValueError
        is raised.
    fs : float
        Sampling frequency (Hz).
    qrs_onsets : array_like, optional
        0-based QRS onset sample of each beat, one per R peak (NaN or None where
        unknown). Default: all unknown.
    v_lead_ms : float, optional
        Largest spike-to-QRS-onset interval (ms) of a ventricular stimulus. Default 50.
    v_lead_r_ms : float, optional
        Largest spike-to-R-peak interval (ms) of a ventricular stimulus when the QRS
        onset is unknown. Default 120.
    max_lead_ms : float, optional
        Largest interval (ms) from a spike to the beat it belongs to. Default 400.
    after_ms : float, optional
        Latest a spike may fall after the QRS onset (or R peak) of its beat (ms); a
        later spike up to after_ms after the R peak of a beat with a known QRS onset
        lies inside its QRS and is attached to no beat. Default 10.
    bv_ms : float, optional
        Ventricular spikes at most this far apart (ms) are biventricular. Default 50.
    qrs_offsets : array_like, optional
        0-based QRS offset sample of each beat, one per R peak (NaN or None where
        unknown). A spike more than after_ms after the R peak of a beat and not after its
        QRS offset lies inside that QRS and is attached to no beat. Default: None (all
        unknown: such a spike is attached to the next beat, if within max_lead_ms).
    in_qrs_chamber : {"unknown", "ventricular"}, optional
        Chamber given to a spike that lies inside the QRS of a beat (attached to no beat by
        the rules above): "unknown" (default) or "ventricular" (a ventricular stimulus that
        did not capture, pseudo-fusion). The beat is not paced by it in either case
        (beat_of_spike -1, beat_paced unchanged). Any other value raises ValueError.

    Returns
    -------
    chamber : list of str
        Per spike: 'atrial', 'ventricular', 'biventricular' or 'unknown'.
    beat_of_spike : ndarray of int
        Per spike: the 0-based beat it belongs to, -1 for none (also for a spike inside
        the QRS of a beat, whatever `in_qrs_chamber`; see the module docstring).
    beat_paced : list
        Per beat: None (no spike), 'atrial', 'ventricular', 'av', 'biventricular'
        (biventricular, with or without an atrial spike) or 'unknown' (spikes of unknown
        chamber only).
    """
    if in_qrs_chamber not in ("unknown", "ventricular"):
        raise ValueError(f"pace_spike_classify: in_qrs_chamber {in_qrs_chamber!r} is not 'unknown' or 'ventricular'")
    spikes = np.asarray(spikes, dtype=float).ravel()
    r = np.asarray(r_peaks, dtype=float).ravel()
    nb = r.size
    if not np.all(np.isfinite(r)):
        raise ValueError("pace_spike_classify: r_peaks must be finite")
    if nb > 1 and not np.all(np.diff(r) > 0):
        raise ValueError("pace_spike_classify: r_peaks must be increasing")
    if qrs_onsets is None:
        q = np.full(nb, np.nan)
    else:
        q = np.array([np.nan if v is None else float(v) for v in qrs_onsets], dtype=float)
    if qrs_offsets is None:
        off = np.full(nb, np.nan)
    else:
        off = np.array([np.nan if v is None else float(v) for v in qrs_offsets], dtype=float)
        if off.size != nb:
            raise ValueError("pace_spike_classify: qrs_offsets must have one value per R peak")
    # Samples per ms; the reference point of a beat is its QRS onset, else its R peak.
    ms = fs / 1000.0
    ref = np.where(np.isnan(q), r, q)
    chamber = ["unknown"] * spikes.size
    beat_of = -np.ones(spikes.size, dtype=int)  # -1: no beat
    # Beat of each spike: the first beat whose reference point is at most after_ms before the spike, if it follows
    # the spike by at most max_lead_ms. The search starts on the R peaks (increasing; a reference point never lies
    # after its R peak), then steps over the beats whose QRS onset is still too early. A beat stepped over has its QRS
    # onset more than after_ms before the spike and its R peak at most after_ms before it: the spike lies inside that
    # beat's QRS and is attached to no beat. So is a spike after the R peak of the previous beat that is not after
    # that beat's QRS offset, when the offset is given.
    for j, s in enumerate(spikes):
        k0 = k = int(np.searchsorted(r, s - after_ms * ms, side="left"))
        while k < nb and ref[k] < s - after_ms * ms:    # QRS onset more than after_ms before the spike
            k += 1
        if (k0 > 0 and s <= off[k0 - 1]) or k != k0:    # late inside the QRS of the previous beat, or inside the
            chamber[j] = in_qrs_chamber                 # QRS of a beat stepped over: no beat; chamber as asked
            continue
        if k < nb and ref[k] - s <= max_lead_ms * ms:
            beat_of[j] = k
    beat_paced = [None] * nb
    for k in range(nb):
        idx = np.flatnonzero(beat_of == k)
        if idx.size == 0:
            continue
        # With the QRS onset: a spike close before it is ventricular (it captures the QRS), an earlier one atrial.
        if not np.isnan(q[k]):
            for j in idx:
                chamber[j] = "ventricular" if q[k] - spikes[j] <= v_lead_ms * ms else "atrial"
        # R peak only: the last spike is ventricular when close enough before the late R peak of a paced QRS;
        # earlier spikes are atrial when more than bv_ms before it, else ventricular. Otherwise all stay unknown.
        else:
            last = idx[-1]
            if r[k] - spikes[last] <= v_lead_r_ms * ms:
                chamber[last] = "ventricular"
                for j in idx[:-1]:
                    if spikes[last] - spikes[j] > bv_ms * ms:
                        chamber[j] = "atrial"
                    else:
                        chamber[j] = "ventricular"
        # Two or more ventricular spikes within bv_ms: the two stimuli of a biventricular pacemaker.
        vent = [j for j in idx if chamber[j] == "ventricular"]
        if len(vent) >= 2 and spikes[vent[-1]] - spikes[vent[0]] <= bv_ms * ms:
            for j in vent:
                chamber[j] = "biventricular"
        # Paced kind of the beat from the chambers of its spikes.
        kinds = {chamber[j] for j in idx}
        if "biventricular" in kinds:
            beat_paced[k] = "biventricular"
        elif "ventricular" in kinds and "atrial" in kinds:
            beat_paced[k] = "av"
        elif "ventricular" in kinds:
            beat_paced[k] = "ventricular"
        elif "atrial" in kinds:
            beat_paced[k] = "atrial"
        else:
            beat_paced[k] = "unknown"
    return chamber, beat_of, beat_paced
