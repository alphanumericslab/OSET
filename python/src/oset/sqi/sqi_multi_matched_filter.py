"""
sqi_multi_matched_filter - Signal quality index based on the output envelope of three
fixed-template matched filters and the beat-to-beat variability of that envelope.

Each channel is passed through three matched filters (correlations with time-reversed
templates), each normalized by the square root of the template energy times the channel
energy, so that the outputs are normalized cross-correlations. The templates model the QRS
complex: a Gaussian, its first derivative and a Gaussian with two negative side lobes
(template types 0 and 1), or a Gaussian of given width and its first two derivatives
(type 2). Their combined envelope r = sqrt(r1^2 + r2^2 + r3^2) responds to QRS complexes of
any polarity and of mono- or biphasic shape. Each output is aligned as in
peak_det_matched_filter: with w = round(L/2) for a template of L samples, r[n] is the
correlation with template sample L - w + 1 (1-based) placed at sample n, i.e. the center sample
w of an odd template (r peaks at the center of a QRS that matches it) and sample w + 1 = L/2 + 1,
the later of the two middle samples, of an even template (the first-difference template of
types 0 and 1, whose center lies half a sample earlier). The local peaks of r are detected at
the expected heart rate f (peak_det_local_search), and two scores rate each channel:

- score1: median of r in the pulses of LL samples around the detected peaks over the median
  of r elsewhere (LL: the longest template), a spike-to-background ratio;
- score2: the blocks of r of 2 LL samples around the peaks (the first and last beats and the
  beats closer than LL samples to the record ends excluded) are scaled by std(r), and score2
  is one over the mean across samples of their standard deviation across beats: high when
  the envelope repeats from beat to beat.

Channels are ranked by decreasing score, and the R-peak trains of the best channel by each
score are returned. A channel without energy (all zeros) or containing a NaN sample has no
defined score: it gets NaN for both scores, no peaks, and is ranked last. The method was developed for channel selection in noninvasive fetal ECG
recordings (Biglari and Sameni 2016).

Revision History:
    2015: First release
    2023: Renamed from deprecated version ChannelIndex12
    2026: Python implementation (0-based ranks)
    2026: Adult templates (template_type 1; the fetal templates widened about 1.4 times, by the
        maintainer); the Gaussian templates of template_params are template_type 2 (they were
        type 1, and type 2 raised an error); unknown types raise an error.
    2026: Beats whose score-2 block leaves the record are skipped (they raised IndexError).
    2026: Matched-filter alignment w = round(L/2), as in peak_det_matched_filter (it was
        floor(L/2)): for odd templates the outputs, the envelope and the R-peaks were one sample
        late; even templates are unchanged (aligned on sample L/2 + 1).
    2026 (v5.1.0): A channel of zero energy or with a NaN sample gets NaN scores and is ranked
        last, as every channel with a NaN score (a dead channel was ranked best and its peaks
        returned; MATLAB raised an error); peaks1/peaks2 are empty when no channel has a score.

Authors:
    Reza Sameni, 2008-2026

References:
    H. Biglari, R. Sameni, Fetal motion estimation from noninvasive cardiac signal recordings,
    Physiological Measurement 2016;37(11):2003-2023, doi:10.1088/0967-3334/37/11/2003

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter

from oset._compat import colon, conv_same, mround, std
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.sqi._common import as_matrix, rank_nan_last


def _templates(fs, template_type, beat_onset, beat_offset, beat_std):
    """The three QRS templates of a template type and their time axes (s).

    Returns the first time axis, the three time axes (the differenced templates are shifted by
    half a sample per difference, for plotting) and the three templates.
    """
    if template_type == 0:  # fetal ECG: narrow templates
        t1 = colon(-0.02, 1 / fs, 0.02)
        template1 = np.exp(-t1 ** 2 / 0.007 ** 2)
        template2 = np.diff(np.exp(-t1 ** 2 / 0.007 ** 2))
        template3 = (-0.2 * np.exp(-(t1 + 0.007) ** 2 / 0.005 ** 2) + np.exp(-t1 ** 2 / 0.005 ** 2)
                     - 0.2 * np.exp(-(t1 - 0.007) ** 2 / 0.005 ** 2))
        return t1, (t1, t1[1:] - 1 / (2 * fs), t1), (template1, template2, template3)
    if template_type == 1:  # adult ECG: the fetal templates widened about 1.4 times
        t1 = colon(-0.03, 1 / fs, 0.03)
        template1 = np.exp(-t1 ** 2 / 0.01 ** 2)
        template2 = np.diff(np.exp(-t1 ** 2 / 0.01 ** 2))
        template3 = (-0.2 * np.exp(-(t1 + 0.01) ** 2 / 0.007 ** 2) + np.exp(-t1 ** 2 / 0.007 ** 2)
                     - 0.2 * np.exp(-(t1 - 0.01) ** 2 / 0.007 ** 2))
        return t1, (t1, t1[1:] - 1 / (2 * fs), t1), (template1, template2, template3)
    if template_type == 2:  # Gaussian of the given width and STD and its first two derivatives
        t1 = colon(beat_onset, 1 / fs, beat_offset)
        template1 = np.exp(-t1 ** 2 / beat_std ** 2)
        return t1, (t1, t1[1:] - 1 / (2 * fs), t1[2:] - 1 / fs), (
            template1, np.diff(template1), np.diff(template1, 2))
    raise ValueError(f"Unknown template_type {template_type} (0, 1 or 2)")


def _matched(xx, template):
    """Normalized matched filter output of one channel and one template.

    Correlation with the template (filter by the time-reversed template), normalized by
    sqrt(template energy x channel energy), then advanced by w - 1 samples, w = round(L/2), and
    cropped to the record length, so that r[n] is aligned on template sample L - w + 1 (1-based;
    the center of an odd template; as peak_det_matched_filter).
    """
    N = len(xx)
    h = template[::-1]
    w = int(mround(len(template) / 2))
    r = lfilter(h, [np.sqrt(np.sum(h ** 2) * np.sum(xx ** 2))],
                np.concatenate([xx, np.zeros(w - 1)]))
    return r[w - 1:N + w - 1]


def sqi_multi_matched_filter(x, f, fs, num_peak_det_itr=None, template_type=None,
                             template_params=None, plot_templates=None):
    """Multi-template matched filter SQI (see the module docstring for the method).

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    f : float
        Rough estimate of the heart rate (Hz), e.g. 72/60 = 1.2 for 72 bpm.
    fs : float
        Sampling frequency (Hz).
    num_peak_det_itr : int, optional
        Number of iterations of the peak detector. Default 1.
    template_type : int, optional
        Template set. Default 0.

        - 0: fetal ECG, over t = -0.02 ... 0.02 s (t in s): exp(-t^2/0.007^2), its first
          difference, and exp(-t^2/0.005^2) with two side lobes -0.2 exp(-(t -/+ 0.007)^2/0.005^2);
        - 1: adult ECG, the fetal templates widened about 1.4 times, over t = -0.03 ... 0.03 s:
          exp(-t^2/0.01^2), its first difference, and exp(-t^2/0.007^2) with side lobes
          -0.2 exp(-(t -/+ 0.01)^2/0.007^2);
        - 2: exp(-t^2/QRS_std^2) over t = -QRS_width/2 ... QRS_width/2 and its first two
          differences, set by template_params.
    template_params : array_like, optional
        [QRS_width, QRS_std] (s), the total length of the template and the width parameter of
        the Gaussian; template_type 2 only. Default [0.06, 0.01].
    plot_templates : bool, optional
        Plot the templates. Default False.

    Returns
    -------
    score1, score2 : ndarray
        Quality scores of each channel (dimensionless: the matched filter outputs are normalized by
        the template and signal energies): the spike-to-background ratio, and the inverse
        beat-to-beat variability of the envelope (NaN when no beat block is left, inf with one
        block). Both are NaN for a channel of zero energy (e.g. all zeros) or with a NaN sample.
    peaks1, peaks2 : ndarray
        R-peak impulse trains (samples,) of the best channel by score1 and by score2; empty when
        every channel has a NaN score.
    rank1, rank2 : ndarray of int
        0-based channel rankings by score1 and score2 (descending; channels with a NaN score
        last).
    """
    num_peak_det_itr = 1 if num_peak_det_itr is None else num_peak_det_itr
    template_type = 0 if template_type is None else template_type
    if template_type != 0 and template_params is not None and np.size(template_params) > 0:
        param = np.ravel(template_params)
        beat_onset, beat_offset, beat_std = -param[0] / 2, param[0] / 2, param[1]
    else:
        beat_onset, beat_offset, beat_std = -0.03, 0.03, 0.01
    _, times, templates = _templates(fs, template_type, beat_onset, beat_offset, beat_std)
    if plot_templates:
        plt.figure()
        for t, tmp in zip(times, templates):
            plt.plot(t, tmp)
        plt.grid(True)
        plt.legend(["template #1", "template #2", "template #3"])
        plt.title("R-peak detection matched filter templates")

    x = as_matrix(x)
    L, N = x.shape
    score1 = np.zeros(L)
    score2 = np.zeros(L)
    ppeaks = np.zeros((L, N))
    LL = max(len(t) for t in templates)
    for i in range(L):
        xx = x[i]
        # A dead channel (zero energy) or a NaN sample: the normalization is 0/0, no score
        if not np.sum(xx ** 2) > 0:
            score1[i] = score2[i] = np.nan
            continue
        # Envelope of the three outputs: responds to QRS complexes of either polarity and of mono-
        # or biphasic shape
        r = np.sqrt(sum(_matched(xx, t) ** 2 for t in templates))
        ppeaks[i], _ = peak_det_local_search(r, f / fs, 1, num_peak_det_itr)
        # First score: median envelope in the R-peak pulses (LL samples) over the median elsewhere
        pulses = conv_same(ppeaks[i], np.ones(LL))
        score1[i] = np.median(r[pulses == 1]) / np.median(r[pulses == 0])
        # Second score: blocks of the envelope of 2*LL samples around the R-peaks, scaled by
        # std(r); one over the mean (across samples) of their standard deviation across beats,
        # high when the envelope repeats from beat to beat
        I = np.flatnonzero(ppeaks[i] == 1)[1:-1]  # first and last beats excluded
        I = I[(I - LL >= 0) & (I + LL <= N)]  # and the beats closer than LL samples to the borders
        blocks = np.zeros((len(I), 2 * LL))
        for k, p in enumerate(I):
            blocks[k] = r[p - LL:p + LL] / std(r)
        score2[i] = 1 / np.mean(std(blocks, axis=0))
    # Rank the channels by decreasing score and return the R-peaks of the best channel by each
    # (channels with a NaN score last; no peaks when no channel has a score)
    rank1 = rank_nan_last(score1, "descend")
    rank2 = rank_nan_last(score2, "descend")
    peaks1 = ppeaks[rank1[0]] if not np.isnan(score1[rank1[0]]) else np.zeros(0)
    peaks2 = ppeaks[rank2[0]] if not np.isnan(score2[rank2[0]]) else np.zeros(0)
    return score1, score2, peaks1, peaks2, rank1, rank2
