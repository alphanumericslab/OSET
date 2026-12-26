"""
eog_canceller_nsca - Removes ocular (EOG) artifacts from multichannel EEG by iterative
nonstationary component analysis (NSCA).

Revision History:
    2008: First release
    2024: Renamed from deprecated version EOGRemoval(); documentation update
    2026: Python implementation
    2026: The power envelope is sqrt(max(., 0)) of the smoothed power (a rounding-level negative
        value gave a NaN envelope); with 'top-few-gevd' and zero estimated components the
        reference is kept, with a warning (it became NaN); the error of an unknown
        num_comp_est_method names that input. Calls nsca (renamed from
        nonstationary_component_analysis; a rank-deficient covariance is regularized, results
        unchanged otherwise). The plot y-axes read 'Amplitude (units of the reference)' (they
        read mV, a unit the function does not assume)
    2026: th_method 'absolute' with an adapted reference ('top-gevd' or 'top-few-gevd') and
        num_itr > 1 raises a ValueError: the adapted reference is dimensionless, so an absolute
        threshold in the units of eog loses its meaning after the first iteration
    2026 (v5.1.0): A vector eog of any orientation is one reference channel (a column, shape
        (samples, 1), was taken as one-sample channels and failed in the envelope filter)

Authors:
    Reza Sameni, 2008-2026

References:
    [1] R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm for removing
        electroencephalogram ocular artifacts," Journal of Neuroscience Methods, vol. 225,
        pp. 97-105, 2014, doi:10.1016/j.jneumeth.2014.01.024.
    [2] R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace
        decomposition," IEEE Transactions on Signal Processing, vol. 58, no. 4, pp. 2363-2374,
        2010, doi:10.1109/TSP.2009.2037353.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import filtfilt, mround, prctile, std, var, wden
from oset.bss.nonstationary.nsca import nsca
from oset.generic.linear_algebra.dimension_estimation import dimension_estimation


def _sp(params, key):
    """Parameter key of shrinkage_params, given as a dict or as an object with attributes (the
    MATLAB struct)."""
    return params[key] if isinstance(params, dict) else getattr(params, key)


def eog_canceller_nsca(eeg, eog, fs, power_env_wlen, num_itr, th_method, th_value,
                       num_comp_est_method, shrinkage_method, shrinkage_params, adapt_reference,
                       flagplot=0):
    """Remove ocular (EOG) artifacts from multichannel EEG by iterative NSCA (deflation).

    Eye blinks and movements add large, transient, spatially correlated artifacts to the EEG.
    They are nonstationary: their power is concentrated in short segments, which can be located
    on an EOG reference. The method of Sameni and Gouy-Pailler (2014) uses this nonstationarity
    to separate the ocular subspace from the background EEG and to remove it by deflation
    [1, 2]. Each iteration:

    1. Detection: the power envelope of the reference (the RMS of the EOG channels, then the
       updated reference, see adapt_reference) is thresholded (th_method, th_value); the
       samples above the threshold are the high-EOG-power segments, the others the low-power
       segments.
    2. Separation: NSCA (nsca) computes the generalized eigenvectors of the EEG covariance over
       the high-power segments versus the covariance over the whole record. The components are
       sorted by the ratio of their energy in the EOG segments to their total energy, so the
       first ones span the ocular subspace.
    3. Dimension: the number of ocular components is fixed
       (shrinkage_params['num_noise_gevds']) or estimated from the eigenvalue spectrum of the
       normalized EEG in the high-power segments against the background-noise variance of the
       low-power segments (dimension_estimation, 'opt').
    4. Shrinkage: the ocular components are removed ('remove', a single step that reduces the
       rank of the data) or replaced by their residual after wavelet denoising ('wden': the
       smooth, large ocular waveform is estimated by wden and subtracted, the residual EEG is
       kept), and the EEG is reconstructed from the components.

    The iterations stop after num_itr steps or when the threshold leaves no high-power (or no
    low-power) sample. Delta and delta, the fraction of the EEG energy in the high-power
    segments, monitor the artifact reduction across iterations.

    Parameters
    ----------
    eeg : array_like
        Noisy EEG, channels x samples (any amplitude unit).
    eog : array_like or None
        EOG reference(s), channels x samples; a vector (any orientation: (samples,), (1, samples) or
        (samples, 1)) is one reference channel (any amplitude unit). The reference is the RMS over the
        EOG channels at each sample. None (or empty) uses the first EEG channel (not
        recommended).
    fs : float
        Sampling frequency (Hz).
    power_env_wlen : float
        Length of the moving-average window of the power envelope (s), applied forward and
        backward (see Notes).
    num_itr : int
        Maximum number of iterations (1 for shrinkage_method 'remove').
    th_method : {'absolute', 'envelope-mean-fraction', 'envelope-median-fraction', 'envelope-prctile'}
        Threshold of the high-power segment detection: th_value itself ('absolute'), th_value
        times the mean or the median of the envelope, or the th_value-th percentile of the
        envelope. With 'absolute', th_value is in the units of the reference, the units of eog
        (of eeg when eog is None); it needs adapt_reference 'no' when num_itr > 1 (a ValueError
        otherwise): with 'top-gevd' or 'top-few-gevd' the reference of the later iterations is
        built from the NSCA components, which are dimensionless (unit power), so an absolute
        threshold would be compared with a dimensionless envelope. The relative methods do not
        depend on the units of the reference.
    th_value : float
        Threshold value, interpreted according to th_method.
    num_comp_est_method : {'fixed', 'opt'}
        Number of ocular components denoised per iteration: shrinkage_params['num_noise_gevds']
        ('fixed') or estimated by dimension_estimation ('opt'). At most channels - 1, with a
        warning.
    shrinkage_method : {'remove', 'wden'}
        'remove': the ocular components are set to zero (num_itr must be 1); 'wden': wavelet
        denoising, see shrinkage_params.
    shrinkage_params : dict or object
        Method parameters (keys or attributes): 'num_noise_gevds' ('fixed'); 'TPTR', 'SORH',
        'SCAL', 'NUM', 'WNAME' ('wden', the inputs of wden in that order).
    adapt_reference : {'no', 'top-gevd', 'top-few-gevd'}
        Reference of the next iteration: the EOG reference ('no'), the first NSCA component
        ('top-gevd') or the RMS of the ocular components ('top-few-gevd'; in an iteration with
        zero estimated components the reference is kept, with a warning).
    flagplot : int, optional
        0 (default): no plot; 1: the reference, its envelope and the detected segments; 2: the
        same in three panels; 3: as 1, plus the plots of dimension_estimation ('opt').

    Returns
    -------
    eeg_refined : ndarray
        Denoised EEG, channels x samples (units of eeg).
    Delta : ndarray
        Dimensionless energy of the EEG in the high-power segments relative to its total energy,
        trace(X_h X_h') / trace(X X'), one value per completed iteration.
    delta : ndarray
        The same ratio per channel, iterations x channels.

    Raises
    ------
    ValueError
        For 'remove' with num_itr > 1, for 'absolute' with an adapted reference ('top-gevd' or
        'top-few-gevd') and num_itr > 1, and for an unknown method name.

    Notes
    -----
    - Actual EOG channels give a much better detection than the first EEG channel.
    - The power envelope is the square root of the squared reference smoothed by a moving
      average of round(power_env_wlen * fs) samples applied forward and backward (filtfilt): an
      effective triangular window of twice that length. Negative values of the smoothed power
      (rounding, edge extension of filtfilt) are set to 0 before the square root.
    - The thresholds and power_env_wlen depend on the recording (sampling rate, EOG amplitude,
      blink rate); they usually need tuning per dataset.
    - In 'opt', each EEG channel is normalized by its standard deviation over the low-power
      segments, so the background noise variance passed to dimension_estimation (that of the
      first channel) is about 1.

    References
    ----------
    [1] R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm for removing
        electroencephalogram ocular artifacts," Journal of Neuroscience Methods, 225:97-105,
        2014, doi:10.1016/j.jneumeth.2014.01.024.
    [2] R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace
        decomposition," IEEE Transactions on Signal Processing, 58(4):2363-2374, 2010,
        doi:10.1109/TSP.2009.2037353.

    Examples
    --------
    Two wavelet-denoising iterations, 4 ocular components per iteration, segments above twice
    the median envelope of the EOG; eeg (channels x samples) and eog (EOG channels x samples)
    recorded at fs = 250 Hz:

    >>> prm = {"num_noise_gevds": 4, "TPTR": "sqtwolog", "SORH": "s", "SCAL": "sln", "NUM": 6,
    ...        "WNAME": "sym5"}
    >>> eeg_clean, Delta, delta = eog_canceller_nsca(
    ...     eeg, eog, 250, 0.1, 2, "envelope-median-fraction", 2, "fixed", "wden", prm,
    ...     "top-few-gevd")  # doctest: +SKIP
    """
    # 'remove' is a single step (it leaves rank-deficient data for a further NSCA)
    if shrinkage_method == "remove" and num_itr > 1:
        raise ValueError("when shrinkage_method = 'remove', num_itr must be 1 (single step)")
    # An absolute threshold is in the units of eog: the adapted reference of the later iterations is dimensionless
    if th_method == "absolute" and adapt_reference != "no" and num_itr > 1:
        raise ValueError("th_method 'absolute' (a threshold in the units of eog) needs adapt_reference 'no' when "
                         "num_itr > 1: the adapted reference is dimensionless")
    eeg = np.atleast_2d(np.asarray(eeg, dtype=float))
    eog = eeg[:1] if eog is None or np.size(eog) == 0 else np.atleast_2d(np.asarray(eog, dtype=float))
    if 1 in eog.shape:
        eog = eog.reshape(1, -1)  # a vector of any orientation is one reference channel
    # the reference is the RMS of the EOG channels at each sample
    wlen = int(mround(fs * power_env_wlen))
    num_ch, num_samp = eeg.shape
    reference = np.sqrt(np.mean(eog ** 2, axis=0))
    eeg_refined = eeg
    Delta, delta = [], []
    t = np.arange(num_samp) / fs
    for itr in range(int(num_itr)):
        # power envelope of the reference: zero-phase moving average of its square (forward-backward,
        # an effective triangular window); max(., 0): the smoothed power can be slightly negative
        # (rounding, filtfilt's edge extension)
        env = np.sqrt(np.maximum(filtfilt(np.ones(wlen), [wlen], reference ** 2), 0))
        # high-EOG-power segments (the window of interest of NSCA) and low-power segments (background)
        if th_method == "absolute":
            th = th_value
        elif th_method == "envelope-mean-fraction":
            th = th_value * np.mean(env)
        elif th_method == "envelope-median-fraction":
            th = th_value * np.median(env)
        elif th_method == "envelope-prctile":
            th = prctile(env, th_value)
        else:
            raise ValueError("undefined power thresholding method")
        high = env > th
        low = env <= th
        if flagplot in (1, 3):
            plt.figure()
            plt.plot(t, reference, "b", linewidth=0.5)
            plt.plot(t, env, "r", linewidth=2)
            plt.plot(t[high], env[high], "k.")
            plt.grid(True)
            plt.legend(["Reference channel", "Power envelope", "Detected segments"])
            plt.ylabel("Amplitude (units of the reference)")
            plt.xlabel("time(s)")
        elif flagplot == 2:
            _, ax = plt.subplots(3, 1, sharex=True)
            ax[0].plot(t, reference, "k", linewidth=0.5)
            ax[0].set_ylabel("Amplitude (units of the reference)")
            ax[1].plot(t, env, "k", linewidth=2)
            ax[1].set_ylabel("Normalized Energy")
            ax[2].plot(t, high.astype(float), "k", linewidth=2)
            ax[2].set_ylabel("Activation Pulse")
            ax[2].set_xlabel("time(s)")
            for a in ax:
                a.grid(True)
        # nothing left to contrast: no artifact segment or no background segment
        if not high.any() or not low.any():
            break
        # fraction of the EEG energy in the high-power segments (all channels, then per channel);
        # it decreases as the ocular artifacts are removed
        Xh = eeg_refined[:, high]
        Delta.append(np.trace(Xh @ Xh.T) / np.trace(eeg_refined @ eeg_refined.T))
        delta.append(np.diag(Xh @ Xh.T) / np.diag(eeg_refined @ eeg_refined.T))
        # NSCA: GEVD of the covariance over the high-power segments vs the whole record; the
        # components are sorted by the energy ratio, the first ones span the ocular subspace
        y, _, A, *_ = nsca(eeg_refined, np.flatnonzero(high),
                                                       np.arange(num_samp))
        A = np.real(A)
        y = np.real(y)
        if num_comp_est_method == "fixed":
            n_den = int(_sp(shrinkage_params, "num_noise_gevds"))
        elif num_comp_est_method == "opt":
            # estimate the EOG dimensions embedded in background EEG noise; channels normalized
            # by their background (low-power) SD, so the noise variance is ~1
            normalized = ((eeg_refined - np.mean(eeg_refined, axis=1, keepdims=True))
                          / std(eeg_refined[:, low], axis=1)[:, None])
            n_den = int(dimension_estimation(normalized[:, high], var(normalized[0, low]),
                                             flagplot == 3)[5])
        else:
            raise ValueError("undefined method for estimating the number of components "
                             "(num_comp_est_method)")
        # keep at least one component: the EEG cannot be entirely ocular
        if n_den >= num_ch:
            warnings.warn("num_ch_den_per_itr more than or equal to the number of channels",
                          stacklevel=2)
            n_den = num_ch - 1
        if shrinkage_method == "remove":  # back-projection of the non-ocular components only
            eeg_refined = A[:, n_den:] @ y[n_den:]
        elif shrinkage_method == "wden":
            # wden extracts the smooth, large ocular waveform of each ocular component; the
            # residual (the EEG content of the component) is kept
            y_den = y.copy()
            for k in range(n_den):
                eog_est = wden(y_den[k], _sp(shrinkage_params, "TPTR"), _sp(shrinkage_params, "SORH"),
                               _sp(shrinkage_params, "SCAL"), int(_sp(shrinkage_params, "NUM")),
                               _sp(shrinkage_params, "WNAME"))
                y_den[k] = y_den[k] - eog_est
            eeg_refined = A @ y_den
        else:
            raise ValueError("undefined shrinkage method")
        # reference of the next iteration
        if adapt_reference == "top-gevd":
            reference = y[0]
        elif adapt_reference == "top-few-gevd":
            if n_den > 0:
                reference = np.sqrt(np.mean(y[:n_den] ** 2, axis=0))
            else:  # no component: the mean over none would give a NaN reference
                warnings.warn(f"No EOG component estimated in iteration {itr + 1}: the reference is kept.",
                              stacklevel=2)
        elif adapt_reference != "no":
            raise ValueError("Undefined reference adaptation method")
    return eeg_refined, np.asarray(Delta), np.asarray(delta)
