"""
atrial_activity_spectrum - Dominant frequency and organisation index of the atrial
activity of a QRS-T-cancelled multilead ECG, per channel.

The residual of every channel (masked QRS intervals linearly interpolated) is
detrended, Hann-windowed and zero-padded to a resolution of `nfft_hz`; its power
spectrum in `band_hz` gives the dominant frequency (DF, the frequency of the largest
power) and the organisation index (OI): the power in bands of `peak_bw_hz` centred on
the DF and its harmonics (up to `n_harmonics`, within the band) over the total power
in the band. A regular atrial activity (flutter waves, a fast regular atrial
tachycardia) concentrates its power at the DF and its harmonics (OI near 1);
fibrillatory waves spread it (low OI). The relative atrial power (the residual's
power in the band outside the masked samples over the original ECG's power there)
is returned to tell a residual with atrial waves from an empty one.

Everett et al. (2001) define the OI on the whole spectrum with the first four
harmonic peaks; here both the peak areas and the total are restricted to `band_hz`,
the band of the atrial activity on the surface ECG (Bollmann et al. 2006). For a DF of
3 Hz or more a fourth harmonic lies at or above the upper edge of the default band,
so the default `n_harmonics` counts three.

Inputs are channels x samples arrays sampled at `fs` Hz; frequencies are in Hz. A
channel with no power in the band returns NaN.

Revision History:
    2026: First release (ecg-diagnosis project, R90); help text and comments revised (OSET review)
    2026: A single channel given as an n x 1 column (residual or original) was read as n channels of one sample;
        it is now one channel, as in MATLAB.

Authors:
    Reza Sameni, 2026

References:
    Everett TH, Kok LC, Vaughn RH, Moorman JR, Haines DE. Frequency domain algorithm
    for quantifying atrial fibrillation organization to increase defibrillation
    efficacy. IEEE Trans Biomed Eng 2001;48(9):969-978. doi:10.1109/10.942586
    (organisation index: DF and harmonic peak areas over the total area).
    Bollmann A, Husser D, Mainardi L, Lombardi F, Langley P, Murray A, Rieta JJ,
    Millet J, Olsson SB, Stridh M, Sornmo L. Analysis of surface electrocardiograms in
    atrial fibrillation: techniques, research, and clinical applications. Europace
    2006;8(11):911-926. doi:10.1093/europace/eul113 (dominant atrial frequency of the
    surface ECG, 3-12 Hz).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def atrial_activity_spectrum(residual, fs, mask=None, band_hz=(3.0, 12.0), peak_bw_hz=1.0, n_harmonics=3,
                             nfft_hz=0.05, original=None):
    """Dominant frequency and organisation index of the atrial activity per channel.

    Parameters
    ----------
    residual : array_like
        Channels x samples, the ECG with the QRS-T complexes cancelled (a 1-D array is one channel).
    fs : float
        Sampling frequency (Hz).
    mask : array_like of bool, optional
        Samples where the residual is not reliable (interpolated across).
    band_hz : tuple of float, optional
        Analysis band (Hz). Default (3, 12) (Bollmann et al. 2006).
    peak_bw_hz : float, optional
        Width of the band around the DF and each harmonic (Hz). Default 1 (Everett et al. 2001).
    n_harmonics : int, optional
        Number of harmonics counted with the DF (1 = DF only). Default 3.
    nfft_hz : float, optional
        Frequency resolution of the zero-padded spectrum (Hz); the FFT length is the next power of two of
        max(samples, fs / nfft_hz). Default 0.05.
    original : array_like, optional
        Channels x samples ECG before cancellation, for the relative atrial power.

    Returns
    -------
    df_hz : ndarray
        Dominant frequency per channel (Hz), NaN when the channel has no power in the band.
    oi : ndarray
        Organisation index per channel (0-1, unitless), NaN when the channel has no power in the band.
    rel_power : ndarray
        Band power of the residual over that of `original` outside the mask (NaN
        without `original`).

    Examples
    --------
    Atrial flutter at 5 Hz (300 per minute) gives a DF of about 5 Hz (the nearest FFT bin) and an OI near 1:

    >>> fs = 500.0
    >>> t = np.arange(int(10 * fs)) / fs
    >>> df, oi, _ = atrial_activity_spectrum(np.sin(2 * np.pi * 5.0 * t), fs)
    >>> round(float(df[0]), 1), round(float(oi[0]), 2)
    (5.0, 1.0)
    """
    r = np.atleast_2d(np.asarray(residual, dtype=float))
    # A single channel in either orientation (n x 1 column as well): one row, as MATLAB's isvector.
    if r.shape[1] == 1:
        r = r.T
    nch, n = r.shape
    mask = np.zeros(n, dtype=bool) if mask is None else np.asarray(mask, dtype=bool).ravel()
    idx = np.arange(n)
    good = ~mask
    # Fill the masked (QRS) samples by linear interpolation so that their residue does not enter the spectrum.
    y = r.copy()
    if mask.any() and good.sum() >= 2:  # linear interpolation needs two points
        for c in range(nch):
            y[c, mask] = np.interp(idx[mask], idx[good], r[c, good])
    # FFT length: a power of two, at least the record and at least fs / nfft_hz, so the bin spacing is <= nfft_hz.
    nfft = int(2 ** np.ceil(np.log2(max(n, fs / nfft_hz))))
    f = np.fft.rfftfreq(nfft, 1.0 / fs)
    win = np.hanning(n)
    inb = (f >= band_hz[0]) & (f <= band_hz[1])
    df = np.full(nch, np.nan)
    oi = np.full(nch, np.nan)
    rel = np.full(nch, np.nan)
    for c in range(nch):
        # Remove the least-squares line (baseline drift) before the Hann window.
        s = y[c] - np.polyval(np.polyfit(idx, y[c], 1), idx)
        P = np.abs(np.fft.rfft(s * win, nfft)) ** 2
        tot = P[inb].sum()
        # No power in the band: an empty channel, DF and OI stay NaN.
        if tot <= 0:
            continue
        # Dominant frequency: the in-band bin of largest power.
        k = np.flatnonzero(inb)[np.argmax(P[inb])]
        df[c] = f[k]
        # Organisation index: in-band power within peak_bw_hz / 2 of the DF and its harmonics over the total band power;
        # harmonics whose band lies wholly above the analysis band are not counted.
        num = 0.0
        for h in range(1, n_harmonics + 1):
            fc = h * f[k]
            if fc > band_hz[1] + peak_bw_hz / 2:
                break
            sel = inb & (np.abs(f - fc) <= peak_bw_hz / 2)
            num += P[sel].sum()
        oi[c] = num / tot
        # Relative atrial power: both signals detrended alike and zeroed on the mask, so that the ratio compares the
        # same unmasked samples.
        if original is not None:
            o = np.atleast_2d(np.asarray(original, dtype=float))
            if o.shape[1] == 1:  # a single channel as a column
                o = o.T
            o = o[c]
            o = o - np.polyval(np.polyfit(idx, o, 1), idx)
            Po = np.abs(np.fft.rfft(np.where(good, o, 0.0) * win, nfft)) ** 2
            Pr = np.abs(np.fft.rfft(np.where(good, s, 0.0) * win, nfft)) ** 2
            rel[c] = Pr[inb].sum() / Po[inb].sum() if Po[inb].sum() > 0 else np.nan
    return df, oi, rel
