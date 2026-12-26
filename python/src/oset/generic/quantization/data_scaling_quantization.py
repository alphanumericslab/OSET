"""
data_scaling_quantization - Scale, saturate and quantize multichannel data to signed integers
(e.g. before writing WFDB files), with the quantization SNR of each channel.

Revision History:
    2023: First release (DataScalingQuantization)
    2026: Renamed (snake_case); Python implementation. The saturated/clipped data are quantized
          (the unsaturated data were quantized); 'clip' clips both polarities.
    2026-12-24: quant_bits is an integer from 2 to 54 (MIN_BITS to MAX_BITS): above 54 bits the limits
          are not exact in double precision and a finite sample could reach the reserved missing code,
          1 bit leaves only the code 0; the limit is computed with integer arithmetic and the codes are
          kept within [-max_amp, max_amp], so a finite sample never maps to -2^(quant_bits-1); a vector
          in any orientation (1-D, row or column) is one channel, returned as a 1 x samples row

    2026 (v5.1.0): A NaN sample is written as the missing-sample code -2^(quant_bits-1) and left out
          of the bias, the limiter, the gain and the SNRs (one NaN made the gain NaN and set every code
          of the channel to an undefined value); +/-Inf samples are written as +/- max_amp and left out
          of the same statistics; num_quant_levs counts the finite values.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround, std

#: the fewest quantization bits: 1 bit leaves only the code 0 in the symmetric range [-max_amp, max_amp]
MIN_BITS = 2
#: the most quantization bits: every integer up to 2^53 is exact in double precision (53-bit significand), so
#: the limit 2^(quant_bits-1) - 1 and the scaled samples are exact up to 54 bits
MAX_BITS = 54


def data_scaling_quantization(data, method, params):
    """Scale, saturate and quantize multichannel data to signed integers.

    Converts floating-point multichannel data (e.g. ECG leads) to b-bit signed integers, as
    needed before writing WFDB or other integer-format files, and reports the resulting
    quantization SNR of each channel. Each channel is processed independently: (1) its mean
    is optionally removed (returned in ``bias``); (2) its amplitude is optionally limited,
    either softly by a hyperbolic tangent at ``k_sigma_sat`` standard deviations
    ('tanh_sat'), which compresses rare large excursions (artifacts, pacing spikes) while
    leaving the bulk of the samples almost linear, or by hard clipping at ``+/- clip_level``
    ('clip'); (3) it is scaled by the gain ``max_amp / max|saturated channel|``, so that the
    full integer range ``[-max_amp, max_amp]`` is used, and rounded (halves away from zero,
    as MATLAB). Limiting the amplitude before scaling gives the typical samples more
    quantization levels (a higher SNR for the bulk of the signal) at the cost of distorting
    the excursions beyond the saturation level.

    Missing and infinite samples: a NaN sample is a missing sample. It is left out of the mean,
    the standard deviation, the gain and the SNRs of its channel, and it is written as the
    reserved missing-sample code -2^(quant_bits-1) (the WFDB convention), so one missing sample
    does not affect the other samples of the channel. A sample of +Inf or -Inf is left out of the
    same statistics and is written as the full-scale code +max_amp or -max_amp.

    Parameters
    ----------
    data : array_like
        Multichannel data (channels x samples). A vector in any orientation (1-D, a single row
        or a single column) is one channel. Any amplitude unit.
    method : {'max_scale', 'tanh_sat', 'clip'}
        'max_scale': no saturation. 'tanh_sat': each channel x becomes
        ``gamma * tanh(x / gamma)`` with ``gamma = params['k_sigma_sat']`` times its standard
        deviation (channels whose maximum absolute value is below gamma are not saturated).
        'clip': clipping at ``+/- params['clip_level']`` (data units, after the optional mean
        removal).
    params : dict
        'quant_bits' (integer, 2 to 54), 'k_sigma_sat' ('tanh_sat' only), 'clip_level'
        ('clip' only), 'plot_mode' ('samples', 'errors' or 'noplots'; default 'noplots') and
        'remove_mean' (remove the channel means before quantization; default False). MATLAB
        requires 'plot_mode' and 'remove_mean'.

    Returns
    -------
    data_quant : ndarray
        Quantized data (channels x samples; a vector input gives one row, 1 x samples), of the
        smallest of int8, int16, int32 and int64 holding quant_bits bits, every code within
        [-max_amp, max_amp], except the missing-sample code -2^(quant_bits-1) = -max_amp - 1 at
        the NaN samples. Integer (ADC-like) units.
    bias : ndarray
        Removed channel means (of the finite samples), one per channel (zeros if remove_mean is
        false). Units of data.
    gains : ndarray
        Channel gains, in integer units per data unit: ``data_quant = round(gains * saturated
        data)``, from the largest finite absolute value of the saturated channel;
        ``data ~ bias + data_quant / gains``.
    max_amp : float
        Maximum quantized amplitude, 2^(quant_bits-1) - 1 (WFDB reserves -2^(quant_bits-1)
        for missing samples). Integer units.
    snr, snr_med : ndarray
        Quantization SNR of each channel (dB): power of the (mean-removed) data over the mean
        (``snr``) or the median (``snr_med``, less sensitive to the few saturated samples)
        power of data - reconstructed data, which includes the saturation error; over the finite
        samples.
    num_quant_levs : ndarray
        Number of distinct finite values of each input channel (e.g. to reveal the resolution of
        already digitized data).

    Raises
    ------
    ValueError
        For quant_bits that is not an integer from 2 to 54 (above 54 bits the codes are not
        exact in double precision; 1 bit leaves only the code 0) and undefined methods or plot
        modes.

    Notes
    -----
    The saturation is not inverted: the samples beyond the saturation level stay compressed in
    the reconstruction ``bias + data_quant / gains``. An all-zero (or, with remove_mean,
    constant) channel is quantized to zeros, with an infinite gain (NaN with 'tanh_sat') and
    NaN SNRs. The codes are kept within [-max_amp, max_amp], so a finite sample never maps to
    the reserved missing-sample code -2^(quant_bits-1); only a NaN sample does, and a reader of
    the codes maps that code back to NaN before applying bias and gains. A channel without any
    finite sample has a zero bias, a NaN gain, NaN SNRs and num_quant_levs = 0; its codes are the
    missing-sample code at the NaN samples and +/- max_amp at the infinite ones. The per-channel bias and gains broadcast
    against the channels (rows) explicitly: ``bias[:, None] + data_quant / gains[:, None]``.

    Examples
    --------
    >>> params = {"quant_bits": 8, "k_sigma_sat": 3, "plot_mode": "noplots", "remove_mean": True}
    >>> q, bias, gains, *_ = data_scaling_quantization(np.random.randn(4, 1000), "tanh_sat", params)
    >>> q.dtype, q.shape
    (dtype('int8'), (4, 1000))
    >>> x_hat = bias[:, None] + q / gains[:, None]   # reconstruction
    """
    data = np.asarray(data, dtype=float)
    if data.ndim == 1 or (data.ndim == 2 and 1 in data.shape):
        data = data.reshape(1, -1)  # a vector, in any orientation, is one channel (1 x samples)
    data = np.atleast_2d(data).copy()
    bits = params["quant_bits"]
    # Smallest signed integer type that holds quant_bits bits
    if isinstance(bits, bool) or not np.isscalar(bits) or not np.isfinite(bits) or bits % 1 != 0 \
            or not MIN_BITS <= bits <= MAX_BITS:
        raise ValueError(f"Unsupported number of quantization bits: {bits} (an integer from {MIN_BITS} to "
                         f"{MAX_BITS}: above {MAX_BITS} bits the codes are not exact in double precision; 1 bit "
                         f"leaves only the code 0)")
    bits = int(bits)
    dtype = np.int8 if bits <= 8 else np.int16 if bits <= 16 else np.int32 if bits <= 32 else np.int64
    num_ch = data.shape[0]
    # Number of distinct values of each input channel (its existing quantization levels)
    # Samples that take part in the statistics (finite) and missing samples (NaN)
    fin = np.isfinite(data)
    missing = np.isnan(data)
    num_quant_levs = np.array([len(np.unique(row[f])) for row, f in zip(data, fin)], dtype=float)
    # Remove the channel means
    bias = np.zeros(num_ch)
    if params.get("remove_mean", False):
        for ch in range(num_ch):
            if fin[ch].any():  # a channel without finite samples keeps a zero bias
                bias[ch] = data[ch, fin[ch]].mean()
        data = data - bias[:, None]
    # Limit the amplitudes, so that the gains below spend the integer range on the bulk of the
    # samples rather than on rare large excursions
    data_sat = data.copy()
    if method == "tanh_sat":
        for ch in range(num_ch):
            if not fin[ch].any():
                continue
            gamma = params["k_sigma_sat"] * std(data[ch, fin[ch]])
            # Soft limiter: linear for |x| << gamma, tends to +/- gamma beyond
            if gamma <= np.max(np.abs(data[ch, fin[ch]])):  # channels already below gamma are left as they are
                with np.errstate(divide="ignore", invalid="ignore"):
                    data_sat[ch] = gamma * np.tanh(data[ch] / gamma)
    elif method == "clip":
        data_sat = np.clip(data, -params["clip_level"], params["clip_level"])
    elif method != "max_scale":
        raise ValueError("Undefined data scaling/saturation method.")
    # Quantize: scale each limited channel to the full range [-max_amp, max_amp] and round
    # -2^(bits-1) is left free (WFDB missing-sample code); integer arithmetic, exact in double up to MAX_BITS
    max_amp = float((1 << (bits - 1)) - 1)
    missing_code = -max_amp - 1  # the reserved code -2^(quant_bits-1)
    gains = np.full(num_ch, np.nan)  # no finite sample: undefined scale
    data_quant = np.zeros(data.shape, dtype=dtype)
    data_approx = np.zeros(data.shape)
    snr = np.full(num_ch, np.nan)
    snr_med = np.full(num_ch, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        for ch in range(num_ch):
            f = fin[ch]
            # Gain from the finite samples only, so that a missing or infinite sample does not change
            # the scale
            if f.any():
                gains[ch] = max_amp / np.max(np.abs(data_sat[ch, f]))
            # the codes stay within [-max_amp, max_amp]: a rounding of gains * max|x| above max_amp never
            # reaches the reserved code
            r = gains[ch] * data_sat[ch]
            r[f] = np.clip(mround(r[f]), -max_amp, max_amp)
            r[f & np.isnan(r)] = 0  # all-zero channel: infinite gain times zero
            r[data[ch] == np.inf] = max_amp  # infinite samples: full scale
            r[data[ch] == -np.inf] = -max_amp
            r[missing[ch]] = missing_code  # missing samples: the reserved code
            data_quant[ch] = r.astype(dtype)
            # Quantization SNR against the original (mean-removed) data, over the finite samples: the
            # error includes the saturation/clipping distortion as well as the rounding noise
            data_approx[ch] = data_quant[ch].astype(float) / gains[ch]
            data_approx[ch, missing[ch]] = np.nan  # the missing code is not an amplitude
            if f.any():
                er = data[ch, f] - data_approx[ch, f]
                snr[ch] = 10 * np.log10(np.mean(data[ch, f] ** 2) / np.mean(er ** 2))
                snr_med[ch] = 10 * np.log10(np.mean(data[ch, f] ** 2) / np.median(er ** 2))
    mode = params.get("plot_mode", "noplots")
    if mode in ("samples", "errors"):
        import matplotlib.pyplot as plt

        for ch in range(num_ch):
            plt.figure()
            if mode == "samples":
                for y, lbl in ((data, "data"), (data_sat, "saturated/clipped"), (data_approx, "reconstructed")):
                    plt.plot(y[ch], label=lbl)
            else:
                plt.plot(data[ch] - data_sat[ch], label="data - saturated/clipped")
                plt.plot(data[ch] - data_approx[ch], label="data - quantized")
            plt.title(f"Ch#: {ch + 1}")
            plt.legend()
            plt.xlabel("Samples")
            plt.ylabel("Amplitude")
            plt.grid(True)
    elif mode != "noplots":
        raise ValueError("Undefined plot mode")
    return data_quant, bias, gains, max_amp, snr, snr_med, num_quant_levs
