"""
double_to_binary - Sign, exponent and mantissa of IEEE 754 double or single precision numbers.

Revision History:
    2023: First release
    2026: Python implementation (x is converted to the precision given by dtype, as MATLAB
          does since 2026)

Authors:
    Reza Sameni, 2023-2026

References:
    IEEE Standard for Floating-Point Arithmetic, IEEE Std 754-2019, doi:10.1109/IEEESTD.2019.8766229.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def double_to_binary(x, dtype):
    """Sign, exponent and mantissa of IEEE 754 double or single precision numbers.

    Reads the bit fields of floating-point numbers in the IEEE 754 binary format: 1 sign
    bit, an exponent field (11 bits in double, 8 in single precision) stored with a bias
    (1023 or 127), and a fraction field (52 or 23 bits). The input is first converted to the
    requested precision, its bits are reinterpreted as an unsigned integer of the same width
    and the three fields are cut by shifts and masks. For a normalized number
    ``x = sign * (1 + mantissa) * 2**exponent``. Beyond generic numerical analysis, the
    fields reveal the effective resolution of stored data: the number of trailing zero bits
    of the fraction fields shows how many significant bits the values actually carry (e.g.
    integer ADC counts, or data that went through single precision), which helps analyze the
    digitization of a file from an unknown acquisition and conversion pipeline.

    Parameters
    ----------
    x : array_like
        Number, vector or array to decompose; converted to float32 ('single') or float64
        ('double') first, whatever its type.
    dtype : {'double', 'single'}
        Precision used to interpret ``x``.

    Returns
    -------
    sign : ndarray
        -1 when the sign bit is set, +1 otherwise (so -0.0 gives -1).
    exponent : ndarray
        Unbiased exponent (stored exponent field minus 1023 or 127).
    mantissa : ndarray
        Fraction field (stored bits / 2^52 or 2^23), in [0, 1); the implicit leading 1 of
        normalized numbers is not included.

    Raises
    ------
    ValueError
        For a ``dtype`` other than 'double' or 'single'.

    Notes
    -----
    The outputs are 1-D float arrays with one entry per element of ``x`` (flattened in C
    order; MATLAB returns column vectors in column order). Special values follow IEEE 754:
    zero and subnormal numbers have the exponent -1023 (double) or -127 (single), and then
    ``x = sign * mantissa * 2**(exponent + 1)``; Inf and NaN have the exponent 1024 or 128
    (mantissa 0 for Inf, nonzero for NaN).

    Examples
    --------
    >>> s, e, m = double_to_binary(-3.14159, "double")   # -3.14159 = -(1 + m) * 2**1
    >>> float(s[0]), float(e[0]), round(float(m[0]), 4)
    (-1.0, 1.0, 0.5708)
    >>> s, e, m = double_to_binary(2.71828, "single")
    >>> float(s[0]), float(e[0]), round(float(m[0]), 5)
    (1.0, 1.0, 0.35914)

    Data that went through single precision use only the first 23 of the 52 fraction bits:

    >>> x = np.random.randn(1000).astype(np.float32).astype(float)
    >>> _, _, m = double_to_binary(x, "double")
    >>> float(np.max(np.mod(m * 2**52, 2**29)))
    0.0
    """
    # Bits of x in the requested precision, as unsigned integers (uint64 for both precisions)
    if dtype == "single":
        bits = np.asarray(x, dtype=np.float32).ravel().view(np.uint32).astype(np.uint64)
        nexp, nman, bias = 8, 23, 127
    elif dtype == "double":
        bits = np.asarray(x, dtype=np.float64).ravel().view(np.uint64)
        nexp, nman, bias = 11, 52, 1023
    else:
        raise ValueError("Only 'double' and 'single' data-types are supported")
    # Fields: sign bit, then nexp exponent bits, then nman fraction bits
    nbits = 1 + nexp + nman
    sign_bit = (bits >> np.uint64(nbits - 1)) & np.uint64(1)
    exponent = ((bits >> np.uint64(nman)) & np.uint64((1 << nexp) - 1)).astype(float) - bias
    mantissa = (bits & np.uint64((1 << nman) - 1)).astype(float) / 2.0**nman
    sign = np.where(sign_bit == 1, -1.0, 1.0)
    return sign, exponent, mantissa
