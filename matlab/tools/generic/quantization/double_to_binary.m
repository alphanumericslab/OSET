function [sign, exponent, mantissa] = double_to_binary(x, dtype)
% double_to_binary - Sign, exponent and mantissa of IEEE 754 double or single precision numbers.
%
%   Reads the bit fields of floating-point numbers in the IEEE 754 binary
%   format: 1 sign bit, an exponent field (11 bits in double, 8 in single
%   precision) stored with a bias (1023 or 127), and a fraction field (52 or
%   23 bits). The input is first converted to the requested precision, its
%   bits are reinterpreted as a signed integer of the same width (typecast)
%   and the three fields are cut from the binary string. For a normalized
%   number
%       x = sign * (1 + mantissa) * 2^exponent.
%   Beyond generic numerical analysis, the fields reveal the effective
%   resolution of stored data: the number of trailing zero bits of the
%   fraction fields shows how many significant bits the values actually
%   carry (e.g. integer ADC counts, or data that went through single
%   precision), which helps analyze the digitization of a file from an
%   unknown acquisition and conversion pipeline.
%
% Syntax:
%   [sign, exponent, mantissa] = double_to_binary(x, dtype)
%
% Inputs:
%   x: Number, vector or array to decompose. It is converted to the
%       precision given by dtype first (single(x) or double(x)), whatever its
%       class.
%   dtype: 'double' or 'single'.
%
% Outputs:
%   sign: Sign of each number (-1 when the sign bit is set, +1 otherwise; so
%       -0 gives -1).
%   exponent: Unbiased exponent (stored exponent field minus 1023 or 127).
%   mantissa: Fraction field (the stored mantissa bits divided by 2^52 or
%       2^23), in [0, 1). The implicit leading 1 of normalized numbers is not
%       included.
%   The outputs are column vectors with one entry per element of x (taken
%   column-wise).
%
% Notes:
%   - Special values follow IEEE 754: zero and subnormal numbers have the
%     exponent -1023 (double) or -127 (single), and then
%     x = sign * mantissa * 2^(exponent + 1); Inf and NaN have the exponent
%     1024 or 128 (mantissa 0 for Inf, nonzero for NaN).
%   - Any dtype other than 'double' or 'single' raises an error.
%
% Example:
%   % Example 1: double precision
%   [s, e, m] = double_to_binary(-3.14159, 'double');
%   % s = -1, e = 1, m = 0.5708: -3.14159 = -(1 + 0.5708) * 2^1
%
%   % Example 2: single precision (the double input is converted to single)
%   [s, e, m] = double_to_binary(2.71828, 'single');
%   % s = 1, e = 1, m = 0.35914
%
%   % Example 3: data stored in double that went through single precision
%   x = double(single(randn(1000, 1)));
%   [~, ~, m] = double_to_binary(x, 'double');
%   max(mod(m * 2^52, 2^29))  % 0: only the first 23 of the 52 fraction bits are used
%
% References:
%   IEEE Standard for Floating-Point Arithmetic, IEEE Std 754-2019, doi:10.1109/IEEESTD.2019.8766229.
%
% Revision History:
%   2023: First release
%   2026: Fixed the sign of vector inputs (it was read as one number); x is
%       converted to the class given by dtype before its bits are read (a
%       double x with 'single' was read as two int32 words per number; a
%       single x with 'double' errored); help: the mantissa output is the
%       fraction in [0, 1), not [1, 2)
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

switch dtype
    case 'single' % IEEE Standard 754 single precision number
        % Bits of single(x) as a 32-character binary string per number
        binary_rep = dec2bin(typecast(single(x(:)), 'int32'), 32);

        % Fields: 1 sign bit, 8 exponent bits, 23 fraction bits
        sign_bit = binary_rep(:, 1);
        exponent_bits = binary_rep(:, 2:9);
        mantissa_bits = binary_rep(:, 10:end);

        bias = 127;            % exponent bias
        demonimator = 2^23;    % fraction scale

    case 'double' % IEEE Standard 754 double precision number
        % Bits of double(x) as a 64-character binary string per number
        binary_rep = dec2bin(typecast(double(x(:)), 'int64'), 64);

        % Fields: 1 sign bit, 11 exponent bits, 52 fraction bits
        sign_bit = binary_rep(:,1);
        exponent_bits = binary_rep(:, 2:12);
        mantissa_bits = binary_rep(:, 13:end);

        bias = 1023;           % exponent bias
        demonimator = 2^52;    % fraction scale

    otherwise
        error("Only 'double' and 'single' data-types are supported");

end

% Decode the fields, one row per number
sign = (-1).^(sign_bit - '0'); % elementwise: '0' -> +1, '1' -> -1
exponent = bin2dec(exponent_bits) - bias;
mantissa = bin2dec(mantissa_bits)/demonimator;
