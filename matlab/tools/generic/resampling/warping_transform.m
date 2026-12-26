function M = warping_transform(in_vector_boundaries, out_vector_boundaries, order)
% warping_transform - Matrix that time-warps a vector to another length through matching knot points.
%
%   Builds a linear operator M (output length x input length) such that
%   y = M * x is a piecewise-uniform time warping of x: the input is
%   resampled between successive knot points so that each input knot
%   in_vector_boundaries(k) lands on the output knot out_vector_boundaries(k),
%   and the first and last samples map onto each other. Between two knots
%   the output samples are read at equally spaced fractional input times t,
%   and each row of M holds the fractional-delay interpolation weights of the
%   input samples around t: the weights of the polynomial of degree order
%   through order+1 neighboring samples, evaluated at t (Lagrange
%   interpolation). A typical use is ECG phase warping: beats of different
%   lengths, with knots at fiducial points (onset, R peak, end), are mapped
%   onto a common fixed-length "phase domain" where they can be averaged or
%   compared sample by sample (see the reference); the same matrix applies to
%   every lead.
%
% Syntax:
%   M = warping_transform(in_vector_boundaries, out_vector_boundaries, order)
%
% Inputs:
%   in_vector_boundaries: Input length (scalar), or monotonically increasing
%       vector of 1-based input knot indexes; the last knot is the input
%       length (the number of columns of M).
%   out_vector_boundaries: Output length (scalar), or monotonically
%       increasing vector of 1-based output knot indexes, with as many
%       entries as in_vector_boundaries; the last knot is the output length
%       (the number of rows of M). A first knot other than 1 (in either
%       vector) is preceded by the knot pair (1, 1).
%   order: Interpolation order (integer >= 1; 1 is linear interpolation).
%       Near the borders, where the order+1 neighboring samples would fall
%       outside the input, linear interpolation is used. For order <= 3,
%       order can also be given as the characters '1', '2' or '3' (kept for
%       testing and compatibility): '1' equals 1, but '2' and '3' use the
%       polynomial at the borders too (the taps that fall outside the input
%       are dropped), so near the borders they differ from the integer orders
%       2 and 3 and their rows do not sum to 1.
%
% Outputs:
%   M: Warping matrix (output length x input length); y = M * x warps the
%      column vector (or the columns of the matrix) x.
%
% Notes:
%   1)  The first, last and intermediate knot points listed in
%       in_vector_boundaries and out_vector_boundaries are matched exactly:
%       the knot rows of M select the corresponding input samples.
%   2)  With an integer order the rows of M sum to 1 (up to the round-off
%       of note 3), so constants are preserved; use the integer orders
%       for consistency.
%   3)  The weights are computed from the polynomial through the sample
%       indexes relative to the first of the order+1 columns (local
%       coordinates, a well-conditioned Vandermonde system): the row sums
%       deviate from 1 by about 1e-15 (order 2), 7e-15 (order 4), 1e-13
%       (order 6) and 2e-12 (order 8), independently of the input length.
%       The last row can deviate more (5e-10 at 5000 samples), from the
%       round-off accumulated by the input time t over the segment.
%   4)  Mismatched knot counts and non-increasing knots raise an error. A
%       length of 1 on one side only is such a case (the knots (1, 1) and
%       the last samples cannot both be matched); lengths 1 and 1 give the
%       1 x 1 identity.
%
% Example:
%   % Example 1: quadratic interpolation from 50 to 57 samples
%   M = warping_transform(50, 57, 2);
%
%   % Example 2: piecewise-linear warping through intermediate knots
%   in_knots = [1, 5, 10, 15];
%   out_knots = [1, 7, 14, 20];
%   M = warping_transform(in_knots, out_knots, 1);   % 20 x 15
%   input_vector = cumsum(rand(15, 1));
%   warped_vector = M * input_vector;
%   % warped_vector(out_knots) equals input_vector(in_knots) up to round-off
%
% Method:
%   For each segment between knots k and k+1 the input time t advances by
%   (in_len - 1) / (out_len - 1) per output sample, from in(k) to in(k+1).
%   For each output row:
%      1- Find the order+1 input samples (columns) around t:
%         ceil(t - (order+1)/2) to ceil(t - (order+1)/2) + order.
%      2- Solve the Vandermonde system of the polynomial through these
%         columns (pinv), in coordinates relative to the first column, and
%         evaluate it at t, which gives the weight of each column.
%      3- Store the weights in the row; at the borders fall back to linear
%         interpolation between floor(t) and floor(t) + 1.
%
% References:
%   Sameni, R., Jutten, C., & Shamsollahi, M. B. (2008). Multichannel
%   electrocardiogram decomposition using periodic component analysis. IEEE
%   Transactions on Biomedical Engineering, 55(8), 1935-1940, doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2023: First release
%   2026: The interpolation weights of the integer orders are computed in
%       local coordinates (column indexes and t relative to the first
%       column): the absolute indexes made the Vandermonde system
%       ill-conditioned, with row sums off 1 by up to 1e-5 (order 8); now
%       2e-12. Results change at round-off only.
%   2026 (v5.1.0): One input sample mapped onto one output sample (lengths 1
%       and 1) returns the 1 x 1 identity (it returned the 1 x 1 zero
%       matrix, which maps any signal to zero).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check if the number of input and output knot points match
if length(in_vector_boundaries) ~= length(out_vector_boundaries)
    error('input and output vectors should have the same number of knots');
end

% Anchor the first samples: knots that do not start at 1 (including the scalar length form) are
% preceded by the pair (1, 1)
if in_vector_boundaries(1) ~= 1 || out_vector_boundaries(1) ~= 1
    in_vector_boundaries = [1, in_vector_boundaries];
    out_vector_boundaries = [1, out_vector_boundaries];
end

% Check for monotonicity of knot sequences
if ~isempty(find(diff(in_vector_boundaries) <= 0, 1))
    error('input knot sequence should be monotonically increasing')
end

if ~isempty(find(diff(out_vector_boundaries) <= 0, 1))
    error('output knot sequence should be monotonically increasing')
end

% Initialize the warping matrix
M = zeros(out_vector_boundaries(end), in_vector_boundaries(end));
% One sample onto one sample (no segment between knots): the identity
if isscalar(in_vector_boundaries)
    M(1, 1) = 1;
end

% Segment by segment between successive knots, the output rows read the input at equally
% spaced fractional times t from in(k) to in(k+1)
for k = 1 : length(in_vector_boundaries) - 1
    in_len = in_vector_boundaries(k+1) - in_vector_boundaries(k) + 1;
    out_len = out_vector_boundaries(k+1) - out_vector_boundaries(k) + 1;
    fractional_update = (in_len -1) / (out_len - 1); % input time step per output sample
    % Character orders (testing and compatibility): the polynomial is used at the borders too,
    % dropping the taps outside the input (differs from the integer orders there, see the help)
    if ischar(order)
        switch order
            case '1' % linear interpolation
                t = in_vector_boundaries(k);
                for row = out_vector_boundaries(k) : out_vector_boundaries(k+1)
                    col1 = floor(t);
                    col2 = col1 + 1;
                    if col1 <= in_vector_boundaries(end)
                        M(row, col1) = col2 - t ;
                    end

                    if col2 <= in_vector_boundaries(end)
                        M(row, col2) = t - col1;
                    end
                    t = t + fractional_update;
                end
            case '2' % quadratic interpolation
                t = in_vector_boundaries(k);
                for row = out_vector_boundaries(k) : out_vector_boundaries(k+1)
                    col1 = ceil(t - 1.5 + eps); % 3 nearest samples
                    col2 = col1 + 1;
                    col3 = col1 + 2;
                    A = [col1.^2, col1, 1; col2.^2, col2, 1; col3.^2, col3, 1];
                    coefs = [t.^2, t, 1] * pinv(A); % Lagrange weights of the 3 samples at t
                    if col1 >= 1 && col1 <= in_vector_boundaries(end)
                        M(row, col1) = coefs(1);
                    end
                    if col2 >= 1 && col2 <= in_vector_boundaries(end)
                        M(row, col2) = coefs(2);
                    end
                    if col3 >= 1 && col3 <= in_vector_boundaries(end)
                        M(row, col3) = coefs(3);
                    end
                    t = t + fractional_update;
                end
            case '3' % 3rd order interpolation
                t = in_vector_boundaries(k);
                for row = out_vector_boundaries(k) : out_vector_boundaries(k+1)
                    col1 = ceil(t - 2.0 + eps); % 4 samples around t (2 on each side)
                    col2 = col1 + 1;
                    col3 = col1 + 2;
                    col4 = col1 + 3;
                    A = [col1.^3, col1.^2, col1, 1; col2.^3, col2.^2, col2, 1; col3.^3, col3.^2, col3, 1; col4.^3, col4.^2, col4, 1];
                    coefs = [t.^3, t.^2, t, 1] * pinv(A); % Lagrange weights of the 4 samples at t
                    if col1 >= 1 && col1 <= in_vector_boundaries(end)
                        M(row, col1) = coefs(1);
                    end
                    if col2 >= 1 && col2 <= in_vector_boundaries(end)
                        M(row, col2) = coefs(2);
                    end
                    if col3 >= 1 && col3 <= in_vector_boundaries(end)
                        M(row, col3) = coefs(3);
                    end
                    if col4 >= 1 && col4 <= in_vector_boundaries(end)
                        M(row, col4) = coefs(4);
                    end
                    t = t + fractional_update;
                end
            otherwise
                error('Only orders 1, 2 and 3 are supported when order is a string. Consider using the integer-valued mode for higher orders.');
        end
    else
        % Integer order: polynomial of degree order through the order+1 samples centered on t
        t = in_vector_boundaries(k);
        for row = out_vector_boundaries(k) : out_vector_boundaries(k+1)
            col_first = ceil(t - (order + 1)/2.0 + eps); % + eps: tie-break, effective below 2 only
            col_last = col_first + order;
            if col_first >= 1 && col_last <= in_vector_boundaries(end) % use order only if columns are within range
                % Vandermonde system A of the columns; tt * pinv(A) are the weights that
                % evaluate the interpolating polynomial at t. Local coordinates (relative to
                % col_first) keep the system well conditioned
                A = zeros(order + 1);
                tt = zeros(1, order + 1);
                cols = col_first : col_last;

                for ii = 1 : order + 1
                    for jj = 1 : order + 1
                        A(ii, jj) = (cols(ii) - col_first)^(order + 1 - jj);
                    end
                    tt(ii) = (t - col_first).^(order + 1 - ii);
                end
                coefs = tt * pinv(A);

                for cc = 1 : length(cols)
                    if cols(cc) >= 1 && cols(cc) <= in_vector_boundaries(end)
                        M(row, cols(cc)) = coefs(cc);
                    end

                end
            else % Use linear interpolation for boundaries
                col_first = floor(t);
                col_last = col_first + 1;
                if col_first <= in_vector_boundaries(end)
                    M(row, col_first) = col_last - t ;
                end

                if col_last <= in_vector_boundaries(end)
                    M(row, col_last) = t - col_first;
                end

            end
            t = t + fractional_update;
        end
    end
end
