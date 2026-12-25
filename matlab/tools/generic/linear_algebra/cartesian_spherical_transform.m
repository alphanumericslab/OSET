function y = cartesian_spherical_transform(x, mode)
% cartesian_spherical_transform - Transform between Cartesian and n-dimensional spherical coordinates.
%
%   Converts a set of points (one per row) between Cartesian coordinates
%   [x_1, ..., x_n] and hyperspherical coordinates [r, phi_1, ..., phi_{n-1}]
%   of the n-sphere:
%
%       x_1 = r cos(phi_1)
%       x_2 = r sin(phi_1) cos(phi_2)
%       ...
%       x_{n-1} = r sin(phi_1) ... sin(phi_{n-2}) cos(phi_{n-1})
%       x_n     = r sin(phi_1) ... sin(phi_{n-2}) sin(phi_{n-1})
%
%   The forward transform uses r = ||x|| and
%   phi_k = acos(x_k / ||[x_k, ..., x_n]||), k = 1, ..., n-1, which gives
%   phi_k in [0, pi]; the last angle is then given the sign of x_n so that
%   phi_{n-1} spans (-pi, pi] (an azimuth). For 3-vectors, the 'CARTtoSPHR-ISO'
%   mode returns the usual physics (ISO 80000-2) convention instead, with the
%   polar angle measured from the z axis, e.g. for the direction of a cardiac
%   dipole or a vectorcardiogram loop.
%
% Syntax:
%   y = cartesian_spherical_transform(x, mode)
%
% Inputs:
%   x: m x n matrix of row-wise coordinates, one point per row (a row or
%       column vector is a single point):
%       mode 'CARTtoSPHR' or 'CARTtoSPHR-ISO': each row is [x_1, x_2, ..., x_n]
%       mode 'SPHRtoCART': each row is [r, phi_1, ..., phi_{n-1}] (radians)
%   mode:
%       'CARTtoSPHR': Cartesian to spherical coordinates (n-sphere convention
%           above): phi_1, ..., phi_{n-2} in [0, pi] and phi_{n-1} in (-pi, pi]
%       'SPHRtoCART': spherical to Cartesian coordinates (inverse of 'CARTtoSPHR')
%       'CARTtoSPHR-ISO': Cartesian to spherical coordinates with the ISO
%           (physics) convention for 3-vectors [x, y, z]: [r, theta, phi], with
%           theta = acos(z/r) in [0, pi] the polar angle from the z axis and
%           phi = atan2(y, x) in (-pi, pi] the azimuth
%
% Outputs:
%   y: Coordinates in the target system, same size and orientation as x
%       (angles in radians).
%
% Notes:
%   - Undefined angles are NaN: in 'CARTtoSPHR', phi_k when x_k, ..., x_n are
%     all zero (e.g. all angles of the origin); in 'CARTtoSPHR-ISO', phi on
%     the z axis (x = y = 0) and theta at the origin.
%   - For n = 3 the n-sphere convention measures phi_1 from the x_1 axis and
%     phi_2 in the (x_2, x_3) plane; it differs from the ISO convention.
%
% Example:
%   % Spherical coordinates of a 3-lead (x, y, z) vectorcardiogram sample
%   v = [0.8, -0.3, 0.5];
%   s = cartesian_spherical_transform(v, 'CARTtoSPHR-ISO'); % [r, theta, phi]
%   v2 = cartesian_spherical_transform(cartesian_spherical_transform(v, 'CARTtoSPHR'), 'SPHRtoCART'); % = v
%
% References:
%   L. E. Blumenson, "A derivation of n-dimensional spherical coordinates,"
%   The American Mathematical Monthly, vol. 67, no. 1, pp. 63-66, 1960, doi:10.2307/2308932.
%
% Revision History:
%   2021: First release.
%   2026: Renamed from CartesianSphericalTransform (snake_case;
%       CartesianSphericalTransform remains as a deprecated wrapper); unused
%       arccotangent variant removed; a column vector input now gives a column
%       vector output (it was always a row).
%
% Authors:
%   Reza Sameni, 2021
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector is a single point: work on a row and restore the orientation at the end
was_column = iscolumn(x);
if was_column
    x = x';
end

switch mode
    case 'SPHRtoCART'
        % Each coordinate is r times the product of the sines of the previous
        % angles and the cosine of its own; the last one ends with a sine
        y = zeros(size(x));
        r = x(:, 1);
        phi = x(:, 2 : end);
        factor = r;
        for k = 1 : size(phi, 2)
            y(:, k) = factor .* cos(phi(:, k));
            factor = factor .* sin(phi(:, k));
        end
        y(:, end) = factor;
    case 'CARTtoSPHR'
        y = zeros(size(x));
        y(:, 1) = sqrt(sum(x .^ 2, 2));
        % phi_k = acos(x_k / norm of the trailing coordinates x_k..x_n), in [0, pi]
        for k = 1 : size(x, 2) - 1
            y(:, k + 1) = acos(x(:, k) ./ sqrt(sum(x(:, k : end) .^ 2, 2)));
        end
        % The last angle is an azimuth: negative when x_n < 0, i.e. (-pi, pi]
        sgn = x(:, end) < 0;
        y(sgn, end) = -y(sgn, end);
    case 'CARTtoSPHR-ISO'
        if size(x, 2) ~= 3
            error('CARTtoSPHR-ISO mode is only available for 3-vectors')
        end
        y = zeros(size(x));
        y(:, 1) = sqrt(sum(x .^ 2, 2));
        y(:, 2) = acos(x(:, 3) ./ y(:, 1)); % theta: polar angle from the z axis
        % phi: azimuth in the x-y plane, +/-pi/2 on the y axis, undefined (NaN) on the z axis
        for m = 1 : size(x, 1)
            if x(m, 1) ~= 0
                y(m, 3) = atan2(x(m, 2), x(m, 1));
            elseif x(m, 2) > 0
                y(m, 3) = pi/2;
            elseif x(m, 2) < 0
                y(m, 3) = -pi/2;
            else
                y(m, 3) = nan;
            end
        end
    otherwise
        error('Undefined transformation mode.');
end

if was_column
    y = y';
end
end
