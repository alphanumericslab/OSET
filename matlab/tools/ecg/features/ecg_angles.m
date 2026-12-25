function angle = ecg_angles(A, B)
% ecg_angles - Angle (degrees) of a vector given by two orthogonal ECG components.
%
%   Returns the four-quadrant angle atan2(A, B), in degrees, of the vector
%   whose components along two orthogonal directions are A and B. A typical
%   use is the frontal-plane electrical axis of the P wave, the QRS complex or
%   the T wave from the net amplitudes (or areas) of two leads: with A from
%   lead aVF (inferior, +90 deg) and B from lead I (leftward, 0 deg), the
%   angle follows the hexaxial convention (clockwise positive, inferior axes
%   positive). The two components are used as given; no lead gain is
%   corrected here (see ecg_frontal_axis for the augmented-lead gain
%   2/sqrt(3) of aVF). Non-finite inputs give NaN.
%
% Syntax:
%   angle = ecg_angles(A, B)
%
% Inputs:
%   A: Scalar component along the vertical (numerator) direction, e.g. the
%     net QRS amplitude of lead aVF.
%   B: Scalar component along the horizontal (denominator) direction, e.g.
%     the net QRS amplitude of lead I (same unit as A).
%
% Outputs:
%   angle: Angle in degrees, in (-180, 180] (-180 only for A = -0, as atan2);
%     NaN if A or B is not finite.
%
% Example:
%   % QRS axis from the net QRS amplitudes (mV) of leads aVF and I
%   qrs_axis = ecg_angles(0.6, 0.9);   % about 33.7 deg (normal axis)
%
% Revision History:
%   2026: First release (ECG feature extraction), as calculate_ecg_angle
%   2026: Renamed ecg_angles (calculate_ecg_angle kept as a deprecated wrapper)
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % A missing component (NaN or Inf) leaves the direction undefined.
    if isfinite(A) && isfinite(B)
        angle = rad2deg(atan2(A, B));
    else
        angle = NaN;
    end

end
