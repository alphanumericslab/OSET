function deg = ecg_frontal_axis(lead_i, lead_avf, opts)
% ecg_frontal_axis - Frontal-plane electrical axis (degrees) from the projections of the heart vector on two frontal leads.
%
%   In the Einthoven (equilateral triangle) model a limb lead records the
%   projection of the frontal heart vector v of angle theta on its direction,
%   e.g. I = |v| cos(theta), while an augmented lead records sqrt(3)/2 of
%   that projection, e.g. aVF = (II + III)/2 = (sqrt(3)/2) |v| sin(theta).
%   With the default leads I and aVF, (2/sqrt(3)) aVF and I are therefore the
%   two orthogonal components of v and the axis is
%     theta = atan2((2/sqrt(3)) aVF, I),
%   in (-180, 180] as in ecg_angles and vcg_plane_angle. With
%   augmented_gain = 1 the classical approximation atan2(aVF, I) of ecg_angles
%   is returned.
%
%   Any two non-collinear frontal leads may be given. Their directions follow
%   the hexaxial reference system (clockwise positive: I 0, II 60, aVF 90,
%   III 120, aVR -150, aVL -30 degrees); the projections on aVR, aVL and aVF
%   are multiplied by augmented_gain, and the 2 x 2 linear system
%   p = x cos(theta_lead) + y sin(theta_lead) of the two projections is solved
%   for the components (x, y) of the vector. Typical inputs are the net
%   deflections (or areas) of the QRS complex, the P wave or the T wave of an
%   average beat, all in one unit. low and include_low choose another
%   360-degree output range, and both projections within zero_tol of zero give
%   an indeterminate axis (NaN).
%
% Syntax:
%   deg = ecg_frontal_axis(lead_i, lead_avf)
%   deg = ecg_frontal_axis(..., augmented_gain=..., lead_a=..., lead_b=..., low=..., ...
%                          include_low=..., zero_tol=...)
%
% Inputs:
%   lead_i, lead_avf: The scalar projections (amplitudes, net deflections or areas) on
%     lead_a and lead_b (default I and aVF), in one unit.
%   Name-Value options:
%   augmented_gain: Factor applied to the projections on aVR, aVL and aVF (unitless).
%     Default 2/sqrt(3).
%   lead_a, lead_b: Two different, non-collinear frontal leads ('I', 'II', 'III', 'aVR',
%     'aVL', 'aVF'). Default 'I' and 'aVF'.
%   low: Lower end (deg) of the 360-degree output range. Default -180.
%   include_low: False (default): (low, low + 360]; true: [low, low + 360).
%   zero_tol: Both projections within this of zero (unit of lead_i and lead_avf): no
%     vector, NaN. Default 0.
%
% Outputs:
%   deg: Axis in degrees, in the output range (default -180 < deg <= 180); NaN when both
%     inputs are within zero_tol of 0 or either is not finite.
%   Errors: ecg_frontal_axis:lead for a lead that is not a frontal lead,
%   ecg_frontal_axis:collinear for two leads on one line.
%
% Example:
%   % QRS axis from the net QRS deflections (uV) of leads I and aVF
%   qrs_axis = ecg_frontal_axis(600, 400);                       % about 37.6 deg
%   % The same vector from leads II and aVL
%   qrs_axis = ecg_frontal_axis(ii_net, avl_net, lead_a='II', lead_b='aVL');
%
% References:
%   P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the
%   standardization and interpretation of the electrocardiogram, part I: the
%   electrocardiogram and its technology. A scientific statement from the
%   AHA, ACCF and HRS, Circulation 2007;115(10):1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (hexaxial reference system).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Output range (-180, 180], as ecg_angles and vcg_plane_angle; any two
%     frontal leads, other output ranges and a zero tolerance
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    lead_i (1,1) {mustBeNumeric}
    lead_avf (1,1) {mustBeNumeric}
    opts.augmented_gain (1,1) double = 2 / sqrt(3)
    opts.lead_a (1,:) char = 'I'
    opts.lead_b (1,:) char = 'aVF'
    opts.low (1,1) double = -180
    opts.include_low (1,1) logical = false
    opts.zero_tol (1,1) double = 0
end
% Hexaxial lead directions; the augmented leads record sqrt(3)/2 of the projection on their direction.
lead_names = {'I', 'II', 'aVF', 'III', 'aVR', 'aVL'};
lead_angles = [0, 60, 90, 120, -150, -30]; % deg, hexaxial
augmented = {'aVR', 'aVL', 'aVF'}; % leads whose projection is multiplied by augmented_gain
lead_a = opts.lead_a;
lead_b = opts.lead_b;
for lead = {lead_a, lead_b}
    if ~any(strcmp(lead{1}, lead_names))
        error('ecg_frontal_axis:lead', '''%s'' is not a frontal lead (%s)', lead{1}, strjoin(lead_names, ', '));
    end
end
augmented_gain = opts.augmented_gain;
a = double(lead_i);
b = double(lead_avf);
% A zero or undefined vector has no direction.
if ~(isfinite(a) && isfinite(b)) || (abs(a) <= opts.zero_tol && abs(b) <= opts.zero_tol)
    deg = NaN;
    return
end
if strcmp(lead_a, 'I') && strcmp(lead_b, 'aVF')
    % aVF scaled to the full inferior component; lead I is the left component.
    deg = atan2(augmented_gain * b, a) * (180 / pi);
    if deg <= -180
        deg = 180; % -180 is mapped to 180, the range (-180, 180]
    end
else
    % Two other leads: scale the augmented leads to full projections (an augmented lead records sqrt(3)/2 of
    % the component along its direction), then solve the 2 x 2 system of the two projections
    % p = x cos(theta) + y sin(theta) for the vector (x, y), theta the lead direction.
    pa = a * gain_of(lead_a, augmented, augmented_gain);
    pb = b * gain_of(lead_b, augmented, augmented_gain);
    ta = lead_angles(strcmp(lead_a, lead_names)) * (pi / 180);
    tb = lead_angles(strcmp(lead_b, lead_names)) * (pi / 180);
    det = cos(ta) * sin(tb) - sin(ta) * cos(tb); % sin(tb - ta): 0 for leads on one line
    % |det| below 1e-9: the two lead directions lie on one line. On the 30 deg grid of the frontal leads det =
    % sin(tb - ta) is either at least 0.5 or a rounding zero (about 1e-16); any value between separates them
    if abs(det) < 1e-9
        error('ecg_frontal_axis:collinear', ...
            'leads %s and %s lie on one line; an axis needs two different directions', lead_a, lead_b);
    end
    x = (pa * sin(tb) - pb * sin(ta)) / det;
    y = (pb * cos(ta) - pa * cos(tb)) / det;
    deg = axis_normalize_angle(atan2(y, x) * (180 / pi)); % into (-180, 180], as the I/aVF branch
end
% Another output range only when asked; the default range is already (-180, 180].
if opts.low == -180 && ~opts.include_low
    return
end
deg = axis_normalize_angle(deg, opts.low, opts.include_low);
end

function g = gain_of(lead, augmented, augmented_gain)
% gain_of - Factor that turns a lead's recorded projection into the full projection of the heart vector on its
% direction: augmented_gain for the augmented leads (aVR, aVL, aVF), 1 for the limb leads (I, II, III).
if any(strcmp(lead, augmented))
    g = augmented_gain;
else
    g = 1;
end
end
