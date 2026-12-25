function deg = vcg_plane_angle(v, opts)
% vcg_plane_angle - Angle (degrees) of a VCG vector, or of each vector of a loop, projected on a body plane.
%
%   The vector is projected on the plane by keeping its two in-plane
%   components (see below) and the angle of the projection is measured from
%   the first axis toward the second. Typical uses are the frontal,
%   horizontal and sagittal axes of the QRS or T loop (e.g. of its maximal
%   or mean vector) and the angle of every sample of a loop.
%
%   Input frame: rows X (left +), Y (inferior +), Z (posterior +), the frame
%   of Frank's leads standardized by the AHA in 1967 (Malmivuo and Plonsey
%   1995, Appendix A) and of the outputs of vcg_construction (e.g. the Kors
%   and inverse Dower transforms of the 12-lead ECG). The three components
%   are in one unit (e.g. mV, or mV*ms for areas); the angles do not depend
%   on it.
%
%   Two published conventions differ in the sense of the horizontal-plane
%   angle (the azimuth); the option convention selects one. Angles are atan2
%   of the second component over the first, in degrees, in (-180, 180]:
%   - convention = 'posterior' (default): +90 deg is posterior.
%     'frontal'     atan2(Y, X): 0 = left, +90 = inferior, -90 = superior,
%                   180 = right (hexaxial convention: lead I at 0, aVF at
%                   +90; see ecg_frontal_axis).
%     'horizontal'  atan2(Z, X): 0 = left, +90 = posterior, -90 = anterior,
%                   180 = right. This is the azimuth of the AHA (1967) system
%                   as converted by Malmivuo and Plonsey (1995, Table A.1:
%                   their azimuth A = AHA azimuth H + 90 deg, same sense), and
%                   the definition stated by Waks et al. (2026) and Rosas Diaz
%                   et al. (2026).
%     'sagittal'    atan2(Y, Z): 0 = posterior, +90 = inferior, -90 =
%                   superior, 180 = anterior.
%   - convention = 'anterior': +90 deg is anterior (Sur et al. 2013, with Z
%     posterior positive, designate the left end of the X axis and the
%     anterior end of the Z axis as 0 and +90 deg of the azimuth). The Z
%     component enters the angles with its sign reversed; the input frame is
%     unchanged:
%     'frontal'     unchanged (no Z component).
%     'horizontal'  atan2(-Z, X): 0 = left, +90 = anterior, -90 = posterior,
%                   180 = right.
%     'sagittal'    atan2(Y, -Z): 0 = anterior, +90 = inferior, -90 =
%                   superior, 180 = posterior.
%   None of the sources cited defines a sagittal-plane angle: its zero
%   direction (the positive Z end of the convention) and sense (toward
%   inferior) are the choice of this function, consistent with the other two
%   planes.
%
%   With flip_second = true the sign of the second component is reversed
%   after the convention is applied (a plain sign reversal, e.g. a
%   superior-positive frontal angle; not a published convention). The angle
%   is NaN where the projection is zero (no direction) or not finite.
%
% Syntax:
%   deg = vcg_plane_angle(v)
%   deg = vcg_plane_angle(v, Name=Value)
%
% Inputs:
%   v: A vector (3 elements, any orientation) or a 3 x n loop: X (left +),
%     Y (inferior +), Z (posterior +), in one unit.
%   Name-Value options:
%   plane: 'frontal' (default), 'horizontal' or 'sagittal'.
%   flip_second: Reverse the sign of the second component, after the
%     convention (a plain sign reversal). Default false.
%   convention: 'posterior' (default: +90 deg posterior in the horizontal
%     plane) or 'anterior' (+90 deg anterior); see above.
%
% Outputs:
%   deg: Degrees in (-180, 180]: a scalar for a vector, 1 x n for a loop; NaN
%     where the projection is zero or not finite.
%
% Example:
%   % Frontal and horizontal angles (deg) of the maximal QRS vector of a VCG
%   % (3 x n, X Y Z, mV) between the QRS onset and offset samples
%   [~, k] = max(sum(vcg(:, qrs_on : qrs_off).^2, 1));
%   v = vcg(:, qrs_on + k - 1);
%   frontal = vcg_plane_angle(v);
%   horizontal = vcg_plane_angle(v, plane='horizontal');                       % +90 = posterior
%   horizontal_ant = vcg_plane_angle(v, plane='horizontal', convention='anterior'); % +90 = anterior
%
% References:
%   J. Malmivuo and R. Plonsey, Bioelectromagnetism: Principles and
%   Applications of Bioelectric and Biomagnetic Fields, Oxford University
%   Press, 1995, Appendix A (Sec. A.1: Frank's and the AHA (1967) frame, X
%   left, Y down, Z back; Sec. A.5 and Table A.1: conversion of the AHA
%   azimuth), https://www.bem.fi/book/aa/aa.htm.
%   J.W. Waks, M.-F. Poulin, P. Tung, et al., Peak QRS/T ratio and the
%   spatial ventricular gradient differentiate acute vs chronic left bundle
%   branch block after transcatheter aortic valve replacement, Heart Rhythm
%   O2 2026;7(5):928-937, doi:10.1016/j.hroo.2026.01.023 (Methods, ECG/VCG
%   analysis: azimuth 0 deg left, +90 deg posterior, -90 deg anterior).
%   C. Rosas Diaz, H.F. Stabenau, P. Tung, et al., Time-varying spatial
%   ventricular gradient orientation is associated with anthracycline heart
%   failure, JACC: Advances 2026;5(11):103353,
%   doi:10.1016/j.jacadv.2026.103353 (Methods, ECG data and SVG calculation;
%   Figure 2D: transverse plane, positive azimuth posterior).
%   S. Sur, L. Han, L.G. Tereshchenko, Comparison of sum absolute QRST
%   integral, and temporal variability in depolarization and repolarization,
%   measured by dynamic vectorcardiography approach, in healthy men and
%   women, PLoS ONE 2013;8(2):e57175, doi:10.1371/journal.pone.0057175
%   (Methods, SAI QRST and SVG: azimuth +90 deg at the anterior end of Z).
%   Related: ecg_frontal_axis (the frontal axis from leads I and aVF, on the
%   hexaxial reference system).
%
% Revision History:
%   2026: First release (ecg-diagnosis project); MATLAB port of the Python version
%   2026: Option convention ('posterior', the default and previous behaviour, or 'anterior') for the sense of the horizontal-plane angle; references replaced by sources of the frame and of both conventions; a single vector given as 1 x 3 or 3 x 1 is read as a vector (Python as MATLAB)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    v {mustBeNumeric}
    opts.plane {mustBeTextScalar} = 'frontal'
    opts.flip_second (1,1) logical = false
    opts.convention {mustBeTextScalar} = 'posterior'
end
plane = char(opts.plane);
convention = char(opts.convention);
flip_second = opts.flip_second;
[a, b] = vcg_plane_components(v, plane);
% The 'anterior' convention reverses the Z component (the second one in 'horizontal', the first in 'sagittal').
switch convention
    case 'posterior'
    case 'anterior'
        if strcmp(plane, 'horizontal')
            b = -b;
        elseif strcmp(plane, 'sagittal')
            a = -a;
        end
    otherwise
        error('vcg_plane_angle:convention', 'unknown convention ''%s'' (posterior, anterior)', convention);
end
% A plain sign reversal of the second component, after the convention.
if flip_second
    b = -b;
end
deg = atan2(b, a) * (180 / pi);
% atan2 gives [-180, 180]; -180 is mapped to 180 so that the range is (-180, 180], as in ecg_frontal_axis.
deg(deg <= -180) = deg(deg <= -180) + 360;
% A zero or non-finite projection has no direction.
deg(a == 0 & b == 0) = NaN;
deg(~(isfinite(a) & isfinite(b))) = NaN;
end
