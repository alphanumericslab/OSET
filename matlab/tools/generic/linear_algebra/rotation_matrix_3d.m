function R = rotation_matrix_3d(theta_x, theta_y, theta_z)
% rotation_matrix_3d - 3D rotation matrix from rotation angles around the x, y and z axes.
%
%   Returns the composite rotation R = Rx*Ry*Rz, with the elementary
%   rotations
%
%       Rx = [1 0 0; 0 cx sx; 0 -sx cx]
%       Ry = [cy 0 -sy; 0 1 0; sy 0 cy]
%       Rz = [cz sz 0; -sz cz 0; 0 0 1]
%
%   (c = cos, s = sin of the corresponding angle). Each elementary matrix is
%   the coordinate (passive) rotation: Rx*v gives the coordinates of a fixed
%   vector v in axes rotated by theta_x around x (counterclockwise seen from
%   +x), which is the same as rotating v by -theta_x. Its transpose is the
%   active rotation of v by +theta_x. R is orthogonal with det(R) = +1. A
%   typical use is rotating the dipole or vectorcardiogram axes of an ECG
%   model relative to the body (torso) axes.
%
% Syntax:
%   R = rotation_matrix_3d(theta_x, theta_y, theta_z)
%
% Inputs:
%   theta_x: Rotation angle around the x axis, i.e. in the y-z plane (radians).
%   theta_y: Rotation angle around the y axis, i.e. in the x-z plane (radians).
%   theta_z: Rotation angle around the z axis, i.e. in the x-y plane (radians).
%
% Outputs:
%   R: 3 x 3 rotation matrix R = Rx*Ry*Rz (applied to a column vector v as
%       R*v, the z rotation acts first).
%
% Revision History:
%   2006: First release.
%   2023: Documented and renamed from deprecated version Rotate3D.
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Elementary coordinate (passive) rotations around the x, y and z axes
Rx = [1, 0, 0; 0, cos(theta_x), sin(theta_x); 0, -sin(theta_x), cos(theta_x)];
Ry = [cos(theta_y), 0, -sin(theta_y); 0, 1, 0; sin(theta_y), 0, cos(theta_y)];
Rz = [cos(theta_z), sin(theta_z), 0; -sin(theta_z), cos(theta_z), 0; 0, 0, 1];

% Composite rotation: z first, then y, then x
R = Rx * Ry * Rz;
