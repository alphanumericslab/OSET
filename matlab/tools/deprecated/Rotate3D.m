function R = Rotate3D(theta_x, theta_y, theta_z)
% Rotate3D - Deprecated: use rotation_matrix_3d instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('Rotate3D has been deprecated. Use rotation_matrix_3d instead.');
R = rotation_matrix_3d(theta_x, theta_y, theta_z);
