function [theta_min, theta_max, theta_mean, theta_med, ang] = ColumnSubspaceAngle(A, B)
% ColumnSubspaceAngle - Deprecated: use column_subspace_angle instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ColumnSubspaceAngle has been deprecated. Use column_subspace_angle instead.');
[ang, theta_min, theta_max, theta_mean, theta_med] = column_subspace_angle(A, B);
