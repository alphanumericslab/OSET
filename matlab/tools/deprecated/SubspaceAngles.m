function [CosTheta, U, V] = SubspaceAngles(A, B)
% SubspaceAngles - Deprecated: use subspace_principal_angles instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SubspaceAngles has been deprecated. Use subspace_principal_angles instead.');
[CosTheta, U, V] = subspace_principal_angles(A, B);
