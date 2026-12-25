function varargout = CartesianSphericalTransform(varargin)
% CartesianSphericalTransform - Deprecated: use cartesian_spherical_transform instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('CartesianSphericalTransform has been deprecated. Use cartesian_spherical_transform instead.');
[varargout{1:nargout}] = cartesian_spherical_transform(varargin{:});
