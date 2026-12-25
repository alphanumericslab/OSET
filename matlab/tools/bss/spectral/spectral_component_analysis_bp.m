function [y, W, A] = spectral_component_analysis_bp(x, fl, fu, varargin)
% spectral_component_analysis_bp - Spectral component analysis (SCA), time-domain bandpass filtering:
%   alias of sca_bp (same arguments and outputs; see sca_bp for the help).
%
% Syntax:
%   [y, W, A] = spectral_component_analysis_bp(x, fl, fu, method, legacy)
%
% Requirements:
%   Signal Processing Toolbox, optional (via sca_bp): only for method 'DESIGN_FILTER'
%
% Revision History:
%   2026: Alias of sca_bp (the implementation moved to sca_bp; this name is
%       kept, not deprecated)
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[y, W, A] = sca_bp(x, fl, fu, varargin{:});
end
