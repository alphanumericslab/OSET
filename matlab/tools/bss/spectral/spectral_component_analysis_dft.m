function [y, W, A] = spectral_component_analysis_dft(x, fl, fu, varargin)
% spectral_component_analysis_dft - Spectral component analysis (SCA), Fourier domain:
%   alias of sca_dft (same arguments and outputs; see sca_dft for the help).
%
% Syntax:
%   [y, W, A] = spectral_component_analysis_dft(x, fl, fu, legacy)
%
% Revision History:
%   2026: Alias of sca_dft (the implementation moved to sca_dft; this name is
%       kept, not deprecated)
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[y, W, A] = sca_dft(x, fl, fu, varargin{:});
end
