function [y, W, A] = spectral_component_analysis_ma(x, f0, bw, order, varargin)
% spectral_component_analysis_ma - Spectral component analysis (SCA), multi-stage moving average filtering:
%   alias of sca_ma (same arguments and outputs; see sca_ma for the help).
%
% Syntax:
%   [y, W, A] = spectral_component_analysis_ma(x, f0, bw, order, legacy)
%
% Revision History:
%   2026: Alias of sca_ma (the implementation moved to sca_ma; this name is
%       kept, not deprecated)
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[y, W, A] = sca_ma(x, f0, bw, order, varargin{:});
end
