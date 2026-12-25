function [y, W, A] = periodic_component_analysis(x, peaks1, varargin)
% periodic_component_analysis - Pseudo-periodic component analysis (PiCA):
%   alias of pica (same arguments and outputs; see pica for the help).
%
% Syntax:
%   [y, W, A] = periodic_component_analysis(x, peaks1)
%   [y, W, A] = periodic_component_analysis(x, peaks1, peaks2)
%   [y, W, A] = periodic_component_analysis(x, peaks1, peaks2, mode)
%   [y, W, A] = periodic_component_analysis(x, peaks1, peaks2, mode, legacy)
%
% Inputs:
%   As in pica.
%
% Outputs:
%   As in pica.
%
% References:
%   R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel
%       electrocardiogram decomposition using periodic component analysis. IEEE
%       Transactions on Biomedical Engineering, 55(8):1935-1940, Aug. 2008,
%       doi:10.1109/TBME.2008.919714.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version PiCA
%   2026: Alias of pica (the implementation moved to pica; this name is kept,
%       not deprecated)
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[y, W, A] = pica(x, peaks1, varargin{:});
end
