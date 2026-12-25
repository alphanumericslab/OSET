function [y, W, A, B, C, lambda] = nonstationary_component_analysis(x, I, J, varargin)
% nonstationary_component_analysis - Nonstationary component analysis (NSCA): alias of nsca (same arguments and outputs).
%
%   Extracts the components whose energy is largest in the time window I
%   relative to the reference window J, by generalized eigenvalue
%   decomposition of the second-order statistics of the two windows. See
%   nsca for the method, the modes, the notes and the references; this name
%   is kept because it is used in published code.
%
% Syntax:
%   [y, W, A, B, C, lambda] = nonstationary_component_analysis(x, I, J)
%   [y, W, A, B, C, lambda] = nonstationary_component_analysis(x, I, J, mode)
%   [y, W, A, B, C, lambda] = nonstationary_component_analysis(x, I, J, mode, legacy)
%
% Inputs:
%   x, I, J, mode, legacy: as in nsca.
%
% Outputs:
%   y, W, A, B, C, lambda: as in nsca.
%
% Revision History:
%   2026: Alias of nsca (the implementation moved to nsca; this name is kept,
%       not deprecated).
%
% Authors:
%   Reza Sameni, 2014-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[y, W, A, B, C, lambda] = nsca(x, I, J, varargin{:});
end
