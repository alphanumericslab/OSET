function r = randn(varargin)
% randn - Recording shim used only while generating golden data for random
%   parity cases: draws with the built-in randn and logs the values (see
%   oset_ref.rng_log), so that Python can replay MATLAB's random stream.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

r = builtin('randn', varargin{:});
oset_ref.rng_log('randn', r);
end
