function tf = issues_warning(f)
% issues_warning - True if calling f() issues a warning (OSET warnings have no
%   identifiers, so verifyWarning cannot be used).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

lastwarn('');
s = warning('off', 'backtrace');
f();
warning(s);
tf = ~isempty(lastwarn);
end
