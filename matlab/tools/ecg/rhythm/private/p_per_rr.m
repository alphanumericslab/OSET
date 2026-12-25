function pairs = p_per_rr(p, r)
% p_per_rr - [beat, number of P times after the previous R and up to this one] for every beat after the first.
%
%   Private helper of p_qrs_pairing and rhythm_regularity
%   (_rhythm_common.p_per_rr of the Python version). Counting the atrial
%   events in each RR interval gives the P:QRS ratio of every beat: 1 in
%   sinus rhythm, 2 or more when P waves are not conducted (e.g. 2:1 AV
%   block), 0 when a beat has no preceding P wave (junctional or
%   ventricular beats). The window of beat i is the half-open interval
%   (r(i-1), r(i)], so a P time equal to an R time counts for the beat at
%   that R and no event is counted twice. The first beat has no preceding R
%   and gets no count.
%
% Syntax:
%   pairs = p_per_rr(p, r)
%
% Inputs:
%   p: 1 x np P (atrial event) times (samples), any order.
%   r: 1 x nr R (QRS) times (samples, same axis as p), increasing.
%
% Outputs:
%   pairs: (nr - 1) x 2 matrix of [1-based beat index (2 .. nr), count];
%       0 x 2 with fewer than two R times.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

pairs = zeros(0, 2);
% Half-open window (r(i-1), r(i)]: a P time equal to an R time counts for the beat at that R.
for i = 2 : numel(r)
    pairs(end + 1, :) = [i, sum(r(i - 1) < p & p <= r(i))]; %#ok<AGROW>
end
end
