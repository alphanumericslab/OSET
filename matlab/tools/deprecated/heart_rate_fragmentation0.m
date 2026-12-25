function [pip, ials, pnn_ss, pnn_as] = heart_rate_fragmentation0(rrn_interval , fs)
% heart_rate_fragmentation0 - Deprecated: use hrf instead.
%
%   The earlier OSET implementation of the heart rate fragmentation indexes
%   (formerly heart_rate_fragmentation). It does not follow the published
%   algorithm: the percentages are divided by the number of intervals
%   instead of the counted points, its inflection and segment rules are its
%   own, NN intervals in s are guessed from a median below 5 and converted to
%   ms, and fs defaults to 250 Hz. It is kept, unchanged, so that earlier
%   results can be reproduced; hrf implements the published definitions with
%   explicit units (beat times in s).
%
%   Heart rate fragmentation describes the short-term alternations of the
%   heart rate (inflections of the NN-interval series) that are not
%   explained by autonomic regulation.
%
% Syntax:
%   [pip, ials, pnn_ss, pnn_as] = heart_rate_fragmentation0(rrn_interval)
%   [pip, ials, pnn_ss, pnn_as] = heart_rate_fragmentation0(rrn_interval, fs)
%
% Inputs:
%   rrn_interval: NN-interval durations (ms; values in seconds are detected
%       and converted, with a warning).
%   fs (optional): ECG sampling frequency (Hz); successive differences below
%       1000/fs ms are treated as zero. Default: 250 Hz (4 ms).
%
% Outputs:
%   pip: Percentage of inflection points (fraction, 0 to 1).
%   ials: Inverse average length of the acceleration/deceleration segments
%       (1 / number of intervals).
%   pnn_ss: Percentage of NN intervals in short segments (fraction, 0 to 1).
%   pnn_as: Percentage of NN intervals in alternation segments of at least 3
%       intervals (fraction, 0 to 1).
%   All four are NaN when the indexes cannot be computed (e.g. too few
%   intervals).
%
% References:
%   M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate fragmentation:
%   a new approach to the analysis of cardiac interbeat interval dynamics,"
%   Frontiers in Physiology 8:255, 2017.
%
% Revision History:
%   2026: First release (ECG feature extraction), as heart_rate_fragmentation
%   2026: Renamed heart_rate_fragmentation0 and deprecated (use hrf); code
%       unchanged, a deprecation warning added
%
% Authors:
%   Sajjad Karimi, Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

   warning('heart_rate_fragmentation0 has been deprecated. Use hrf instead.');

   %%
   if median(rrn_interval) < 5
        rrn_interval = 1000 * rrn_interval;
        warning('input should be in millisecond unit, automaticlly changed from second to millisecond')
   end

   % r for defining "acceptable" level of noise
   if nargin > 1 && ~isempty(fs)
           r = 1000/fs;
   else
           r = 4 ; % set to 4 millisecond tolerance by assuming fs = 250
   end

   %% Computing fragmentation parameters
   try
           % Number of RR intervals
           N = length(rrn_interval);
                        
           % Reshape input into a row vector
           rrn_interval = rrn_interval(:)';
                        
           % delta NNi: differences of consecutinve RR intervals with adding a dummy
           % at first to align length
           drri = diff(rrn_interval);
           drri = [3*r*sign(drri(1)), drri]; % adding a dummy value
                        
           drri(drri<r & drri>-r) = 0; % set small diff values to zero
           ind_zero_diff = find(drri==0);
           ind_zero_diff(ind_zero_diff==1) =[];
                        
           % % nextfill zero ∆NN for correct computing of ∆NNi x ∆NNi-1
           % drri(ind_zero_diff) = nan;
           % drri = fillmissing(drri,"next"); % if there are two consequtive zeros
                        
           % Product of consecutive ∆NN differences to find peaks and valleys
           % Inflection points are negative value 
           ip_loc = [drri(1:end-1) .* drri(2:end),1] < 0;
                        
           % Inflection points are also zero diffs and thier previous neighbors
           ip_loc(ind_zero_diff) = true;
           ip_loc(ind_zero_diff-1) = true;
                        
           % Number of inflection points (where detla NNi changes sign or ∆NN is zero in peaks and valleys)
           nip = sum(ip_loc);
                        
           % Percentage of inflection points (PIP)
           pip = nip / N;

           % Indices of inflection points
           ip_idx = find(ip_loc);
           ind_common = ismember(ind_zero_diff,ip_idx); % index zero ∆NN in set of inflection points
                        
           % Length of acceleration/deceleration segments: the difference between inflection point indices
           % is the length of the segments. But zero ∆NN should be excluded
           segment_lengths = [ip_idx(1), diff(ip_idx)];
                        
           segment_lengths(ind_common) = []; % excluding zero ∆NN
                        
           % Inverse Average Length of Segments (IALS)
           ials = 1 / mean(segment_lengths);
                        
           % Number of NN intervals in segments with less than three intervals
           short_segment_lengths = segment_lengths(segment_lengths < 3);
           nss = sum(short_segment_lengths);
                        
           % Percentage of ∆NN intervals in short accelerative and decelerative segments
            pnn_ss = nss / N;
                        
            diff_pattern = sign(drri); % looking for ABAB or +,-,+,- patterns
            ind_alter_candidates = movsum(diff_pattern, [3,0]) == 0 & movsum(abs(diff_pattern), [3,0]) == 4;
            index_alters = find(ind_alter_candidates);
            ind_alter_candidates(index_alters-1) = true;
            ind_alter_candidates(index_alters-2) = true;
            ind_alter_candidates(index_alters-3) = true;
                        
            % Percentage of NN intervals in alternation segments length > 3 (PAS)
            nas = sum(ind_alter_candidates(index_alters-1));
            pnn_as = nas / N;
   catch          
            pip     = NaN;
            ials    = NaN;
            pnn_ss  = NaN;
            pnn_as  = NaN;
    end 
end
