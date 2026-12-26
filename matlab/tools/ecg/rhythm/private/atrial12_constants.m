function c = atrial12_constants()
% atrial12_constants - Constants shared by atrial_activity_12lead and its private helpers.
%
%   The leads where atrial activity is read, unit conversions and the field
%   sets of the evidence output, kept in one place so that the MATLAB port
%   uses the same values and field order as the module constants of the
%   Python version (ATRIAL_LEADS, S_PER_MIN, DECI, EVIDENCE_NUMBERS,
%   EVIDENCE_FLAGS, EVIDENCE_KEYS).
%
% Syntax:
%   c = atrial12_constants()
%
% Outputs:
%   c: Struct:
%       atrial_leads: 1 x 5 cell, the leads where atrial activity is best
%           seen: 'V1, V2, II, III, aVF' (Emory), in the order II, III, aVF,
%           V1, V2
%       s_per_min: s per min (60)
%       deci: Tenths per unit: atrial_cycle_ms is given to 0.1 ms (10)
%       evidence_numbers: Numbers of the evidence output (NaN when missing)
%       evidence_flags: Flags of the evidence output ([] when the record was
%           not classified)
%       evidence_keys: Every field of the evidence output, in order
%       rr_pattern_defaults: Defaults of the repeating-RR-pattern test
%           (rr_cluster_gap_ms (ms), rr_max_clusters, rr_pattern_min_rr,
%           rr_pattern_min_share, rr_pattern_share), equal to the defaults of
%           the options of the same names of atrial_activity_12lead; used by
%           rhythm_analysis_12lead when its atrial input carries no params
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: MIN_EVENTS and P_AXIS_PERCENTILES removed: they are the parameters min_atrial_events and
%         p_axis_percentiles of atrial_activity_12lead
%   2026: rr_pattern_defaults (RR_PATTERN_DEFAULTS of the Python version), shared with
%         rhythm_analysis_12lead
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = struct();
c.atrial_leads = {'II', 'III', 'aVF', 'V1', 'V2'};
c.s_per_min = 60.0;
c.deci = 10.0;
c.rr_pattern_defaults = struct('rr_cluster_gap_ms', 80.0, 'rr_max_clusters', 2, 'rr_pattern_min_rr', 4, ...
    'rr_pattern_min_share', 0.25, 'rr_pattern_share', 0.8);
c.evidence_numbers = {'p_sync', 'atrial_rate_bpm', 'rr_range_ms', 'rr_nrmssd', 'df_hz', 'oi', 'rel_power', ...
    'march_cycle_ms', 'half_cycle_corr', 'cycle_self_corr', 'coupled_share'};
c.evidence_flags = {'locked', 'pp_constant', 'repeating', 'spec_flutter', 'peak_flutter', 'consistent', ...
    'rr_patterned', 'marched', 'flutter_cycle', 'flutter_2_to_1', 'locked_overridden'};
c.evidence_keys = {'locked', 'p_sync', 'pp_constant', 'repeating', 'atrial_rate_bpm', 'spec_flutter', ...
    'peak_flutter', 'consistent', 'rr_range_ms', 'rr_nrmssd', 'rr_patterned', 'df_hz', 'oi', 'rel_power', ...
    'marched', 'march_cycle_ms', 'half_cycle_corr', 'cycle_self_corr', 'flutter_cycle', 'flutter_2_to_1', ...
    'coupled_share', 'locked_overridden'};
end
