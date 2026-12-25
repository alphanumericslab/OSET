function [erd_area, ers_area, quant_erp] = erp_quantification(erp, fs, trigger_time, varargin)
% erp_quantification - ERP quantification: areas of the event-related desynchronization (ERD) and synchronization (ERS) events relative to a reference period.
%
%   ERD and ERS are the decrease and the increase of the power of an EEG
%   rhythm (e.g. mu or beta over the motor cortex around a movement)
%   relative to a reference period before the event [1, 2]. The input is
%   the time course of that power, e.g. the trigger-averaged band power of
%   trigger_avg_erp. The method:
%   1. Reference: the mean m and the standard deviation s (normalized by
%      N - 1) of erp over the reference period ref_per around the trigger
%      define the confidence band m +/- cof_intv*s.
%   2. Detection: after the trigger, the samples at or below the lower
%      edge are ERD samples and those at or above the upper edge ERS
%      samples; runs of consecutive samples form the events.
%   3. Area: for each event, the sum of the distances between the band
%      edge and erp over its samples, divided by the number of its samples
%      plus one (see Notes).
%   quant_erp expresses erp in percent of the reference mean.
%
% Syntax:
%   [erd_area, ers_area, quant_erp] = erp_quantification(erp, fs, trigger_time)
%   [erd_area, ers_area, quant_erp] = erp_quantification(erp, fs, trigger_time, ref_per, cof_intv)
%
% Inputs:
%   erp: ERP time course, a vector (row or column); for quant_erp, a
%       positive quantity such as a band-power envelope (see Notes).
%   fs: Sampling frequency (Hz).
%   trigger_time: Trigger time (s from the start of erp); the trigger is
%       sample round(trigger_time*fs) (1-based).
%   ref_per (optional): Reference period [-a, -b] relative to the trigger
%       (s): the samples round((trigger_time - a)*fs) to
%       round((trigger_time - b)*fs). Default: [-1.3, -0.3].
%   cof_intv (optional): Half-width of the confidence band, in standard
%       deviations of erp over the reference period: the band is
%       mean +/- cof_intv*std. Default: 3.
%   Optional inputs not specified must be given as [] (both or none).
%
% Outputs:
%   erd_area: Cell array of the ERD event areas, one per event in time
%       order (empty if there is no ERD event); units of erp.
%   ers_area: Cell array of the ERS event areas, likewise.
%   quant_erp: erp in percent of its reference-period mean,
%       (erp/mean)*100, a row vector.
%
% Notes:
%   - The "area" of an event of n samples is sum(|erp - edge|)/(n + 1): the
%     mean distance to the band edge times n/(n + 1) (half of it for a
%     one-sample event); it is not multiplied by the sampling interval.
%   - The detection and the areas are invariant to the units of erp:
%     scaling erp by c scales the band and the areas by c and leaves the
%     event samples unchanged.
%   - quant_erp divides by the reference-period mean, so it is meaningful
%     only for a positive quantity such as a band-power envelope (the usual
%     ERD/ERS input). For a zero-mean voltage ERP the mean is near zero and
%     the percentages blow up or change sign; use erd_area and ers_area
%     instead.
%   - The reference period and the trigger must lie inside erp.
%
% Example:
%   % ERD/ERS of the beta-band ERP of synchronized trials (trigger_avg_erp)
%   [erp, ~, trig_sec] = trigger_avg_erp(eeg, fs, 'beta', onset_time, 2, []);
%   [erd_area, ers_area, pct] = erp_quantification(erp, fs, trig_sec);
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: reference period and trigger rounded
%      to samples; events end before the next event; empty outputs when
%      there is no ERD or ERS event; confidence band mean +/- cof_intv*std
%      of the reference period (it was cof_intv*sqrt(std)); column-vector
%      ERPs accepted; Python port. Details under Revision History.
%
% References:
%   [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal
%       Processing: an ERP and functional connectivity MATLAB toolbox - User
%       Guide, Version 1.0," arXiv:1907.02862, 2019.
%   [2] G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG
%       synchronization and desynchronization: basic principles," Clinical
%       Neurophysiology, vol. 110, no. 11, pp. 1842-1857, 1999.
%       https://doi.org/10.1016/s1388-2457(99)00141-8
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET. Reference period rounded in samples (was in
%       seconds); the trigger sample is rounded; events do not include the
%       first sample of the next event; empty outputs when there is no ERD
%       or ERS event (was one empty event, or an error); column-vector ERPs
%       accepted.
%   2026: Confidence band mean +/- cof_intv*std of the reference period (was
%       cof_intv*sqrt(std), which depended on the units of erp); the
%       quant_erp limitation documented.
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% optional inputs: none or both ([] for a default)
if nargin < 3
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 3
    ref_per = [-1.3, -0.3];
    cof_intv = 3;
elseif nargin > 3
    if size(varargin, 2) ~= 2
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            ref_per = [-1.3, -0.3];
        else
            ref_per = varargin{1};
        end
        if isempty(varargin{2})
            cof_intv = 3;
        else
            cof_intv = varargin{2};
        end
    end
end
if (~(isscalar(fs) && isscalar(trigger_time) && isscalar(cof_intv)))
    error('***fs, trigger time and confidence interval coeff. have to be scalars***')
end
if(isscalar(erp) || isscalar(ref_per))
    error('***input ERP signal and the reference period have to be double vectors***')
end
erp = erp(:)'; % row vector (the event indexes are concatenated as rows)

% mean and confidence band (mean +/- cof_intv*sigma) of the reference period
time_vect = round((trigger_time+ref_per(1))*fs) : round((trigger_time+ref_per(2))*fs);
ref_val = mean(erp(time_vect));
intv_tresh = [-cof_intv*std(erp(time_vect)), cof_intv*std(erp(time_vect))]; % mean +/- cof_intv*sigma

% erp in percent of the reference mean
quant_erp = (erp/ref_val)*100;

% samples after the trigger below (ERD) or above (ERS) the band; indexes from the trigger sample
erp_after = erp(round(trigger_time*fs):end);
erd_indx = find(erp_after<=(ref_val+intv_tresh(1)));
ers_indx = find(erp_after>=(ref_val+intv_tresh(2)));

% split the samples into events of consecutive samples: an event starts where the index jumps
erd_indx_seppoint = [0, diff(erd_indx)]; % zero-padding for the length
ers_indx_seppoint = [0, diff(ers_indx)]; % zero-padding for the length
erd_sep_indx = find(erd_indx_seppoint~=1);
ers_sep_indx = find(ers_indx_seppoint~=1);

if isempty(erd_indx) % no ERD event ([0, diff([])] is 0, so erd_sep_indx is never empty)
    erd_indx_all = {};
else
    for i=1:length(erd_sep_indx)
        % these sizes should be variable; DO NOT preallocate
        if i==length(erd_sep_indx)
            erd_indx_all{i} = erd_indx(erd_sep_indx(i):end);
        else
            erd_indx_all{i} = erd_indx(erd_sep_indx(i):erd_sep_indx(i+1)-1);
        end
    end
end
if isempty(ers_indx) % no ERS event
    ers_indx_all = {};
else
    for i=1:length(ers_sep_indx)
        % this size should be variable; DO NOT preallocate
        if i==length(ers_sep_indx)
            ers_indx_all{i} = ers_indx(ers_sep_indx(i):end);
        else
            ers_indx_all{i} = ers_indx(ers_sep_indx(i):ers_sep_indx(i+1)-1);
        end
    end
end

erd_area = {}; % empty when there is no ERD or ERS event
ers_area = {};

% ERD areas: distance from the lower band edge down to erp, summed over the event and divided
% by its length + 1
for i=1:length(erd_indx_all)
    erd_area_tot{i} = sum((ref_val+intv_tresh(1))*ones(1, length(erd_indx_all{i})));
    erd_area_adj{i} = sum(erp_after(erd_indx_all{i}));
    erd_area{i} = (erd_area_tot{i} - erd_area_adj{i})/(length(erd_indx_all{i})+1); % n + 1 as in the original toolbox (an event is never empty)
end

% ERS areas: distance from the upper band edge up to erp, likewise
for i=1:length(ers_indx_all)
    ers_area_tot{i} = sum(erp_after(ers_indx_all{i}));
    ers_area_adj{i} = sum((ref_val+intv_tresh(2))*ones(1, length(ers_indx_all{i})));
    ers_area{i} = (ers_area_tot{i} - ers_area_adj{i})/(length(ers_indx_all{i})+1); % n + 1 as in the original toolbox (an event is never empty)
end

end
