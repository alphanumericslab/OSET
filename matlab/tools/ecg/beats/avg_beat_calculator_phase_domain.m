function [ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin] = avg_beat_calculator_phase_domain(x,phase,bins,flag)
% avg_beat_calculator_phase_domain - Mean, median and SD of the ECG beats in the cardiac phase domain.
%
%   Each sample of x is assigned to one of `bins` phase bins of equal width
%   2*pi/bins according to its cardiac phase (a sawtooth in [-pi, pi) that
%   is zero at the R-peaks, e.g. from phase_calculator). Bin k (1-based) is
%   centered on 2*pi*(k - 1)/bins - pi; bin 1 is centered on -pi and wraps
%   around +-pi. The mean, median and standard deviation of the samples of
%   each bin give the average beat, the median beat and the beat-to-beat
%   variability as functions of phase. Since every beat spans the same phase
%   interval, beats of different lengths (heart rate variability) are
%   averaged without time warping; this phase-domain average beat is the
%   template used by the model-based ECG filters of the toolbox (Sameni et
%   al., 2007). With flag = 1, the mean and median beats are shifted so that
%   their first 10% (phases from -pi, i.e. mid-way between R-peaks, normally
%   on the isoelectric T-P segment) is at zero.
%
% Syntax:
%   [ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin] = avg_beat_calculator_phase_domain(x, phase, bins, flag)
%
% Inputs:
%   x: Single-channel ECG signal (vector, row or column; any amplitude unit).
%   phase: Cardiac phase of x in [-pi, pi) (same size as x), e.g. from
%       phase_calculator.
%   bins: Number of phase bins (positive integer), e.g. 250.
%   flag: 1 aligns the baseline of the mean beat (and of the median beat)
%       on zero, using the mean (median) of its first ceil(bins/10) bins;
%       0 no baseline alignment.
%
% Outputs:
%   ECGmean: Mean ECG beat (1 x bins), in the units of x.
%   ECGsd: Standard deviation of the samples in each bin (1 x bins; units of x),
%       normalized by n - 1 (0 for a bin with a single sample).
%   meanPhase: Phase of each bin (1 x bins, rad): the mean phase of its
%       samples; -pi for bin 1.
%   ECGmedian: Median ECG beat (1 x bins), in the units of x.
%   SamplesPerBin: Number of samples averaged in each phase bin (1 x bins);
%       for an empty bin, that of the two bins it is interpolated from (see
%       Notes).
%
% Notes:
%   Empty bins: a bin that receives no sample (few beats, many bins, or a
%   short record) is filled by linear interpolation over the non-empty bins,
%   circular in phase (the phase wraps at +-pi): between the nearest
%   non-empty bins before and after it, weighted by the bin distances. The
%   mean, median and SD are interpolated alike; meanPhase is interpolated
%   and wrapped to [-pi, pi) (-pi for bin 1, as for a non-empty bin 1). A
%   warning (avg_beat_calculator_phase_domain:emptyBins) gives the number of
%   empty bins. With no samples at all, ECGmean, ECGmedian and ECGsd are NaN
%   and meanPhase holds the bin centers.
%
% Example:
%   % Phase-domain average beat of an ECG lead (baseline removed, sampled
%   % at fs), on 250 phase bins
%   peaks = peak_det_local_search(ecg, 1.2/fs);
%   phase = phase_calculator(peaks);
%   [mn, sd, ph] = avg_beat_calculator_phase_domain(ecg, phase, 250, 1);
%   errorbar(ph, mn, sd/2);
%
% References:
%   - Sameni, R., Shamsollahi, M. B., Jutten, C., & Clifford, G. D. (2007).
%     A nonlinear Bayesian filtering framework for ECG denoising. IEEE
%     Transactions on Biomedical Engineering, 54(12), 2172-2185, doi:10.1109/TBME.2007.897817.
%
% Revision History:
%   2008: First release
%   2021: Median beat calculation and SamplesPerBin added
%   2023: Renamed from deprecated version MeanECGExtraction
%   2026: Empty phase bins filled by circular linear interpolation over the
%       non-empty bins, with a warning; runs of adjacent empty bins used to
%       take the placeholders of their empty neighbors (mean 0, SD -1) and
%       empty first or last bins were copied from one neighbor. Unchanged
%       when no bin is empty.
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

meanPhase = zeros(1, bins);
ECGmean = zeros(1, bins);
ECGmedian = zeros(1, bins);
ECGsd = zeros(1, bins);
SamplesPerBin = zeros(1, bins);

% Bin 1 is centered on -pi and wraps around +-pi; its phase is set to -pi (the mean of its wrapped
% phases would fall near 0). An empty bin gets placeholders here and is filled below.
I = find( phase >= (pi-pi/bins)  | phase < (-pi+pi/bins) );
SamplesPerBin(1) = length(I);
if ~isempty(I)
    meanPhase(1) = -pi;
    ECGmean(1) = mean(x(I));
    ECGmedian(1) = median(x(I));
    ECGsd(1) = std(x(I));
else
    meanPhase(1) = 0; % empty bin (filled below)
    ECGmean(1) = 0;
    ECGmedian(1) = 0;
    ECGsd(1) = -1;
end
% Bins 2 ... bins: [2*pi*(i - 0.5)/bins - pi, 2*pi*(i + 0.5)/bins - pi), centered on 2*pi*i/bins - pi
for i = 1 : bins-1
    I = find( phase >= 2*pi*(i-0.5)/bins-pi & phase < 2*pi*(i+0.5)/bins-pi );
    SamplesPerBin(i + 1) = length(I);
    if(~isempty(I))
        meanPhase(i + 1) = mean(phase(I));
        ECGmean(i + 1) = mean(x(I));
        ECGmedian(i + 1) = median(x(I));
        ECGsd(i + 1) = std(x(I));
    else
        meanPhase(i + 1) = 0; % empty bin (filled below)
        ECGmean(i + 1) = 0;
        ECGmedian(i + 1) = 0;
        ECGsd(i + 1) = -1;
    end
end
% Empty bins: filled by circular linear interpolation over the non-empty bins (see the local
% function below)
empty_bins = find(SamplesPerBin == 0);
if ~isempty(empty_bins)
    warning('avg_beat_calculator_phase_domain:emptyBins', ...
        'avg_beat_calculator_phase_domain: %d of the %d phase bins have no samples; filled by circular linear interpolation over the non-empty bins (fewer bins or more beats avoid it)', ...
        numel(empty_bins), bins);
    [ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin] = fill_empty_bins(ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin, empty_bins);
end

% Optional baseline alignment on the first 10% of the beat (from phase -pi: mid RR interval,
% normally on the isoelectric T-P segment)
if flag==1
    ECGmean = ECGmean - mean(ECGmean(1:ceil(length(ECGmean)/10)));
    ECGmedian = ECGmedian - median(ECGmedian(1:ceil(length(ECGmedian)/10)));
end

end

function [ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin] = fill_empty_bins(ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin, empty_bins)
% fill_empty_bins - Fills the empty phase bins by circular linear interpolation.
%   Empty bin k: linear interpolation between the nearest non-empty bins p (before) and n (after),
%   taken circularly (indexes p < 1 or n > bins wrap around, their phases shifted by -+2*pi), with
%   the weights of the bin distances d1 = k - p and d2 = n - k: v = (d2*v(p) + d1*v(n))/(d1 + d2).
%   The mean, median and SD are interpolated alike; the phase of an empty bin 1 is -pi (as for a
%   non-empty bin 1), that of the other empty bins is interpolated and wrapped to [-pi, pi). The
%   number of samples of an empty bin is that of the bins it is interpolated from,
%   SamplesPerBin(p) + SamplesPerBin(n) (counted once when p and n are the same bin).
bins = numel(SamplesPerBin);
full_bins = find(SamplesPerBin > 0);
if isempty(full_bins) % no samples at all: nothing to interpolate from
    ECGmean(:) = nan;
    ECGmedian(:) = nan;
    ECGsd(:) = nan;
    meanPhase = 2*pi*(0 : bins - 1)/bins - pi; % bin centers
    return
end
spb = SamplesPerBin; % counts of the non-empty bins (SamplesPerBin is overwritten in the loop)
for k = empty_bins(:)'
    % Nearest non-empty bin before k, wrapping to the last non-empty bin (one period earlier)
    p = full_bins(find(full_bins < k, 1, 'last'));
    shift_p = 0; % bin index shift of p (-bins when it wraps around)
    ph_p = 0; % phase shift of p (-2*pi when it wraps around)
    if isempty(p)
        p = full_bins(end);
        shift_p = -bins;
        ph_p = -2*pi;
    end
    % Nearest non-empty bin after k, wrapping to the first non-empty bin (one period later)
    n = full_bins(find(full_bins > k, 1, 'first'));
    shift_n = 0;
    ph_n = 0;
    if isempty(n)
        n = full_bins(1);
        shift_n = bins;
        ph_n = 2*pi;
    end
    % Distance-weighted interpolation; the phase is unwrapped across +-pi, then wrapped back
    d1 = k - (p + shift_p);
    d2 = (n + shift_n) - k;
    ECGmean(k) = (d2*ECGmean(p) + d1*ECGmean(n))/(d1 + d2);
    ECGmedian(k) = (d2*ECGmedian(p) + d1*ECGmedian(n))/(d1 + d2);
    ECGsd(k) = (d2*ECGsd(p) + d1*ECGsd(n))/(d1 + d2);
    if k == 1
        meanPhase(k) = -pi;
    else
        ph = (d2*(meanPhase(p) + ph_p) + d1*(meanPhase(n) + ph_n))/(d1 + d2);
        meanPhase(k) = ph - 2*pi*floor((ph + pi)/(2*pi));
    end
    if p == n
        SamplesPerBin(k) = spb(p);
    else
        SamplesPerBin(k) = spb(p) + spb(n);
    end
end
end
