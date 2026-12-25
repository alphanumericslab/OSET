function [ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin] = MeanECGExtraction(x,phase,bins,flag)
% MeanECGExtraction - Deprecated: use avg_beat_calculator_phase_domain instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('MeanECGExtraction has been deprecated. Use avg_beat_calculator_phase_domain instead.');
[ECGmean, ECGsd, meanPhase, ECGmedian, SamplesPerBin] = avg_beat_calculator_phase_domain(x,phase,bins,flag);
