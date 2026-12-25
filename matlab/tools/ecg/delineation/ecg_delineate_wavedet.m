function out = ecg_delineate_wavedet(varargin)
% ecg_delineate_wavedet - Wavelet-based ECG delineator (wavedet) with given R peaks, per lead and multilead
%   P-wave, QRS and T-wave onsets, peaks and ends per lead, and the multilead
%   marks of the single-lead rules (SLR), by the wavedet port of ecg-kit
%   (Martinez et al. 2004). This function is the OSET entry point of the
%   port, which is kept in third_party/wavedet/ with its own terms (see
%   third_party/README.md) as the MATLAB package oset_wavedet; it holds no
%   wavedet code.
%   It checks that the package is on the path (require_wavedet: error
%   OSET:missingDependency otherwise) and calls
%   oset_wavedet.ecg_delineate_wavedet with the same arguments. The method,
%   the parameters and the fixes made to the original are documented there:
%   help oset_wavedet.ecg_delineate_wavedet.
%   Not the reference design: the reference design and implementation of
%   wavedet are those of its authors (Martinez et al. 2004) and of ecg-kit
%   (https://github.com/marianux/ecg-kit). This code is a reimplementation
%   for OSET inspired by the ecg-kit code and the authors' published papers,
%   made for OSET's own comparisons (the 12-lead delineation fusion and the
%   delineation benchmarks), with only the corrections those needed, each
%   switchable (params.faithful = true restores ecg-kit's behaviour). It is
%   not a standard or reference implementation of wavedet: results obtained
%   with it are those of this reimplementation, not of wavedet.
%
% Syntax:
%   out = ecg_delineate_wavedet(data, fs, ecg_rpeaks_index)
%   out = ecg_delineate_wavedet(data, fs, ecg_rpeaks_index, params)
%   out = ecg_delineate_wavedet(..., Name=Value)
%
% Inputs:
%   data             - ECG in uV, leads x samples, or one lead (row or column
%                      vector); baseline wander already removed; finite
%   fs               - sampling frequency (Hz), any positive value
%   ecg_rpeaks_index - 1-based R-peak samples (required; [] for none), integer,
%                      strictly increasing, inside the record
%   params           - struct of overrides of the defaults ([] or omitted: the
%                      defaults; params.faithful = true turns every fix off);
%                      see help oset_wavedet.ecg_delineate_wavedet
%   Name-Value options:
%   leads            - 1-based rows of data to delineate ([], the default: all)
%
% Outputs:
%   out - struct of the multilead marks (Pon, P, Poff, QRSon, R, QRSoff, Ton,
%         T, Tprima, Toff: 1 x numel(ecg_rpeaks_index) rows of 1-based
%         samples, NaN where not found), per_lead, multilead_mode,
%         filter_bank and params (see help oset_wavedet.ecg_delineate_wavedet)
%
%   Errors: OSET:missingDependency when oset_wavedet is not on the path;
%   ecg_delineate_wavedet:<input> for invalid inputs.
%
% Requirements:
%   wavedet (third_party) (oset_wavedet.ecg_delineate_wavedet): MATLAB package oset_wavedet (ecg-kit
%     port), not a MathWorks toolbox, kept in third_party/wavedet with its own terms (see
%     third_party/README.md) and added to the path by setup_oset (see matlab/README.md)
%   Signal Processing Toolbox, optional (sinc): only for filter_bank 'general', at sampling rates
%     without stored filters
%
% Example:
%   out = ecg_delineate_wavedet(ecg, 500, rpeaks);
%   qt_ms = 1000 * (out.Toff - out.QRSon) / 500;
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular
%   signal processing. J Open Res Softw 2016;4:e8. doi:10.5334/jors.86
%   Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using
%   spatially projected leads from wavelet transform loops. IEEE Trans Biomed
%   Eng 2009;56(8):1996-2005. doi:10.1109/TBME.2009.2021658
%   Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in
%   multilead ECG signals: validation with the CSE database. Comput Biomed Res
%   1994;27(1):45-60. doi:10.1006/cbmr.1994.1006 (the single-lead rules)
%
% Revision History:
%   2026: the wavedet port moved to third_party/wavedet/ (package
%         oset_wavedet); this function calls it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

require_wavedet('ecg_delineate_wavedet');
out = oset_wavedet.ecg_delineate_wavedet(varargin{:});
end
