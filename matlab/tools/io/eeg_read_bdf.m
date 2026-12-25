function varargout = eeg_read_bdf(varargin)
% eeg_read_bdf - Reads EEG data and header information from a BioSemi BDF file.
%   This function is the OSET entry point of the BDF reader of Gleb
%   Tcheslavski, which is kept in third_party/eeg-read-bdf/ with its
%   author's terms (see third_party/README.md) as the MATLAB package oset_eeg_read_bdf (added
%   to the path by setup_oset); it holds none of its code. It checks that
%   the package is on the path (require_eeg_read_bdf: error
%   OSET:missingDependency otherwise) and calls
%   oset_eeg_read_bdf.eeg_read_bdf with the same arguments; see
%   help oset_eeg_read_bdf.eeg_read_bdf for the file format and the outputs.
%
% Syntax:
%   [data,numChan,labels,txt,fs,gain,prefiltering,ChanDim] = eeg_read_bdf(filename,SecLoad,reshape)
%
% Inputs:
%   filename: BDF file name (char).
%   SecLoad: Duration to load (s, scalar), or 'all' to load all records.
%   reshape: 'y' reorders the 65 channels of a BioSemi ActiveTwo recording
%       into the 10-20 order; 'n' keeps the file order.
%
% Outputs:
%   data: EEG data, numChan x samples, raw 24-bit digital values (double; ADC
%       units, no gain applied: multiply by gain for the physical unit ChanDim)
%   numChan: number of channels (including the status channel)
%   labels: channel labels (cell array)
%   txt: recording text (cell array)
%   fs: sampling frequency (Hz) of the first channel
%   gain: physical units (ChanDim) per digital (ADC) unit, of the first channel
%   prefiltering: filters used during the recording, of the first channel (cell
%       array)
%   ChanDim: physical dimension of the first channel only (cell array with one
%       element, for instance uV)
%
% Requirements:
%   BDF reader (third_party) (oset_eeg_read_bdf.eeg_read_bdf): MATLAB package oset_eeg_read_bdf (G.
%     Tcheslavski), not a MathWorks toolbox, kept in third_party/eeg-read-bdf under its author's
%     terms and added to the path by setup_oset (see matlab/README.md)
%
% Notes:
%   Requires the package oset_eeg_read_bdf (third_party/eeg-read-bdf/matlab,
%   added to the path by setup_oset); without it the error
%   OSET:missingDependency is raised.
%
% References:
%   B. Kemp, A. Varri, A. C. Rosa, K. D. Nielsen and J. Gade, "A simple
%     format for exchange of digitized polygraphic recordings,"
%     Electroencephalography and Clinical Neurophysiology, vol. 82, no. 5,
%     pp. 391-393, 1992. doi:10.1016/0013-4694(92)90009-7 (the EDF format,
%     which BDF extends to 24-bit samples)
%   E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing:
%     an ERP and functional connectivity MATLAB toolbox - User Guide,
%     Version 1.0," arXiv:1907.02862, 2019 (the toolbox that distributed the
%     reader)
%
% Revision History:
%   2026: the reader moved to third_party/eeg-read-bdf/ (package
%       oset_eeg_read_bdf); this function calls it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

require_eeg_read_bdf('eeg_read_bdf');
[varargout{1:max(nargout, 1)}] = oset_eeg_read_bdf.eeg_read_bdf(varargin{:});
end
