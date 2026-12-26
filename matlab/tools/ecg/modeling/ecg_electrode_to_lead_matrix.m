function [A, A_pinv] = ecg_electrode_to_lead_matrix(num_leads)
% ecg_electrode_to_lead_matrix - Matrix from the electrode potentials to the leads of the standard ECG.
%
%   The leads of the standard ECG are linear combinations of the potentials
%   of the electrodes RA, LA and LL (right arm, left arm, left leg) and V1
%   to V6 (precordial): leads = A * electrodes, with
%     - the Einthoven leads I = LA - RA, II = LL - RA, III = LL - LA;
%     - the Goldberger augmented leads aVR = RA - (LA + LL)/2,
%       aVL = LA - (RA + LL)/2, aVF = LL - (RA + LA)/2;
%     - the precordial leads Vk = Vk - (RA + LA + LL)/3, relative to the
%       Wilson central terminal.
%   The rows of A sum to zero: a potential common to all the electrodes is
%   not seen in the leads, so the pseudo-inverse of A recovers the electrode
%   potentials relative to their average. The right-leg electrode (RL, the
%   reference of the amplifier) does not enter any lead.
%
% Syntax:
%   [A, A_pinv] = ecg_electrode_to_lead_matrix
%   [A, A_pinv] = ecg_electrode_to_lead_matrix(num_leads)
%
% Inputs:
%   num_leads (optional): Lead set, in this order: 2: I, II; 3: I, II, III;
%       6: I, II, III, aVR, aVL, aVF; 8: I, II, V1-V6; 12 (default): I, II,
%       III, aVR, aVL, aVF, V1-V6.
%
% Outputs:
%   A: Electrode-to-lead matrix (num_leads x 3 for 2, 3 and 6 leads, with
%       the electrode columns RA, LA, LL; num_leads x 9 for 8 and 12 leads,
%       with the columns RA, LA, LL, V1-V6; unitless).
%   A_pinv: Pseudo-inverse of A (3 x num_leads or 9 x num_leads; unitless):
%       maps the leads to the electrode potentials relative to their
%       average.
%
% Notes:
%   - Error 'ecg_electrode_to_lead_matrix:num_leads' when num_leads is not
%     2, 3, 6, 8 or 12.
%   - The Python ecg_electrode_to_lead_matrix gives the same results.
%
% Example:
%   % Einthoven's law (II = I + III) in the rows of the matrix
%   [A, A_pinv] = ecg_electrode_to_lead_matrix(12);
%   max(abs(A(2, :) - A(1, :) - A(3, :)))   % 0
%
% References:
%   P. Kligfield et al., "Recommendations for the standardization and
%   interpretation of the electrocardiogram: part I: the electrocardiogram
%   and its technology," Circulation, vol. 115, no. 10, pp. 1306-1324,
%   2007, doi:10.1161/CIRCULATIONAHA.106.180200.
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 1 || isempty(num_leads)
    num_leads = 12;
end
if ~(isnumeric(num_leads) && isscalar(num_leads) && any(num_leads == [2, 3, 6, 8, 12]))
    error('ecg_electrode_to_lead_matrix:num_leads', 'num_leads must be 2, 3, 6, 8 or 12.');
end

% Einthoven leads (I, II, III), then the Goldberger augmented leads (aVR, aVL, aVF)
%       RA    LA    LL
limb = [-1,    1,    0; ...   % I = LA - RA
        -1,    0,    1; ...   % II = LL - RA
         0,   -1,    1; ...   % III = LL - LA
         1, -0.5, -0.5; ...   % aVR
      -0.5,    1, -0.5; ...   % aVL
      -0.5, -0.5,    1];      % aVF
if num_leads <= 6
    A = limb(1 : num_leads, :);
else
    % Precordial leads are relative to the Wilson central terminal (RA + LA + LL)/3
    limb = limb(1 : num_leads - 6, :);
    A = [limb, zeros(size(limb, 1), 6); -ones(6, 3) / 3, eye(6)];
end
A_pinv = pinv(A);
end
