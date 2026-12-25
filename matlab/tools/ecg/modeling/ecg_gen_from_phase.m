function x = ecg_gen_from_phase(params, phase)
% ecg_gen_from_phase - Synthetic ECG from a cardiac phase signal using a Gaussian mixture model.
%
%   Each ECG wave (P, Q, R, S, T) is modelled as a Gaussian kernel in the
%   cardiac phase domain, as in the dynamical ECG model of McSharry et al.
%   (2003). Given a phase signal phase(n) in [-pi, pi] (0 at the R-peaks,
%   e.g. from phase_calculator), the synthetic ECG is
%       x(n) = sum_k alpha_k * exp(-d_k(n)^2 / (2 * b_k^2)),
%       d_k(n) = mod(phase(n) - theta_k + pi, 2*pi) - pi,
%   where alpha_k, b_k and theta_k are the amplitude, width (STD, radians)
%   and centre (radians) of kernel k. Because the model is driven by the
%   phase, every beat is stretched or compressed to the local RR interval
%   of the reference ECG. Typical use: rebuild an ECG from the parameters
%   fitted to a beat by ecg_beat_fitter_gmm or ecg_beat_fitter_gmm_gui,
%   or generate a reference signal aligned with a recorded ECG.
%
% Syntax:
%   x = ecg_gen_from_phase(params, phase)
%
% Inputs:
%   params: Kernel parameters, either a vector of length 3*L for L kernels,
%       [alpha, b, theta] with
%           alpha = params(1:L): kernel amplitudes (signal units)
%           b = params(L+1:2*L): kernel widths (STD, radians)
%           theta = params(2*L+1:3*L): kernel centres (radians)
%       or a structure with fields alpha, b and theta (vectors of length L)
%       with the same definitions.
%   phase: Cardiac phase signal in radians, in [-pi, pi] (vector or array of
%       any shape), e.g. from phase_calculator.
%
% Outputs:
%   x: Synthetic ECG, the same size as phase (units of alpha).
%
% Notes:
%   - The phase distance d_k is fully wrapped to [-pi, pi) (mod), as in
%     ecg_gen_gmm and the VCG generators: the model is 2*pi-periodic in the
%     phase, so a kernel centred near +pi (e.g. a wide T-wave kernel)
%     continues across the beat boundary into the start of the next beat,
%     and the synthetic ECG is continuous at the phase wrap.
%
% TODO:
%   Return the analytic Jacobians to accelerate the convergence of the
%   nonlinear least squares solver (added Feb. 2019).
%
% References:
%   - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
%     (2003). A dynamical model for generating synthetic electrocardiogram
%     signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
%     https://doi.org/10.1109/TBME.2003.808805
%   - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
%     Multichannel ECG and noise modeling: application to maternal and
%     fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
%     2007, 043407. https://doi.org/10.1155/2007/43407
%
% Revision History:
%   2006: First release.
%   2023: Documented and renamed from deprecated version ECGModel.
%   2026: Help completed (model with the phase wrap, references).
%   2026: Phase distance fully wrapped (mod) so kernels near +-pi continue
%       across the beat boundary; the legacy rem cut them at the phase wrap.
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isstruct(params)
    alpha = params.alpha;
    b = params.b;
    theta = params.theta;
else
    % Flat parameter vector: [alpha, b, theta], L values each
    L = length(params) / 3;

    alpha = params(1:L);
    b = params(L + 1 : 2 * L);
    theta = params(2 * L + 1 : 3 * L);
end

% Sum of the Gaussian kernels evaluated at the phase distances
x = zeros(size(phase));
for j = 1:length(alpha)
    % Phase distance to the kernel centre, wrapped to [-pi, pi)
    dtheta = mod(phase - theta(j) + pi, 2 * pi) - pi;
    
    x = x + alpha(j) .* exp(-dtheta .^ 2 ./ (2 * b(j) .^ 2));
end
