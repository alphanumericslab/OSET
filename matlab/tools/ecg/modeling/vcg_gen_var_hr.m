function [vcg, phi] = vcg_gen_var_hr(HR, fs, alpha, b, theta, theta0, varargin)
% vcg_gen_var_hr - Synthetic cardiac dipole/VCG with a beat-by-beat variable heart rate.
%
%   The cardiac dipole (the vectorcardiogram, VCG) is modeled as in
%   Sameni et al. (2007), the three-dimensional extension of the dynamical
%   ECG model of McSharry et al. (2003): each coordinate c = x, y, z is a
%   sum of Gaussian kernels in the cardiac phase,
%       c = sum_k alpha_k^c * exp(-d_k^c^2 / (2 * (b_k^c)^2)),
%       d_k^c = mod(phi - theta_k^c + pi, 2*pi) - pi.
%   Here the phase rotates at a rate that changes from beat to beat: beat k
%   has the angular frequency w_k = 2*pi*HR(k)/60, so a heart rate series
%   (e.g. an RR tachogram converted to BPM, with heart rate variability) is
%   turned into a dipole whose beats follow it; the morphology is stretched
%   with the beat length, as in Clifford et al. (2010). The first beat
%   starts at theta0 and is completed up to the phase pi. Two
%   implementations are provided:
%     'MATRIX' (closed form, as in vcg_gen_direct_sum): beat k lasts
%       round(60*fs/HR(k)) samples (the first beat only its remaining
%       fraction (pi - theta0)/(2*pi)), the phase is the cumulative sum of
%       the piecewise-constant w*dt, and the Gaussian sums are evaluated
%       directly at every sample.
%     'LOOP' (state-space form, as in vcg_gen_state_space): the phase and
%       the coordinates are integrated with the forward Euler method,
%           c(n+1) = c(n) - dt * sum_k w * alpha_k / b_k^2 * d_k(n)
%                             * exp(-d_k(n)^2 / (2 * b_k^2)),
%       and HR advances to the next beat each time the phase wraps, until
%       all beats are generated.
%
% Syntax:
%   [vcg, phi] = vcg_gen_var_hr(HR, fs, alpha, b, theta, theta0)
%   [vcg, phi] = vcg_gen_var_hr(HR, fs, alpha, b, theta, theta0, method)
%
% Inputs:
%   HR: Heart rate of each beat in BPM (vector, either orientation).
%   fs: Sampling frequency in Hz.
%   alpha: Structure with fields x, y and z: amplitudes of the Gaussian
%       kernels of each dipole/VCG coordinate (vectors of either
%       orientation, signal units).
%   b: Structure with fields x, y and z: widths of the kernels (vectors of
%       the same lengths as alpha, STD in radians).
%   theta: Structure with fields x, y and z: centers of the kernels
%       (vectors of the same lengths as alpha, radians).
%   theta0: Initial phase in radians, in [-pi, pi].
%   method (optional): 'MATRIX' (closed form) or 'LOOP' (Euler
%       integration). Default: 'MATRIX'.
%
% Outputs:
%   vcg: Structure with fields x, y and z, the dipole/VCG coordinates
%       (row vectors, the same length as phi; units of alpha).
%   phi: Cardiac phase in radians, wrapped to [-pi, pi) (row vector). Its
%       length is set by HR: sum(round(60*fs./HR)) samples, the first beat
%       shortened, in 'MATRIX' mode, where phi(1) is one step after theta0;
%       in 'LOOP' mode phi(1) = theta0 and the signal ends at the sample
%       after the last phase wrap.
%
% Notes:
%   - In 'MATRIX' mode the beat lengths are rounded to whole samples, so
%     the rate changes coincide with the phase wraps only approximately
%     (within a fraction of a sample per beat).
%   - 'LOOP' has the Euler integration error and no baseline restoring
%     term; 'MATRIX' is exact for the same phase.
%
% References:
%   - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
%     model for generating abnormal electrocardiographic rhythms. Physiological
%     Measurement, 31(5), 595-609. https://doi.org/10.1088/0967-3334/31/5/001
%   - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
%     Multichannel ECG and noise modeling: application to maternal and
%     fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
%     2007, 043407. https://doi.org/10.1155/2007/43407
%   - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
%     (2003). A dynamical model for generating synthetic electrocardiogram
%     signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
%     https://doi.org/10.1109/TBME.2003.808805
%
% Revision History:
%   2012: First release.
%   2023: Renamed from the deprecated version DipoleGenerator3.
%   2026: Vector inputs accepted in either orientation (column vectors gave
%         wrong results before); outputs are always rows. 'LOOP' mode: the
%         initial values are set at the first sample only (they were
%         recomputed at every sample of the first beat, which lost that beat
%         and made the VCG shorter than phi).
%   2026 (v5.1.0): The error for an undefined implementation method has an identifier
%       (vcg_gen_var_hr:method).
%
% Authors:
%   Reza Sameni, 2012-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 6 && ~isempty(varargin{1})
    method = varargin{1};
else
    method = 'MATRIX';
end

% Vectors of either orientation are accepted; the matrix form below needs rows
for c = 'xyz'
    alpha.(c) = alpha.(c)(:)';
    b.(c) = b.(c)(:)';
    theta.(c) = theta.(c)(:)';
end
HR = HR(:)';

switch method
    case 'LOOP'
        dt = 1 / fs;
        X = [];
        Y = [];
        Z = [];
        phi = theta0;
        i = 1;

        % Forward-Euler integration, one sample per iteration; i is the current beat
        while true
            w = 2 * pi * HR(i) / 60; % angular frequency of beat i (rad/s)

            % Wrapped phase distances to the kernel centers of each coordinate
            dtetaix = mod(phi(end) - theta.x + pi, 2 * pi) - pi;
            dtetaiy = mod(phi(end) - theta.y + pi, 2 * pi) - pi;
            dtetaiz = mod(phi(end) - theta.z + pi, 2 * pi) - pi;

            % Initial values: the Gaussian sums at theta0
            if isempty(X)
                X = sum(alpha.x .* exp(-dtetaix .^ 2 ./ (2 * b.x .^ 2)));
                Y = sum(alpha.y .* exp(-dtetaiy .^ 2 ./ (2 * b.y .^ 2)));
                Z = sum(alpha.z .* exp(-dtetaiz .^ 2 ./ (2 * b.z .^ 2)));
            end

            % dc/dt = -sum_k w * alpha_k / b_k^2 * d_k * exp(-d_k^2 / (2 b_k^2))
            X = cat(2, X, X(end) - dt * sum(w * alpha.x ./ (b.x .^ 2) .* dtetaix .* exp(-dtetaix .^ 2 ./ (2 * b.x .^ 2))));
            Y = cat(2, Y, Y(end) - dt * sum(w * alpha.y ./ (b.y .^ 2) .* dtetaiy .* exp(-dtetaiy .^ 2 ./ (2 * b.y .^ 2))));
            Z = cat(2, Z, Z(end) - dt * sum(w * alpha.z ./ (b.z .^ 2) .* dtetaiz .* exp(-dtetaiz .^ 2 ./ (2 * b.z .^ 2))));

            phi = cat(2, phi, mod(phi(end) + w * dt + pi, 2 * pi) - pi);

            % A phase wrap starts the next beat
            if abs(phi(end) - phi(end - 1)) > pi
                i = i + 1;
            end

            % Stop after the last beat of HR
            if i > length(HR)
                break;
            end
        end

        vcg.x = X;
        vcg.y = Y;
        vcg.z = Z;

    case 'MATRIX'
        dt = 1/fs;
        w = 2 * pi * HR / 60; % angular frequency of each beat (rad/s)
        % Beat lengths in samples; the first beat only covers the phase from theta0 to pi
        samples_per_beat = round(fs./(HR/60));
        samples_per_beat(1) =  round((1 - (theta0+pi)/(2*pi))*samples_per_beat(1));
        cumlen = cumsum(samples_per_beat);

        % Piecewise-constant angular frequency, one value per sample
        N = sum(samples_per_beat);
        ww = zeros(1,N);
        ww(1:cumlen(1)) = repmat(w(1),1,samples_per_beat(1));
        for i = 2:length(w)
            ww(cumlen(i-1)+1:cumlen(i)) = w(i);
        end
        ww(cumlen(length(w)):end) = w(end);

        % Phase accumulated from theta0 and wrapped to [-pi, pi); the first sample is one step after theta0
        phi = cumsum([theta0+pi,ww*dt]);
        phi = mod(phi,2*pi)-pi;
        phi = phi(2:end);

        % N x L matrices of wrapped phase distances, then the Gaussian sums of each coordinate
        dtetaix = mod(phi(ones(length(theta.x),1),:)' - theta.x(ones(1,N),:) + pi , 2*pi) - pi;
        dtetaiy = mod(phi(ones(length(theta.y),1),:)' - theta.y(ones(1,N),:) + pi , 2*pi) - pi;
        dtetaiz = mod(phi(ones(length(theta.z),1),:)' - theta.z(ones(1,N),:) + pi , 2*pi) - pi;

        X = sum(alpha.x(ones(1,N),:) .* exp(-dtetaix .^2 ./ (2*b.x(ones(1,N),:) .^ 2)),2);
        Y = sum(alpha.y(ones(1,N),:) .* exp(-dtetaiy .^2 ./ (2*b.y(ones(1,N),:) .^ 2)),2);
        Z = sum(alpha.z(ones(1,N),:) .* exp(-dtetaiz .^2 ./ (2*b.z(ones(1,N),:) .^ 2)),2);

        vcg.x = X';
        vcg.y = Y';
        vcg.z = Z';

    otherwise
        error('vcg_gen_var_hr:method', 'Undefined implementation method');
end
