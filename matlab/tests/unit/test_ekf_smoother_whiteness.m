function tests = test_ekf_smoother_whiteness
% ecg_den_ekf_smoother: the innovation consistency measure a (normalized
% innovation squared).
%
% Item 146: a(1,:) divided the post-update phase residual (rad^2) by the ECG
% innovation variance (uV^2) and a(2,:) used the prior covariance without
% the forgetting factor. Each row is now the normalized innovation squared
% of its own observation, averaged over innov_wlen_s; the estimates are
% unchanged.
tests = functiontests(localfunctions);
end

function test_ekf_smoother_whiteness_is_one_for_a_consistent_filter(tc)
% Data from the filter's own model with the true Q and R: the time average
% of each row of a is 1. Under consistency the normalized innovations
% squared are chi-square(1) (mean 1, variance 2), so the average of N
% samples has a standard deviation sqrt(2/N) (0.014 here); the tolerance
% allows 3.29 of them (99.9 %) plus 0.06 for the EKF linearization error
% (about +3 % on this model). The 2006 measure gave about 1e-6 on row 1
% (rad^2 / uV^2).
c = model(); n = 10000;
rng(0); [Y, x0] = synthesize(c, n, []);
[~, ~, ~, ~, a] = run_ekf(c, Y, x0, [], 1, 0, 0, @ecg_den_ekf_smoother);
m = mean(a(:, c.fs + 1 : end), 2); % after a 1 s transient
tol = 3.29*sqrt(2/(n - c.fs)) + 0.06;
tc.verifySize(a, [2 n]);
tc.verifyLessThan(abs(m - 1), tol);
end

function test_ekf_smoother_whiteness_flags_a_heart_rate_change(tc)
% The data heart rate steps from 1.2 Hz to 1.6 Hz while the model keeps
% w = 2*pi*1.2 rad/s: the phase consistency row rises far above 1 after
% the change, and stays near 1 before it
c = model(); n = 10000;
w_true = [repmat(c.w, 1, n/2), repmat(2*pi*1.6, 1, n/2)];
rng(0); [Y, x0] = synthesize(c, n, w_true);
[~, ~, ~, ~, a] = run_ekf(c, Y, x0, [], 1, 0.5, 0, @ecg_den_ekf_smoother);
before = mean(a(1, c.fs + 1 : n/2));
after = mean(a(1, n/2 + 1 : n/2 + 2*c.fs));
tc.verifyLessThan(abs(before - 1), 0.2);
tc.verifyGreaterThan(after, 5);
end

function test_ekf_smoother_whiteness_leaves_the_estimates_unchanged(tc)
% The four estimates and the R adaptation are bitwise those of the 2006
% code (inline copy below; its phase distance is the wrapped one of the
% current model), without and with forgetting and R adaptation
c = model(); n = 2000;
rng(1); [Y, x0] = synthesize(c, n, []);
settings = {{[], 1}, {2, 0.95}};
for s = 1 : numel(settings)
    [tau, gamma] = settings{s}{:};
    new = cell(1, 5); old = cell(1, 5);
    [new{:}] = run_ekf(c, Y, x0, tau, gamma, 0.5, 0.5, @ecg_den_ekf_smoother);
    [old{:}] = run_ekf(c, Y, x0, tau, gamma, 0.5, 0.5, @ecg_den_ekf_smoother_2006);
    for k = 1 : 4
        tc.verifyTrue(isequal(new{k}, old{k}), sprintf('output %d, setting %d', k, s));
    end
    tc.verifyFalse(isequal(new{5}, old{5}));
end
end

function test_ekf_smoother_kernel_across_the_phase_wrap(tc)
% A kernel centered at pi - 0.05 rad (width 0.3 rad) straddles the beat
% boundary. With the ECG observation ignored (huge R) and a perfectly
% observed phase, the filtered amplitude integrates the model: it must be
% the Gaussian kernel of the wrapped phase distance, beat after beat. The
% 2006 rem(theta - theta_i, 2*pi) cut the kernel at the wrap, so z climbed
% by about the kernel amplitude (500 uV) at every beat.
fs = 500; w = 2*pi*1.0; n = 2500; % Hz, rad/s (60 bpm), samples (5 beats)
alpha = 500; b = 0.3; c = pi - 0.05; % uV, rad, rad
th = mod(w*(0 : n - 1)/fs, 2*pi) - pi; % rad, starts at -pi
ref = alpha*exp(-(mod(th - c + pi, 2*pi) - pi).^2/(2*b^2));
prm = [alpha b c];
tiny = 1e-12; % near-zero process noise (not zero: no warning)
Xhat = ecg_den_ekf_smoother([th; zeros(1, n)], [th(1); ref(1)], diag([1e-10 1e-10]), tiny*eye(5), ...
    diag([1e-10 1e12]), [prm w 0], [0 0], [prm w fs], 0, [], 1, 0);
z = Xhat(2, :);
beat = fs; % samples per beat
tc.verifyLessThan(max(abs(z(1 : beat : end) - ref(1))), 1e-6*alpha); % no drift from beat to beat
tc.verifyLessThan(max(abs(z - ref)), 0.02*alpha); % Euler integration error of the model
end

function c = model()
c.fs = 500; % Hz
c.w = 2*pi*1.2; % angular heart rate (rad/s)
% Kernel amplitudes (uV), widths (rad) and centers (rad) of a P-QRS-T beat
c.prm = [100 -150 1000 -200 300, 0.2 0.05 0.04 0.05 0.4, -1.2 -0.15 0 0.15 1.5];
% Process noise: 5 % of the amplitudes and widths, 0.02 rad on the
% centers, 5 % on w, 1 uV on eta
c.Q = diag([(0.05*c.prm(1 : 10)).^2, 0.02^2*ones(1, 5), (0.05*c.w)^2, 1]);
c.R = diag([0.02^2, 20^2]); % phase (rad^2) and ECG (uV^2) observation noise
end

function [Y, x0] = synthesize(c, n, w_true)
% Phase and ECG drawn from the filter's own model with the process noise Q
% and the observation noise R; w_true (rad/s per sample) replaces the mean
% angular heart rate of the data
dt = 1/c.fs; nk = 5;
wn = [c.prm, c.w, 0] + randn(n, 3*nk + 2).*sqrt(diag(c.Q))';
if ~isempty(w_true)
    wn(:, 3*nk + 1) = wn(:, 3*nk + 1) + (w_true(:) - c.w);
end
th = zeros(1, n); z = zeros(1, n); th(1) = -pi;
for k = 1 : n - 1
    p = wn(k, :);
    al = p(1 : nk); b = p(nk + 1 : 2*nk); t = p(2*nk + 1 : 3*nk); wk = p(3*nk + 1); eta = p(3*nk + 2);
    th(k + 1) = th(k) + wk*dt;
    if th(k + 1) > pi
        th(k + 1) = th(k + 1) - 2*pi;
    end
    d = mod(th(k + 1) - t + pi, 2*pi) - pi; % wrapped phase distance, as in the filter
    z(k + 1) = z(k) - dt*sum(wk*al./b.^2.*d.*exp(-d.^2./(2*b.^2))) + eta;
end
y1 = mod(th + sqrt(c.R(1, 1))*randn(1, n) + pi, 2*pi) - pi;
y2 = z + sqrt(c.R(2, 2))*randn(1, n);
Y = [y1; y2];
x0 = [th(1); z(1)];
end

function varargout = run_ekf(c, Y, x0, tau, gamma, innov_wlen_s, r_adapt_wlen_s, f)
varargout = cell(1, 5);
[varargout{:}] = f(Y, x0, diag(diag(c.R)), c.Q, c.R, [c.prm c.w 0]', [0 0]', [c.prm c.w c.fs], innov_wlen_s, tau, gamma, r_adapt_wlen_s);
end

function [Xhat,Phat,X,PSmoothed,a] = ecg_den_ekf_smoother_2006(Y,X0,P0,Q,R0,Wmean,Vmean,Inits,innov_wlen_s,tau,gamma,r_adapt_wlen_s)
% The algorithm before item 146 (only its whiteness measure differs), to
% check the estimates
StateProp(Inits);
Linearization(Inits);
Samples = length(Y);
L = length(X0);
Pminus = P0;
Xminus = X0;
Xbar = zeros(L,Samples);
Pbar = zeros(L,L,Samples);
Xhat = zeros(L,Samples);
Phat = zeros(L,L,Samples);
fs = Inits(end);
dt = 1/fs;
VarWinlen1 = ceil(innov_wlen_s*fs);
VarWinlen2 = ceil(r_adapt_wlen_s*fs);
mem2 = zeros(size(Y,1),VarWinlen2) + R0(2,2);
mem1 = ones(size(Y,1),VarWinlen1);
a = zeros(L,Samples);
if(~isempty(tau))
    alpha = exp(-dt/tau);
else
    alpha = 1;
end
R = R0;
for k = 1 : Samples
    if(abs(Xminus(1)-Y(1,k))>pi)
        Xminus(1) = Y(1,k);
    end
    Xbar(:,k) = Xminus';
    Pbar(:,:,k) = Pminus';
    XX = Xminus;
    PP = Pminus;
    for jj = 1 : size(Y,1)
        Yminus = ObservationProp(XX,Vmean);
        YY = Yminus(jj);
        [CC,GG] = Linearization(XX,Wmean,1);
        C = CC(jj,:);
        G = GG(jj,:);
        K = PP*C'/(C*PP*C' + alpha*G*R(jj,jj)*G');
        PP   = ( (eye(L)-K*C)*PP*(eye(L)-K*C)' + K*G*R(jj,jj)*G'*K' )/alpha;
        XX = XX + K*(Y(jj,k)-YY);
    end
    inovk = Y(:,k)-Yminus;
    Yk = C*Pminus*C'+G*R*G';
    mem1 = [inovk.^2/Yk , mem1(:,1:end-1)];
    mem2 = [inovk.^2 , mem2(:,1:end-1)];
    a(:,k) = mean(mem1,2);
    R(2,2) = gamma*R(2,2) + (1-gamma)*mean(mem2(2,:));
    Xplus = XX;
    Pplus = (PP + PP')/2;
    Xminus = StateProp(Xplus,Wmean);
    [A,F] = Linearization(Xplus,Wmean,0);
    Pminus = A*Pplus*A' + F*Q*F';
    Xhat(:,k) = Xplus';
    Phat(:,:,k) = Pplus';
end
PSmoothed = zeros(size(Phat));
X = zeros(size(Xhat));
PSmoothed(:,:,Samples) = Phat(:,:,Samples);
X(:,Samples) = Xhat(:,Samples);
for k = Samples-1 : -1 : 1
    [A] = Linearization(Xhat(:,k),Wmean,0);
    S = Phat(:,:,k) * A' / Pbar(:,:,k+1);
    X(:,k) = Xhat(:,k) + S * (X(:,k+1) - Xbar(:,k+1));
    PSmoothed(:,:,k) = Phat(:,:,k) - S * (Pbar(:,:,k+1) - PSmoothed(:,:,k+1)) * S';
end
end

function xout = StateProp(x,Wmean) %#ok<INUSD>
persistent tetai alphai bi w dt;
if nargin==1
    L = (length(x)-2)/3;
    alphai = x(1:L);
    bi = x(L+1:2*L);
    tetai = x(2*L+1:3*L);
    w = x(3*L+1);
    fs = x(3*L+2);
    dt = 1/fs;
    return
end
xout(1,1) = x(1) + w*dt;
if(xout(1,1)>pi)
    xout(1,1) = xout(1,1) - 2*pi;
end
dtetai = mod(x(1) - tetai + pi, 2*pi) - pi; % at theta(k), as the current model (v5.1.0)
xout(2,1) = x(2) - dt*sum(w*alphai./(bi.^2).*dtetai.*exp(-dtetai.^2./(2*bi.^2)));
end

function y = ObservationProp(x,v)
y = zeros(2,1);
y(1) = x(1) + v(1);
y(2) = x(2) + v(2);
end

function [M,N] = Linearization(x,Wmean,flag) %#ok<INUSL>
persistent tetai alphai bi w dt L;
if nargin==1
    L = (length(x)-2)/3;
    alphai = x(1:L);
    bi = x(L+1:2*L);
    tetai = x(2*L+1:3*L);
    w = x(3*L+1);
    fs = x(3*L+2);
    dt = 1/fs;
    return
end
if flag==0
    dtetai = mod(x(1) - tetai + pi, 2*pi) - pi;
    M(1,1) = 1;
    M(1,2) = 0;
    M(2,1) = -dt*sum( w*alphai./(bi.^2).*(1 - dtetai.^2./bi.^2).*exp(-dtetai.^2./(2*bi.^2)) ) ;
    M(2,2) = 1 ;
    N(1,1:3*L) = 0;
    N(1,3*L+1) = dt;
    N(1,3*L+2) = 0;
    N(2,1:L) = -dt*w./(bi.^2).*dtetai .* exp(-dtetai.^2./(2*bi.^2));
    N(2,L+1:2*L) = 2*dt.*alphai.*w.*dtetai./bi.^3.*(1 - dtetai.^2./(2*bi.^2)).*exp(-dtetai.^2./(2*bi.^2));
    N(2,2*L+1:3*L) = dt*w*alphai./(bi.^2).*exp(-dtetai.^2./(2*bi.^2)) .* (1 - dtetai.^2./bi.^2);
    N(2,3*L+1) = -sum(dt*alphai.*dtetai./(bi.^2).*exp(-dtetai.^2./(2*bi.^2)));
    N(2,3*L+2) = 1;
else
    M = eye(2);
    N = eye(2);
end
end
