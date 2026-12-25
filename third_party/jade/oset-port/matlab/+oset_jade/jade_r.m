function B = jade_r(X, m)
% jade_r - Blind separation of real signals with JADE (joint approximate diagonalization of eigenmatrices).
%
%   Estimates a separating matrix B such that the rows of S = B*X are as
%   statistically independent as possible, using fourth-order statistics
%   (the real-valued version of J.-F. Cardoso's JADE). The method assumes an
%   instantaneous linear mixture X = A*S of independent, non-Gaussian sources
%   (at most one Gaussian source) and proceeds in three steps:
%     1. Whitening: the mean is removed and X is projected onto its m
%        principal components, each scaled to unit variance. Any further
%        rotation keeps the components uncorrelated, so the remaining problem
%        is to find an orthogonal rotation.
%     2. Cumulant matrices: for whitened data, the fourth-order cumulant
%        tensor is summarized by its m(m+1)/2 "parallel slices" Q_ij
%        (images of an orthonormal basis of symmetric m x m matrices), which
%        are diagonal in the source coordinates.
%     3. Joint diagonalization: the rotation V that maximizes the sum of the
%        squared diagonal entries of all Q_ij (a contrast that approximates
%        the mutual information) is found by sweeps of Jacobi (Givens)
%        rotations with closed-form angles, until no angle exceeds
%        1e-6/sqrt(T).
%   The separating matrix is B = V'*W, with W the whitening matrix. Because
%   JADE works on the cumulant statistic rather than on the samples, its
%   memory grows as m^4, which limits it to a few tens of sources; for
%   multichannel ECG (e.g. fetal ECG extraction from abdominal leads) this is
%   ample.
%
% Syntax:
%   B = oset_jade.jade_r(X)
%   B = oset_jade.jade_r(X, m)
%   (or jade_r(...), the OSET function that calls it)
%
% Inputs:
%   X: (n x T) real data matrix, n sensors (channels) by T samples.
%   m: number of sources to extract (default n). Only the m most significant
%       principal components are used; m must not exceed n.
%
% Outputs:
%   B: (m x n) separating matrix; S = B*X are the estimated sources, with
%       unit variance. The rows of B are sorted so that the columns of the
%       mixing matrix pinv(B) have decreasing norm (most energetic
%       components first), and the first column of B is non-negative
%       (sign convention). This fixes the permutation and sign ambiguities
%       of ICA in a reproducible way.
%
% Notes:
%   - m > n raises the error 'jade_r:sources'.
%   - The covariance of X must have m non-zero eigenvalues; a rank-deficient
%     input (e.g. duplicated or zero channels) gives Inf/NaN in the
%     whitening step. Choose m no larger than the rank of X.
%   - Only real signals are supported; for complex mixtures use the JADE
%     package in third_party/jade (jade.m).
%   - The result is deterministic (no random initialization).
%
% Example:
%   % Separate two-channel mixtures of a sawtooth and a uniform noise
%   T = 5000; t = 0 : T-1; rng(1);
%   s = [mod(t, 97) / 97 - 0.5; rand(1, T) - 0.5];
%   x = [1 0.5; 0.3 1] * s;
%   B = jade_r(x);          % x: channels x samples
%   y = B * x;              % separated (unit-variance) sources
%
% Licence:
%   Third-party code. Author and copyright: Jean-Francois Cardoso
%   (jadeR.m, version 1.8, May 2005; released in the public domain since
%   version 1.3, and BSD-like licence of the JADE package, see
%   third_party/jade/jade.m and third_party/jade/oset-port/LICENSE).
%   Included in OSET with attribution and kept under that licence in
%   third_party/jade/oset-port/ (package oset_jade, called by the OSET
%   function jade_r); the original file is kept in third_party/jade/jadeR.m.
%
% References:
%   J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non Gaussian
%   signals," IEE Proceedings-F, vol. 140, no. 6, pp. 362-370, 1993.
%   J.-F. Cardoso, "High-order contrasts for independent component
%   analysis," Neural Computation, vol. 11, no. 1, pp. 157-192, 1999.
%
% Revision History:
%   1997-2005: jadeR, versions 1.0 to 1.8 (J.-F. Cardoso).
%   2026: Included in OSET as jade_r with an OSET help header; the legacy
%       name jadeR is a deprecated wrapper. Asking for more sources than
%       sensors is an error (it printed a message and returned without
%       assigning B); the algorithm is unchanged.
%   2026: moved from matlab/tools/bss/ica/ to third_party/jade/oset-port/
%       (package oset_jade, kept under its own licence); the code is
%       unchanged.
%
% Authors:
%   Jean-Francois Cardoso, 1997-2005
%   Reza Sameni, 2026: OSET integration and help
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

verbose	= 0 ;	% Set to 0 for quiet operation

% Finding the number of sources
[n,T]	= size(X);
if nargin==1, m=n ; end; 	% Number of sources defaults to # of sensors
if m>n ,    error('jade_r:sources', 'jade -> Do not ask more sources than sensors here!!!'), end
if verbose, fprintf('jade -> Looking for %d sources\n',m); end ;

% Mean removal
if verbose, fprintf('jade -> Removing the mean value\n'); end
X	= X - mean(X')' * ones(1,T);

% Whitening and projection onto the m-dimensional signal subspace
if verbose, fprintf('jade -> Whitening the data\n'); end

[U,D]     = eig((X*X')/T) ; % Eigenbasis of the sample covariance matrix
[Ds,k]    = sort(diag(D)) ; % Sort by increasing variance
PCs       = n:-1:n-m+1    ; % The m most significant principal components, by decreasing variance

B         = U(:,k(PCs))'    ; % At this stage, B does the PCA on m components

scales    = sqrt(Ds(PCs)) ; % The scales of the principal components .
B         = diag(1./scales)*B  ; % Now, B does PCA followed by a rescaling = sphering

X         = B*X;  % B is a whitening matrix and X is white

clear U D Ds k PCs scales ;

% Estimation of the fourth-order cumulant matrices. After whitening, only a
% rotation remains to be found; independence is measured by the diagonality of
% these matrices.
if verbose, fprintf('jade -> Estimating cumulant matrices\n'); end

% Work on T x m data so that the products below are column operations
X = X';

dimsymm 	= (m*(m+1))/2;	% Dim. of the space of real symm matrices
nbcm 		= dimsymm  ; 	% number of cumulant matrices
CM 		= zeros(m,m*nbcm);  % Storage for cumulant matrices
R 		= eye(m);  	% Covariance of the whitened data
Uns		= ones(1,m);    % for convenience

% Symmetry trick: only the m(m+1)/2 slices Q_ij with j <= i are stored, the
% off-diagonal ones scaled by sqrt(2) (section 4.2 of the Neural Comp paper).
Range     = 1:m ; % will index the columns of CM where to store the cum. mats.

for im = 1:m
  Xim = X(:,im) ;
  Xijm= Xim.*Xim ;
  % Diagonal slice Q_ii = E{x_i^2 x x'} - R - 2 r_i r_i'. The -R term can be
  % removed: it does not affect the joint diagonalization criterion.
  Qij           = ((Xijm(:,Uns).*X)' * X)/T - R - 2 * R(:,im)*R(:,im)' ;
  CM(:,Range)	= Qij ;
  Range         = Range  + m ;
  for jm = 1:im-1
    % Off-diagonal slice, scaled by sqrt(2) for an orthonormal basis
    Xijm        = Xim.*X(:,jm) ;
    Qij         = sqrt(2) *(((Xijm(:,Uns).*X)' * X)/T - R(:,im)*R(:,jm)' - R(:,jm)*R(:,im)') ;
    CM(:,Range)	= Qij ;
    Range       = Range  + m ;
  end ;
end;
% Now nbcm = m(m+1)/2 cumulant matrices are stored side by side in an m x m*nbcm array.

% Joint diagonalization of the cumulant matrices

% Start from the identity rotation
V	= eye(m) ; % Initial rotation

% Initial value of the contrast: sum of squared diagonal entries (On) and
% of squared off-diagonal entries (Off); used only for progress tracking
On      = 0 ;
Range   = 1:m ;
for im = 1:nbcm,
  Diag  = diag(CM(:,Range)) ;
  On    = On + sum(Diag.*Diag) ;
  Range = Range + m ;
end
Off = sum(sum(CM.*CM)) - On ;

seuil	= 1.0e-6 / sqrt(T) ; % A statistically scaled threshold on `small' angles
encore	= 1;
sweep	= 0; % sweep number
updates = 0; % Total number of rotations

% Jacobi sweeps over all pairs (p, q) until every rotation angle is small
if verbose, fprintf('jade -> Contrast optimization by joint diagonalization\n'); end

while encore, encore=0;

  if verbose, fprintf('jade -> Sweep #%3d',sweep); end
  sweep = sweep+1;
  upds  = 0 ;

  for p=1:m-1,
    for q=p+1:m,

      Ip = p:m:m*nbcm ;
      Iq = q:m:m*nbcm ;

      % Closed-form Givens angle that maximizes the diagonal energy of the
      % (p, q) entries jointly over all cumulant matrices
      g	    = [ CM(p,Ip)-CM(q,Iq) ; CM(p,Iq)+CM(q,Ip) ];
      gg    = g*g';
      ton   = gg(1,1)-gg(2,2);
      toff  = gg(1,2)+gg(2,1);
      theta = 0.5*atan2( toff , ton+sqrt(ton*ton+toff*toff) );
      Gain  = (sqrt(ton*ton+toff*toff) - ton) / 4 ;

      % Apply the rotation to V and to the cumulant matrices (rows and columns)
      if abs(theta) > seuil,
	encore  = 1 ;
	upds    = upds    + 1;
	c	= cos(theta);
	s	= sin(theta);
	G	= [ c -s ; s c ] ;

	pair 		= [p;q] ;
	V(:,pair) 	= V(:,pair)*G ;
	CM(pair,:)	= G' * CM(pair,:) ;
	CM(:,[Ip Iq]) 	= [ c*CM(:,Ip)+s*CM(:,Iq) -s*CM(:,Ip)+c*CM(:,Iq) ] ;

	On   = On  + Gain;
	Off  = Off - Gain;
      end
    end
  end
  if verbose, fprintf(' completed in %d rotations\n',upds); end
  updates = updates + upds ;

end
if verbose, fprintf('jade -> Total of %d Givens rotations\n',updates); end

% Separating matrix: whitening followed by the rotation
B	= V'*B ;

% Permute the rows of B to get the most energetic components first. The
% separated signals have unit variance, so the energy is read from the norm of
% the columns of the mixing matrix A = pinv(B).

if verbose, fprintf('jade -> Sorting the components\n'); end
A           = pinv(B) ;
[~,keys]    = sort(sum(A.*A)) ;
B           = B(keys,:)       ;
B           = B(m:-1:1,:)     ; % Decreasing norm

% Signs are fixed by forcing the first column of B to have non-negative entries.
if verbose, fprintf('jade -> Fixing the signs\n'); end
b	= B(:,1) ;
signs	= sign(sign(b)+0.1) ; % Maps a zero entry to +1
B	= diag(signs)*B ;
