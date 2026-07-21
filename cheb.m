%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CHEB.M
% Computes the Chebyshev differentiation matrix and collocation points onthe interval [-1,1].
% Input:
%   N - Number of Chebyshev collocation points
% Outputs:
%   D - Chebyshev differentiation matrix
%   x - Chebyshev collocation points
% Reference:
% Trefethen, L. N. (2000). Spectral Methods in MATLAB. SIAM.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [D,x] = cheb(N)
if N==0, D=0; x=1; return, end
% Chebyshev collocation points
x = cos(pi*(0:N)/N)';
% Scaling coefficients
c = [2; ones(N-1,1); 2].*(-1).^(0:N)';
% Difference matrix
X = repmat(x,1,N+1);
dX = X-X';
% Differentiation matrix
D = (c*(1./c)')./(dX+eye(N+1));
D = D - diag(sum(D'));
end