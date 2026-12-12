function [L, hist, bound] = lyapunov_exponents(epsv, n, ntrans, x0)
%LYAPUNOV_EXPONENTS  Lyapunov spectrum of PCAT3 by the QR (Benettin) method.
%   [L, HIST, BOUND] = LYAPUNOV_EXPONENTS(EPS, N, NTRANS, X0)
%     L      3x1 exponents, descending (per iteration, natural log)
%     HIST   running estimates at 200 checkpoints (convergence plots)
%     BOUND  struct with the proven bounds of Corollary 1 (valid for eps < eps0):
%            .lower = log(lambda2 - sqrt(2)*eps*c*lambda1), .upper = log(lambda1*(1+eps*c)),
%            .eps0 = 9*(lambda2-1)/(sqrt(6)*lambda1), .valid = eps < eps0
%   Defaults: N = 1e5, NTRANS = 1000, X0 = [0.3141592653; 0.2718281828; 0.5772156649].
if nargin < 2 || isempty(n), n = 1e5; end
if nargin < 3 || isempty(ntrans), ntrans = 1000; end
if nargin < 4 || isempty(x0), x0 = [0.3141592653; 0.2718281828; 0.5772156649]; end
x = x0(:);
for k = 1:ntrans, x = chaotic_system('step', x, epsv); end
Q = eye(3); S = zeros(3,1); nh = 200; idx = round(linspace(1, n, nh)); hist = zeros(nh, 3); ih = 1;
for k = 1:n
    J = chaotic_system('jacobian', x, epsv);
    x = chaotic_system('step', x, epsv);
    [Q, R] = qr(J*Q);
    S = S + log(abs(diag(R)));
    if ih <= nh && k == idx(ih), hist(ih, :) = sort(S/k, 'descend').'; ih = ih + 1; end
end
L = sort(S/n, 'descend');
lam = 4*cos((1:3)*pi/7).^2; c = sqrt(3)/9;
bound.eps0  = 9*(lam(2) - 1)/(sqrt(6)*lam(1));
bound.valid = epsv < bound.eps0;
bound.lower = log(max(lam(2) - sqrt(2)*epsv*c*lam(1), realmin));
bound.upper = log(lam(1)*(1 + epsv*c));
end
