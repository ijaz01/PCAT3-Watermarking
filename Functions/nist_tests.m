function T = nist_tests(b)
%NIST_TESTS  Eight statistical tests of NIST SP 800-22 rev. 1a (own implementation).
%   T = NIST_TESTS(B) for a 0/1 vector B (n >= 1e6 recommended) returns a
%   struct array with fields name, p (p-value(s)) and pass (all p >= 0.01).
%   Tests: frequency (monobit), block frequency (M = 128), runs, longest run
%   of ones (M = 10^4), discrete Fourier transform, approximate entropy
%   (m = 10), serial (m = 16), cumulative sums (forward and backward).
%   This is NOT the NIST reference suite; passing these tests is evidence of
%   statistical regularity only, not of cryptographic security.
b = double(b(:)); n = numel(b); X = 2*b - 1;
T = struct('name', {}, 'p', {}, 'pass', {});
igamc = @(a, x) gammainc(x, a, 'upper');

% 1 frequency
p = erfc(abs(sum(X))/sqrt(n)/sqrt(2)); T(end+1) = mk('Frequency', p);
% 2 block frequency
M = 128; N = floor(n/M); pi_ = mean(reshape(b(1:N*M), M, N), 1);
chi = 4*M*sum((pi_ - 0.5).^2); T(end+1) = mk('BlockFrequency', igamc(N/2, chi/2));
% 3 runs
pp = mean(b);
if abs(pp - 0.5) >= 2/sqrt(n)
    p = 0;
else
    V = 1 + sum(b(1:end-1) ~= b(2:end));
    p = erfc(abs(V - 2*n*pp*(1-pp)) / (2*sqrt(2*n)*pp*(1-pp)));
end
T(end+1) = mk('Runs', p);
% 4 longest run of ones, M = 10^4 (n >= 750000)
M = 10000; N = floor(n/M); v = zeros(1, 7);
for i = 1:N
    blk = b((i-1)*M+1 : i*M);
    d = diff([0; blk; 0]); st = find(d == 1); en = find(d == -1);
    lr = 0; if ~isempty(st), lr = max(en - st); end
    cls = min(max(lr, 10), 16) - 9; v(cls) = v(cls) + 1;
end
pr = [0.0882 0.2092 0.2483 0.1933 0.1208 0.0675 0.0727];
chi = sum((v - N*pr).^2 ./ (N*pr)); T(end+1) = mk('LongestRun', igamc(3, chi/2));
% 5 DFT
S = abs(fft(X)); S = S(1:floor(n/2));
Th = sqrt(log(1/0.05)*n); N0 = 0.95*n/2; N1 = sum(S < Th);
d = (N1 - N0)/sqrt(n*0.95*0.05/4); T(end+1) = mk('FFT', erfc(abs(d)/sqrt(2)));
% 6 approximate entropy, m = 10
m = 10; ap = phi(b, m) - phi(b, m+1); chi = 2*n*(log(2) - ap);
T(end+1) = mk('ApproximateEntropy', igamc(2^(m-1), chi/2));
% 7 serial, m = 16
m = 16; ps = psi2(b, m); ps1 = psi2(b, m-1); ps2 = psi2(b, m-2);
d1 = ps - ps1; d2 = ps - 2*ps1 + ps2;
T(end+1) = mk('Serial', [igamc(2^(m-2), d1/2), igamc(2^(m-3), d2/2)]);
% 8 cumulative sums
T(end+1) = mk('CumulativeSums', [cusum(X), cusum(flipud(X))]);
end

function s = mk(name, p)
s = struct('name', name, 'p', p, 'pass', all(p >= 0.01));
end

function c = pattern_counts(b, m)
n = numel(b); e = [b; b(1:m-1)]; v = zeros(n, 1);
for j = 1:m, v = 2*v + e(j:j+n-1); end
c = accumarray(v + 1, 1, [2^m 1]);
end

function f = phi(b, m)
c = pattern_counts(b, m) / numel(b); c = c(c > 0); f = sum(c .* log(c));
end

function s = psi2(b, m)
if m <= 0, s = 0; return; end
n = numel(b); c = pattern_counts(b, m); s = (2^m/n)*sum(c.^2) - n;
end

function p = cusum(X)
n = numel(X); z = max(abs(cumsum(X))); Phi = @(x) 0.5*erfc(-x/sqrt(2));
k1 = ceil((-n/z + 1)/4):floor((n/z - 1)/4);
k2 = ceil((-n/z - 3)/4):floor((n/z - 1)/4);
p = 1 - sum(Phi((4*k1+1)*z/sqrt(n)) - Phi((4*k1-1)*z/sqrt(n))) ...
      + sum(Phi((4*k2+3)*z/sqrt(n)) - Phi((4*k2+1)*z/sqrt(n)));
end
