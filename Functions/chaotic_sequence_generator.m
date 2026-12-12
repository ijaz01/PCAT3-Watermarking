function [g, info] = chaotic_sequence_generator(key, label, n, P)
%CHAOTIC_SEQUENCE_GENERATOR  Keyed PCAT3 stream g_1..g_n in [0,1) (Algorithm 1).
%   [G, INFO] = CHAOTIC_SEQUENCE_GENERATOR(KEY, LABEL, N, P)
%     KEY    secret key, character row vector (8-bit characters)
%     LABEL  instance label, e.g. 'perm|p=1' or 'embed' (domain separation)
%     N      number of samples
%     P      parameters (DEFAULT_PARAMETERS)
%   G is an N x 1 double vector; INFO holds x0, eps and the digest.
%
%   Key derivation (Definition 2): h = SHA256(KEY | '|' | LABEL) is split
%   into four 64-bit words; the top 52 bits of words 1..3 give
%   x0_i = (k_i + 1/2)/2^52, and word 4 gives eps in P.epsRange. After
%   P.nTransient iterations, every P.tau-th iterate contributes its three
%   coordinates (x1, x2, x3), in that order.

if nargin < 4, P = default_parameters(); end
if ~ischar(key) || isempty(key), error('chaotic_sequence_generator:key', 'KEY must be a non-empty char row.'); end
if ~ischar(label), error('chaotic_sequence_generator:label', 'LABEL must be char.'); end
if ~isscalar(n) || n < 0 || n ~= floor(n), error('chaotic_sequence_generator:n', 'N must be a non-negative integer.'); end

h = sha256_hex([key '|' label]);
k = zeros(4,1);
for i = 1:4
    k(i) = hex2dec(h(16*(i-1)+1 : 16*(i-1)+13));     % top 52 bits of word i (exact in double)
end
x = (k(1:3) + 0.5) / 2^52;
e = P.epsRange(1) + (P.epsRange(2) - P.epsRange(1)) * k(4) / 2^52;
info = struct('digest', h, 'x0', x, 'eps', e);

% ablation only: alternative generators seeded from the same digest
if isfield(P, 'generator') && ~strcmp(P.generator, 'pcat3')
    g = zeros(n, 1);
    switch P.generator
        case 'logistic'          % x' = 3.99 x (1 - x), same seeding and transient
            z = x(1);
            for it = 1:P.nTransient, z = 3.99*z*(1 - z); end
            for i = 1:n, z = 3.99*z*(1 - z); g(i) = z; end
        case 'rand'              % platform Mersenne Twister seeded from the digest
            set_seed(mod(k(1), 2^31 - 1));
            g = rand(n, 1);
        otherwise
            error('chaotic_sequence_generator:gen', 'Unknown generator "%s".', P.generator);
    end
    return
end
% transient
for it = 1:P.nTransient
    x = step(x, e);
end
% sampling
g = zeros(n, 1); c = 0;
while c < n
    for it = 1:P.tau
        x = step(x, e);
    end
    m = min(3, n - c);
    g(c+1:c+m) = x(1:m);
    c = c + m;
end
end

function y = step(x, e)
% identical operation sequence to CHAOTIC_SYSTEM('step', ...); inlined for speed
p1 = x(1)*(1 - x(1)); p1 = p1*p1;
p2 = x(2)*(1 - x(2)); p2 = p2*p2;
n1 = x(1);
n2 = x(2) + e*p1;
n3 = x(3) + e*p2;
y1 = 2*n1 - n2;        y1 = y1 - floor(y1); if y1 == 1, y1 = 0; end
y2 = -n1 + 2*n2 - n3;  y2 = y2 - floor(y2); if y2 == 1, y2 = 0; end
y3 = -n2 + n3;         y3 = y3 - floor(y3); if y3 == 1, y3 = 0; end
y = [y1; y2; y3];
end
