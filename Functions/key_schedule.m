function KS = key_schedule(key, P)
%KEY_SCHEDULE  All key-dependent material of the scheme, derived once per key.
%   KS = KEY_SCHEDULE(KEY, P) returns
%     KS.perm{p}   destination maps of the R-round RCWCP for plane p
%                  (label 'perm|p=<p>')
%     KS.sel       (L/B) x B x nb indices into Omega: support of u_{k,j}
%     KS.sgn       L x nb signs (+1/-1) for the Omega positions of block k
%     KS.dith      B x nb dithers in [0,1) (multiplied by Delta at use)
%     KS.omega     linear indices (8x8, column-major) of the Omega positions
%   Blocks are numbered k = (bu-1)*nbc + bv (row-major over block rows bu,
%   block columns bv). The per-block stream (label 'embed') is consumed as
%   [L ordering values, L sign values, B dither values] per block.
%   Embedding and extraction both call this function, so they use identical
%   material (Proposition 4 for cross-platform identity).

if nargin < 2, P = default_parameters(); end
% session cache: the schedule depends only on the key and these parameters
persistent cache
if isempty(cache), cache = containers.Map(); end
ck = sprintf('%s#%s#%d#%d#%s#%s#%d#%d', sha256_hex(key), mat2str(P.grid), P.rounds, P.B, ...
    mat2str(P.zigzagRange), mat2str(P.epsRange, 17), P.nTransient, P.tau);
ck = sprintf('%s#%d', ck, P.planes);
if isfield(P, 'generator'), ck = [ck '#' P.generator]; end
if isKey(cache, ck), KS = cache(ck); return; end
m1 = P.grid(1); m2 = P.grid(2); nb = m1*m2; L = P.L; B = P.B; w = L/B;

KS.perm = cell(1, P.planes);
for p = 1:P.planes
    KS.perm{p} = generate_permutation(key, sprintf('perm|p=%d', p), m1, m2, P.rounds, P);
end

g = chaotic_sequence_generator(key, 'embed', nb*(2*L + B), P);
G = reshape(g, 2*L + B, nb);
KS.sel  = zeros(w, B, nb);
KS.sgn  = ones(L, nb);
KS.dith = G(2*L+1:2*L+B, :);
for k = 1:nb
    [~, ord] = sort(G(1:L, k));          % stable sort: ties broken by index
    KS.sel(:, :, k) = reshape(ord, w, B);
end
KS.sgn(G(L+1:2*L, :) < 0.5) = -1;
zz = zigzag8();
KS.omega = zz(P.zigzagRange);
KS.key_digest = sha256_hex(key);         % for logging only (no secret material)
cache(ck) = KS;
end
