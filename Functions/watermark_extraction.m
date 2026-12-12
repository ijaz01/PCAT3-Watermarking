function [What, info] = watermark_extraction(Hr, keyOrKS, P)
%WATERMARK_EXTRACTION  Blind minimum-distance STDM decoding + inverse RCWCP (Algorithms 4-5).
%   [WHAT, INFO] = WATERMARK_EXTRACTION(HR, KEY, P)
%   [WHAT, INFO] = WATERMARK_EXTRACTION(HR, KS, P)
%     HR    received image, uint8 RGB of size P.hostSize (resize beforehand
%           if an attack changed the size)
%     WHAT  logical P.grid x P.planes recovered watermark planes
%     INFO.margin  P.grid x P.planes decoding margins in [0, Delta/4]
%                  (distance to the decision boundary; 0 = ambiguous)
%     INFO.time    extraction time in seconds
%   Only the key and the public parameters are used: the scheme is blind.
%   KS may contain fields 'permOverride' or 'embedOverride' (used by
%   SECURITY_ANALYSIS to test partially wrong keys).

if nargin < 3, P = default_parameters(); end
if ~isa(Hr, 'uint8') || ndims(Hr) ~= 3 || ~isequal([size(Hr,1) size(Hr,2)], P.hostSize)
    error('watermark_extraction:input', 'Received image must be uint8 RGB of size %dx%d.', P.hostSize(1), P.hostSize(2));
end
if ischar(keyOrKS), KS = key_schedule(keyOrKS, P); else, KS = keyOrKS; end

t0 = tic;
Hd = double(Hr);
Y = P.lumaW(1)*Hd(:,:,1) + P.lumaW(2)*Hd(:,:,2) + P.lumaW(3)*Hd(:,:,3);
C = dct8_matrix(); bs = P.block; D = P.Delta; w = P.L / P.B; rw = 1/sqrt(w);
nbr = P.grid(1); nbc = P.grid(2);
Wt = false([P.grid P.planes]); margin = zeros([P.grid P.planes]);
for bu = 1:nbr
    rows = (bu-1)*bs + (1:bs);
    for bv = 1:nbc
        cols = (bv-1)*bs + (1:bs);
        k = (bu-1)*nbc + bv;
        X = C * Y(rows, cols) * C.';
        x = X(KS.omega); x = x(:);
        for j = 1:P.B
            r  = KS.sel(:, j, k);
            proj = rw * sum(KS.sgn(r, k) .* x(r));
            d  = D * KS.dith(j, k);
            e0 = abs(proj - d - D * round((proj - d) / D));                 % distance to coset 0
            e1 = abs(proj - d - D/2 - D * round((proj - d - D/2) / D));     % distance to coset 1
            Wt(bu, bv, j) = e1 < e0;
            margin(bu, bv, j) = abs(e0 - e1) / 2;
        end
    end
end
What = false(size(Wt));
for p = 1:P.planes
    What(:, :, p) = inverse_permutation(Wt(:, :, p), KS.perm{p});
    margin(:, :, p) = inverse_permutation(margin(:, :, p), KS.perm{p});
end
info.margin = margin;
info.time = toc(t0);
end
