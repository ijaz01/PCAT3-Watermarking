function [Hw, info] = watermark_embedding(H, W, keyOrKS, P)
%WATERMARK_EMBEDDING  Blind STDM-QIM embedding of permuted MSB planes (Algorithm 3).
%   [HW, INFO] = WATERMARK_EMBEDDING(H, W, KEY, P)
%   [HW, INFO] = WATERMARK_EMBEDDING(H, W, KS, P)   (precomputed KEY_SCHEDULE)
%     H   host, uint8 RGB, size P.hostSize
%     W   logical P.grid x P.planes watermark planes (WATERMARK_PREPROCESSING)
%     HW  watermarked host, uint8 RGB
%     INFO.clipped   number of RGB samples clipped to [0,255]
%     INFO.time      embedding time in seconds (excluding the key schedule if KS given)
%
%   Steps (Definitions 3-5): permute each plane with its RCWCP; compute luma
%   Y = 0.299R + 0.587G + 0.114B; for every 8x8 block k (row-major) take the
%   L mid-band DCT coefficients x_k, and for j = 1..B quantise the projection
%   on u_{k,j} to the coset Delta*Z + d_{k,j} + b*Delta/2; add the luma
%   change dY to R, G and B; round and clip.

if nargin < 4, P = default_parameters(); end
validate_host(H, P);
if ~islogical(W) || ~isequal([size(W,1) size(W,2) size(W,3)], [P.grid P.planes])
    error('watermark_embedding:W', 'W must be a logical %dx%dx%d array.', P.grid(1), P.grid(2), P.planes);
end
if ischar(keyOrKS), KS = key_schedule(keyOrKS, P); else, KS = keyOrKS; end

t0 = tic;
% 1. permute the watermark planes
Wt = false(size(W));
for p = 1:P.planes
    Wt(:, :, p) = apply_permutation(W(:, :, p), KS.perm{p});
end
% 2. luma and block STDM
Hd = double(H);
Y = P.lumaW(1)*Hd(:,:,1) + P.lumaW(2)*Hd(:,:,2) + P.lumaW(3)*Hd(:,:,3);
dY = zeros(size(Y));
C = dct8_matrix(); bs = P.block; D = P.Delta; w = P.L / P.B; rw = 1/sqrt(w);
nbr = P.grid(1); nbc = P.grid(2);
for bu = 1:nbr
    rows = (bu-1)*bs + (1:bs);
    for bv = 1:nbc
        cols = (bv-1)*bs + (1:bs);
        k = (bu-1)*nbc + bv;
        X = C * Y(rows, cols) * C.';
        x = X(KS.omega);  x = x(:);
        x0 = x;
        for j = 1:P.B
            r  = KS.sel(:, j, k);
            sg = KS.sgn(r, k);
            proj = rw * sum(sg .* x(r));
            s = D * KS.dith(j, k) + double(Wt(bu, bv, j)) * D / 2;
            q = D * round((proj - s) / D) + s;
            x(r) = x(r) + (q - proj) * rw * sg;
        end
        X(KS.omega) = X(KS.omega) + (x - x0).';   % only the Omega positions change
        dY(rows, cols) = C.' * (X - C * Y(rows, cols) * C.') * C;
    end
end
% 3. back to RGB, round, clip
Hn = Hd + repmat(dY, [1 1 3]);
Hr = round(Hn);
info.clipped = sum(Hr(:) < 0 | Hr(:) > 255);
Hw = uint8(min(max(Hr, 0), 255));
info.time = toc(t0);
end

function validate_host(H, P)
if ~isa(H, 'uint8') || ndims(H) ~= 3 || size(H, 3) ~= 3
    error('watermark_embedding:host', 'Host must be a uint8 RGB image.');
end
if ~isequal([size(H,1) size(H,2)], P.hostSize)
    error('watermark_embedding:hostsize', 'Host must be %dx%d.', P.hostSize(1), P.hostSize(2));
end
end
