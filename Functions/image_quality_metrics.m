function Q = image_quality_metrics(A, B, varargin)
%IMAGE_QUALITY_METRICS  Host-image fidelity and watermark-recovery metrics.
%   Q = IMAGE_QUALITY_METRICS(H, HW)          host vs watermarked (uint8 RGB):
%       Q.mse    mean squared error over all R,G,B samples, 0..255 scale
%       Q.psnr   10 log10(255^2 / mse) in dB (Inf if mse = 0)
%       Q.psnrC  per-channel PSNR (1x3)
%       Q.ssim   mean of per-channel SSIM (Wang et al. 2004; 11x11 Gaussian
%                window, sigma 1.5, K1 = 0.01, K2 = 0.03, L = 255, 'valid')
%   Q = IMAGE_QUALITY_METRICS(W, WHAT, 'bits') for logical watermark planes:
%       Q.ber    fraction of wrong bits over all planes
%       Q.nc     normalised correlation sum(w.*what)/sqrt(sum(w.^2) sum(what.^2))
%                with w in {0,1} (the definition used in the comparison papers)
%       Q.ncBipolar  same with w mapped to {-1,+1}
%       Q.berPlane   per-plane BER
%   Host metrics compare the host with the watermarked image; watermark
%   metrics compare the embedded bit planes with the recovered ones.

if nargin > 2 && strcmpi(varargin{1}, 'bits')
    if ~isequal(size(A), size(B)), error('image_quality_metrics:size', 'Bit arrays differ in size.'); end
    a = double(A(:)); b = double(B(:));
    Q.ber = mean(a ~= b);
    Q.nc  = sum(a .* b) / max(sqrt(sum(a.^2) * sum(b.^2)), eps);
    ab = 2*a - 1; bb = 2*b - 1;
    Q.ncBipolar = sum(ab .* bb) / numel(ab);
    Q.berPlane = zeros(1, size(A, 3));
    for p = 1:size(A, 3)
        Q.berPlane(p) = mean(reshape(A(:,:,p) ~= B(:,:,p), [], 1));
    end
    return
end
if ~isequal(size(A), size(B)), error('image_quality_metrics:size', 'Images differ in size.'); end
a = double(A); b = double(B);
Q.mse = mean((a(:) - b(:)).^2);
Q.psnr = 10*log10(255^2 / Q.mse);
Q.psnrC = zeros(1, size(a, 3)); s = zeros(1, size(a, 3));
for c = 1:size(a, 3)
    e = a(:,:,c) - b(:,:,c);
    Q.psnrC(c) = 10*log10(255^2 / mean(e(:).^2));
    s(c) = ssim_channel(a(:,:,c), b(:,:,c));
end
Q.ssim = mean(s);
end

function s = ssim_channel(x, y)
K1 = 0.01; K2 = 0.03; L = 255; C1 = (K1*L)^2; C2 = (K2*L)^2;
[u, v] = meshgrid(-5:5); w = exp(-(u.^2 + v.^2) / (2*1.5^2)); w = w / sum(w(:));
mx = conv2(x, w, 'valid'); my = conv2(y, w, 'valid');
sxx = conv2(x.^2, w, 'valid') - mx.^2;
syy = conv2(y.^2, w, 'valid') - my.^2;
sxy = conv2(x.*y, w, 'valid') - mx.*my;
m = ((2*mx.*my + C1) .* (2*sxy + C2)) ./ ((mx.^2 + my.^2 + C1) .* (sxx + syy + C2));
s = mean(m(:));
end
