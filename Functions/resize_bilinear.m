function B = resize_bilinear(A, outSize)
%RESIZE_BILINEAR  Bilinear resampling of a (multi-channel) image, no toolbox.
%   B = RESIZE_BILINEAR(A, [H W]) maps pixel centres of the output onto the
%   input grid (half-pixel convention, as IMRESIZE without antialiasing) and
%   interpolates with INTERP2; values outside are taken from the edge.
%   The class of A is preserved (uint8 output is rounded and saturated).
cls = class(A); A = double(A);
[h, w, c] = size(A);
H = outSize(1); W = outSize(2);
x = ((1:W) - 0.5) * (w / W) + 0.5; y = ((1:H) - 0.5) * (h / H) + 0.5;
x = min(max(x, 1), w); y = min(max(y, 1), h);
[X, Y] = meshgrid(x, y);
B = zeros(H, W, c);
for k = 1:c
    B(:, :, k) = interp2(A(:, :, k), X, Y, 'linear');
end
if strcmp(cls, 'uint8'), B = uint8(round(B)); else, B = cast(B, cls); end
end
