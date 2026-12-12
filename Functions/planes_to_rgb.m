function I = planes_to_rgb(W)
%PLANES_TO_RGB  Display image of watermark bit planes (2x nearest-neighbour upsampling).
%   One plane -> grey image (0/255); three planes -> 8-colour RGB image.
I = uint8(255 * double(W));
if size(I, 3) == 1, I = repmat(I, [1 1 3]); end
I = I(kron(1:size(I,1), [1 1]), kron(1:size(I,2), [1 1]), :);
end
