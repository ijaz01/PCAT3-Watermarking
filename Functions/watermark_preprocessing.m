function [W, logoSmall] = watermark_preprocessing(logo, P)
%WATERMARK_PREPROCESSING  Logo -> MSB bit planes on the watermark grid (Definition 4).
%   [W, LOGOSMALL] = WATERMARK_PREPROCESSING(LOGO, P)
%     LOGO  RGB (or grey) uint8 image of any size
%     W     P.grid(1) x P.grid(2) x P.planes logical array. For P.payload
%           'msb3', W(:,:,p) is the most significant bit of channel p of the
%           reduced logo; for 'luma1', W is the single plane luma >= 128
%     LOGOSMALL  the reduced uint8 logo (P.grid size)
%   If the logo size is an integer multiple f of the grid, the reduction is
%   an f x f box average followed by rounding (as in Definition 4 for the
%   128x128 QAU logo, f = 2). Otherwise bilinear resampling is used.

if nargin < 2, P = default_parameters(); end
if ~isa(logo, 'uint8'), error('watermark_preprocessing:type', 'LOGO must be uint8.'); end
if size(logo, 3) == 1, logo = repmat(logo, [1 1 3]); end
if size(logo, 3) ~= 3, error('watermark_preprocessing:channels', 'LOGO must be grey or RGB.'); end
m = P.grid; [h, w, ~] = size(logo);
L = double(logo);
f = h / m(1);
if f == round(f) && w / m(2) == f
    S = zeros(m(1), m(2), 3);
    for c = 1:3
        A = reshape(L(:, :, c), f, m(1), f, m(2));
        S(:, :, c) = squeeze(sum(sum(A, 1), 3)) / f^2;
    end
else
    S = resize_bilinear(L, m);
end
logoSmall = uint8(round(min(max(S, 0), 255)));
switch P.payload
    case 'msb3'       % MSB of each colour channel (approved design)
        W = logoSmall(:, :, 1:3) >= 128;
    case 'luma1'      % one binary plane: BT.601 luma of the logo >= 128
        Yl = P.lumaW(1)*double(logoSmall(:,:,1)) + P.lumaW(2)*double(logoSmall(:,:,2)) + P.lumaW(3)*double(logoSmall(:,:,3));
        W = Yl >= 128;
    otherwise
        error('watermark_preprocessing:payload', 'Unknown payload "%s".', P.payload);
end
end
