function [A, desc] = robustness_attacks(I, name, param, seed)
%ROBUSTNESS_ATTACKS  Image-processing attacks with explicit parameters (no toolbox).
%   [A, DESC] = ROBUSTNESS_ATTACKS(I, NAME, PARAM, SEED)
%     I      uint8 RGB image
%     NAME   attack name (see list below); PARAM its parameter
%     SEED   noise seed (default 1)
%   A has the size and class of I (attacks that change the size are mapped
%   back to the original size, as the extractor needs a full-size image).
%
%   'none'        -
%   'saltpepper'  density d: each sample set to 0 or 255 with prob. d (per channel)
%   'gaussian'    variance v on the [0,1] scale (IMNOISE convention): I + 255*sqrt(v)*N(0,1)
%   'speckle'     variance v: I + I.*n, n uniform with zero mean and variance v
%   'median'      window k (k x k median per channel, replicate border)
%   'gaussfilt'   sigma (kernel 2*ceil(2 sigma)+1, replicate border)
%   'average'     window k (k x k mean filter = blurring)
%   'jpeg'        quality factor Q (IMWRITE / IMREAD round trip)
%   'crop'        [fraction corner]: zero a square of the given area fraction in
%                 corner 1=top-left, 2=top-right, 3=bottom-left, 4=bottom-right
%   'rotate'      angle (deg, counter-clockwise, bilinear, same size, black fill)
%   'rotateback'  angle: rotate by +angle then by -angle 
%   'scale'       factor f: resize to f*size then back to the original size
%   'translate'   [dy dx] pixels, black fill
%   'brightness'  offset added to every sample
%   'contrast'    factor c: 128 + c*(I - 128)
%   'sharpen'     amount a: unsharp mask I + a*(I - gaussfilt(I, 1))
%   'combined'    JPEG Q=75, then Gaussian noise v=0.0005, then 3x3 median

if nargin < 4, seed = 1; end
if nargin < 3, param = []; end
if ~isa(I, 'uint8'), error('robustness_attacks:type', 'I must be uint8.'); end
set_seed(seed);
X = double(I); [h, w, c] = size(X);
switch lower(name)
    case 'none'
        Y = X; desc = 'no attack';
    case 'saltpepper'
        r = rand(size(X)); Y = X; Y(r < param/2) = 0; Y(r >= param/2 & r < param) = 255;
        desc = sprintf('salt & pepper d=%.3g', param);
    case 'gaussian'
        Y = X + 255*sqrt(param)*randn(size(X)); desc = sprintf('Gaussian noise var=%.3g', param);
    case 'speckle'
        n = sqrt(12*param) * (rand(size(X)) - 0.5); Y = X + X.*n; desc = sprintf('speckle var=%.3g', param);
    case 'median'
        Y = median_filter(X, param); desc = sprintf('median %dx%d', param, param);
    case 'gaussfilt'
        Y = gauss_filter(X, param); desc = sprintf('Gaussian filter sigma=%.3g', param);
    case 'average'
        k = ones(param) / param^2; Y = filt(X, k); desc = sprintf('average blur %dx%d', param, param);
    case 'jpeg'
        fn = [tempname() '.jpg'];
        imwrite(I, fn, 'jpg', 'Quality', param); Y = double(imread(fn)); delete(fn);
        desc = sprintf('JPEG Q=%d', param);
    case 'crop'
        f = param(1); corner = 1; if numel(param) > 1, corner = param(2); end
        s = round(sqrt(f) * [h w]); Y = X;
        r0 = 1; c0 = 1; if any(corner == [3 4]), r0 = h - s(1) + 1; end; if any(corner == [2 4]), c0 = w - s(2) + 1; end
        Y(r0:r0+s(1)-1, c0:c0+s(2)-1, :) = 0; desc = sprintf('crop %.0f%% corner %d', 100*f, corner);
    case 'rotate'
        Y = rotate_img(X, param); desc = sprintf('rotation %g deg', param);
    case 'rotateback'
        Y = rotate_img(rotate_img(X, param), -param); desc = sprintf('rotation %g deg and back', param);
    case 'scale'
        S = resize_bilinear(X, round(param*[h w])); Y = resize_bilinear(S, [h w]);
        desc = sprintf('scaling x%.3g and back', param);
    case 'translate'
        dy = param(1); dx = param(2); Y = zeros(size(X));
        rs = max(1, 1+dy):min(h, h+dy); cs = max(1, 1+dx):min(w, w+dx);
        Y(rs, cs, :) = X(rs - dy, cs - dx, :); desc = sprintf('translation (%d,%d)', dy, dx);
    case 'brightness'
        Y = X + param; desc = sprintf('brightness %+g', param);
    case 'contrast'
        Y = 128 + param*(X - 128); desc = sprintf('contrast x%.3g', param);
    case 'sharpen'
        Y = X + param*(X - gauss_filter(X, 1)); desc = sprintf('unsharp mask amount %.3g', param);
    case 'combined'
        J = robustness_attacks(I, 'jpeg', 75, seed);
        J = robustness_attacks(J, 'gaussian', 0.0005, seed);
        Y = double(robustness_attacks(J, 'median', 3, seed));
        desc = 'JPEG75 + Gaussian 0.0005 + median 3x3';
    otherwise
        error('robustness_attacks:name', 'Unknown attack "%s".', name);
end
A = uint8(min(max(round(Y), 0), 255));
end

function Y = filt(X, k)
r = (size(k,1)-1)/2; Y = zeros(size(X));
for ch = 1:size(X,3)
    P = padrep(X(:,:,ch), r);
    Y(:,:,ch) = conv2(P, k, 'valid');
end
end

function Y = gauss_filter(X, sigma)
r = 2*ceil(2*sigma); [u, v] = meshgrid(-r:r); k = exp(-(u.^2+v.^2)/(2*sigma^2)); k = k/sum(k(:));
Y = filt(X, k);
end

function Y = median_filter(X, kk)
r = (kk-1)/2; Y = zeros(size(X)); [h, w, ~] = size(X);
for ch = 1:size(X,3)
    P = padrep(X(:,:,ch), r); S = zeros(h, w, kk*kk); n = 0;
    for di = 0:kk-1
        for dj = 0:kk-1
            n = n + 1; S(:,:,n) = P(1+di:h+di, 1+dj:w+dj);
        end
    end
    Y(:,:,ch) = median(S, 3);
end
end

function P = padrep(A, r)
[h, w] = size(A);
P = A([ones(1,r) 1:h h*ones(1,r)], [ones(1,r) 1:w w*ones(1,r)]);
end

function Y = rotate_img(X, ang)
[h, w, c] = size(X); t = ang*pi/180;
cy = (h+1)/2; cx = (w+1)/2; [J, I] = meshgrid(1:w, 1:h);
xs = cos(t)*(J-cx) - sin(t)*(I-cy) + cx;   % inverse mapping (counter-clockwise rotation)
ys = sin(t)*(J-cx) + cos(t)*(I-cy) + cy;
Y = zeros(size(X));
for ch = 1:c
    V = interp2(X(:,:,ch), xs, ys, 'linear'); V(isnan(V)) = 0; Y(:,:,ch) = V;
end
end
