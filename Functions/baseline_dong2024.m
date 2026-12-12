function varargout = baseline_dong2024(action, varargin)
%BASELINE_DONG2024  Re-implementation of Dong, Yan, Yin et al. (2024), "An adaptive
%robust watermarking scheme based on chaotic mapping", Sci. Rep. 14:24735,
%doi:10.1038/s41598-024-76101-w (DWT - Hessenberg - SVD, Y channel, alpha blending).
%
%   [HW, SIDE] = BASELINE_DONG2024('embed', H, Wbin, lambdaScale)
%   Wbits      = BASELINE_DONG2024('extract', HR, SIDE)
%     H      uint8 RGB 512x512 host;  Wbin  64x64 logical watermark
%     lambdaScale  multiplies the paper's lambda = 0.04 (1 = as published)
%     SIDE   side information needed at extraction: U_w, V_w, S_H, alpha
%            (the scheme is NON-BLIND: S_H comes from the original host)
%
%   Followed exactly from the paper (Steps 1-12 of embedding, 1-8 of extraction,
%   Eq. 7-10, 17, 25): logistic XOR encryption with x0 = 0.5, mu = 4; one-level
%   Haar DWT of Y; Hessenberg decomposition of LL; SVD of H; S_H' = a*S_w + (1-a)*S_H;
%   alpha = lambda/(1 + exp(-Ee/Ev)), lambda = 0.04; singular-value correction
%   with beta = 0.95.
%   Assumptions where the paper is not explicit (see the paper, Section 7):
%     A1 the 64x64 binary logo is expanded to the 256x256 grey watermark the scheme
%        expects (0/255, 4x4 nearest neighbour) and recovered by thresholding at
%        128 and 4x4 majority vote;
%     A2 the logistic keystream byte is floor(255*x_n); with x0 = 0.5, mu = 4 the
%        orbit is 0.5, 1, 0, 0, ... so the keystream is constant (as published);
%     A3 entropies use the natural logarithm on the 256-bin Y histogram;
%     A4 the correction S -> S.^beta is applied to both S_WM and S_H at extraction,
%        so that extraction without attack is consistent;
%     A5 YCbCr is ITU-R BT.601 full range; only Y is modified.
switch lower(action)
    case 'embed'
        [H, Wbin, ls] = varargin{:}; if nargin < 4, ls = 1; end
        WI = uint8(255*double(kron(Wbin, ones(4))));                  % A1: 256x256
        WE = bitxor(WI, keystream(numel(WI), size(WI)));               % Step 1
        [Uw, Sw, Vw] = svd(double(WE));                                % Step 2
        Hd = double(H); Y = 0.299*Hd(:,:,1) + 0.587*Hd(:,:,2) + 0.114*Hd(:,:,3);   % Step 3
        p = accumarray(min(max(round(Y(:)),0),255) + 1, 1, [256 1]) / numel(Y); q = p(p > 0);
        Ev = -sum(q .* log(q)); Ee = sum(q .* exp(1 - q));            % Eq. 9-10 (A3)
        alpha = 0.04*ls / (1 + exp(-Ee/Ev));                          % Eq. 8, Step 4
        [LL, HL, LH, HH] = haar_dwt2('forward', Y);                   % Step 5
        [P, Hm] = hess(LL);                                           % Step 6
        [Uh, Sh, Vh] = svd(Hm);                                       % Step 7
        Sh2 = alpha*Sw + (1 - alpha)*Sh;                              % Step 8, Eq. 17
        Hm2 = Uh*Sh2*Vh.';                                            % Step 9
        LL2 = P*Hm2*P.';                                              % Step 10
        Y2 = haar_dwt2('inverse', LL2, HL, LH, HH);                   % Step 11
        dY = Y2 - Y;
        Hw = uint8(min(max(round(Hd + repmat(dY, [1 1 3])), 0), 255)); % Step 12 (A5)
        side = struct('Uw', Uw, 'Vw', Vw, 'Sh', Sh, 'alpha', alpha);
        varargout = {Hw, side};
    case 'extract'
        [Hr, side] = varargin{:}; beta = 0.95;
        Hd = double(Hr); Y = 0.299*Hd(:,:,1) + 0.587*Hd(:,:,2) + 0.114*Hd(:,:,3);   % Step 1
        LL = haar_dwt2('forward', Y);                                 % Step 2
        [~, Hm] = hess(LL);                                           % Step 3
        [~, Swm, ~] = svd(Hm);                                        % Step 4
        Swm = Swm.^beta; Sh = side.Sh.^beta;                          % Step 5, Eq. 7 (A4)
        Sw2 = (Swm - (1 - side.alpha)*Sh) / side.alpha;               % Step 6, Eq. 25
        WE2 = side.Uw*Sw2*side.Vw.';                                  % Step 7, Eq. 26
        WE2 = uint8(min(max(round(WE2), 0), 255));
        WI2 = bitxor(WE2, keystream(numel(WE2), size(WE2)));          % Step 8
        B = double(WI2) >= 128;                                       % A1
        varargout = {squeeze(sum(sum(reshape(B, 4, 64, 4, 64), 1), 3)) >= 8};
    otherwise
        error('baseline_dong2024:action', 'Unknown action.');
end
end

function K = keystream(n, sz)
x = 0.5; k = zeros(n, 1);
for i = 1:n, x = 4*x*(1 - x); k(i) = floor(255*x); end    % A2 (constant 0 after two steps)
K = uint8(reshape(k, sz));
end
