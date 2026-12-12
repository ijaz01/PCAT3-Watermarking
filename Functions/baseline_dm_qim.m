function varargout = baseline_dm_qim(action, varargin)
%BASELINE_DM_QIM  Scalar dither modulation in the block DCT (Chen & Wornell 2001).
%   [HW, INFO] = BASELINE_DM_QIM('embed', H, Wbin, key, Delta)
%   Wbits      = BASELINE_DM_QIM('extract', HR, key, Delta)
%   One bit per 8x8 luma block (4096 bits for 512x512), embedded in a single
%   DCT coefficient (zig-zag position ZZ = 5, i.e. (row 1, col 1)) with a keyed
%   dither d_k in [0, Delta) and binary dither modulation:
%       c' = Q_Delta(c - d_k - b*Delta/2) + d_k + b*Delta/2.
%   Blind (key + Delta only). No spreading, no permutation: it is the classical
%   DCT-QIM baseline and, at the same time, the ablation of the proposed STDM
%   and RCWCP layers. Dithers come from the same keyed generator (label 'dmqim')
%   so the generator is not a confounding factor.
ZZ = 5; zz = zigzag8(); pos = zz(ZZ); C = dct8_matrix(); P = default_parameters('binary');
switch lower(action)
    case 'embed'
        [H, Wbin, key, D] = varargin{:};
        d = D * chaotic_sequence_generator(key, 'dmqim', 4096, P);
        Hd = double(H); Y = 0.299*Hd(:,:,1) + 0.587*Hd(:,:,2) + 0.114*Hd(:,:,3); dY = zeros(size(Y));
        for bu = 1:64
            for bv = 1:64
                k = (bu-1)*64 + bv; r = (bu-1)*8 + (1:8); c = (bv-1)*8 + (1:8);
                X = C*Y(r,c)*C.'; s = d(k) + double(Wbin(bu,bv))*D/2;
                x = X(pos); X2 = zeros(8); X2(pos) = D*round((x - s)/D) + s - x;
                dY(r,c) = C.'*X2*C;
            end
        end
        Hr = round(Hd + repmat(dY, [1 1 3]));
        info.clipped = sum(Hr(:) < 0 | Hr(:) > 255);
        varargout = {uint8(min(max(Hr, 0), 255)), info};
    case 'extract'
        [Hr, key, D] = varargin{:};
        d = D * chaotic_sequence_generator(key, 'dmqim', 4096, P);
        Hd = double(Hr); Y = 0.299*Hd(:,:,1) + 0.587*Hd(:,:,2) + 0.114*Hd(:,:,3); W = false(64);
        for bu = 1:64
            for bv = 1:64
                k = (bu-1)*64 + bv; X = C*Y((bu-1)*8+(1:8), (bv-1)*8+(1:8))*C.'; x = X(pos);
                e0 = abs(x - d(k) - D*round((x - d(k))/D));
                e1 = abs(x - d(k) - D/2 - D*round((x - d(k) - D/2)/D));
                W(bu,bv) = e1 < e0;
            end
        end
        varargout = {W};
    otherwise
        error('baseline_dm_qim:action', 'Unknown action.');
end
end
