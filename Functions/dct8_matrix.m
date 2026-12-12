function C = dct8_matrix()
%DCT8_MATRIX  Orthonormal 8-point DCT-II matrix: X = C*x*C', x = C'*X*C.
%   C(r+1,s+1) = alpha_r cos(pi (2s+1) r / 16), alpha_0 = sqrt(1/8),
%   alpha_r = sqrt(2/8) otherwise. Replaces DCT2 (Image Processing Toolbox).
C = zeros(8);
for r = 0:7
    a = sqrt((1 + (r > 0)) / 8);
    for s = 0:7
        C(r+1, s+1) = a * cos(pi * (2*s + 1) * r / 16);
    end
end
end
