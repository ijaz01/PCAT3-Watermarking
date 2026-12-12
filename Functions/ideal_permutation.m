function D = ideal_permutation(m, R)
%IDEAL_PERMUTATION  R-round RCWCP on an m x m grid with platform-RNG shifts
%   (the ideal-shift model of Theorems 3-4, for comparison with PCAT3 shifts).
[J, I] = meshgrid(0:m-1, 0:m-1);
for r = 1:R
    s = floor(m * rand(1, m)); t = floor(m * rand(1, m));
    J = mod(J + s(I + 1), m);
    I = mod(I + t(J + 1), m);
end
D = I + 1 + m * J;
end
