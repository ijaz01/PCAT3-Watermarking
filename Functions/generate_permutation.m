function [D, S, T] = generate_permutation(key, label, m1, m2, R, P)
%GENERATE_PERMUTATION  Keyed R-round RCWCP as a destination-index map (Algorithm 2).
%   [D, S, T] = GENERATE_PERMUTATION(KEY, LABEL, M1, M2, R, P)
%   D is M1 x M2: cell (i,j) is sent to linear index D(i,j) (column-major),
%   i.e. for an array X the permuted array Y satisfies Y(D) = X.
%   S (R x M1) and T (R x M2) are the row and column shifts:
%       s_i = floor(m2*g),  t_j = floor(m1*g)   (Section 3),
%   drawn round by round in the order s^(1), t^(1), s^(2), t^(2), ...
%   The map equals R rounds of ROW_CYCLIC_PERMUTATION followed by
%   COLUMN_CYCLIC_PERMUTATION (checked in RUN_UNIT_TESTS).

if nargin < 6, P = default_parameters(); end
g = chaotic_sequence_generator(key, label, R*(m1 + m2), P);
S = zeros(R, m1); T = zeros(R, m2); c = 0;
for r = 1:R
    S(r, :) = floor(m2 * g(c+1:c+m1)).'; c = c + m1;
    T(r, :) = floor(m1 * g(c+1:c+m2)).'; c = c + m2;
end
% guard against g == 1 - 2^-53 rounding to m (cannot occur for g < 1, kept for safety)
S = min(S, m2-1); T = min(T, m1-1);

[J, I] = meshgrid(0:m2-1, 0:m1-1);      % 0-based column and row of every cell
for r = 1:R
    srow = S(r, :); tcol = T(r, :);
    J = mod(J + srow(I + 1), m2);       % R_s: column j -> j + s_i
    I = mod(I + tcol(J + 1), m1);       % C_t: row i -> i + t_j (j = new column)
end
D = I + 1 + m1 * J;
end
