function Y = column_cyclic_permutation(X, t)
%COLUMN_CYCLIC_PERMUTATION  Column-wise cyclic shift C_t (Definition 3).
%   Y = COLUMN_CYCLIC_PERMUTATION(X, T) shifts column j of X cyclically
%   downwards by T(j) positions: the element in row i (0-based) moves to
%   row i + T(j) mod size(X,1). A negative T gives the inverse C_{-t}.
[m1, m2, ~] = size(X);
if numel(t) ~= m2, error('column_cyclic_permutation:size', 'numel(T) must equal size(X,2).'); end
Y = X;
for j = 1:m2
    sh = mod(t(j), m1);
    Y(:, j, :) = X([m1-sh+1:m1, 1:m1-sh], j, :);
end
end
