function Y = row_cyclic_permutation(X, s)
%ROW_CYCLIC_PERMUTATION  Row-wise cyclic shift R_s (Definition 3).
%   Y = ROW_CYCLIC_PERMUTATION(X, S) shifts row i of X cyclically to the
%   right by S(i) positions, so the element in column j (0-based) moves to
%   column j + S(i) mod size(X,2). A negative S gives the inverse R_{-s}.
%   X may have a third dimension; every slice is shifted identically.
[m1, m2, ~] = size(X);
if numel(s) ~= m1, error('row_cyclic_permutation:size', 'numel(S) must equal size(X,1).'); end
Y = X;
for i = 1:m1
    sh = mod(s(i), m2);
    Y(i, :, :) = X(i, [m2-sh+1:m2, 1:m2-sh], :);
end
end
