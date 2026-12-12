function X = inverse_permutation(Y, D)
%INVERSE_PERMUTATION  Undo a permutation given as a destination-index map (Theorem 2).
%   X = INVERSE_PERMUTATION(Y, D) returns X with X(a) = Y(D(a)) for every
%   cell a, i.e. the inverse of Y(D) = X. Works slice by slice if Y has
%   several planes (same D for every plane).
%   Forward application of D is Y = APPLY: Y(D) = X (see APPLY_PERMUTATION).
if ~isequal(size(D), [size(Y,1) size(Y,2)])
    error('inverse_permutation:size', 'D must match the first two dimensions of Y.');
end
n = numel(D);
if ~isequal(sort(D(:)).', 1:n)
    error('inverse_permutation:notperm', 'D is not a permutation of 1..numel(D).');
end
X = Y;
for p = 1:size(Y, 3)
    Yp = Y(:, :, p);
    X(:, :, p) = reshape(Yp(D), size(D));
end
end
