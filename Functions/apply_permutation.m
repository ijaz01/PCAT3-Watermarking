function Y = apply_permutation(X, D)
%APPLY_PERMUTATION  Apply a destination-index permutation: Y(D) = X.
%   Y = APPLY_PERMUTATION(X, D) for an M1 x M2 (x planes) array X.
if ~isequal(size(D), [size(X,1) size(X,2)])
    error('apply_permutation:size', 'D must match the first two dimensions of X.');
end
Y = X;
for p = 1:size(X, 3)
    Xp = X(:, :, p); Yp = Xp;
    Yp(D) = Xp;
    Y(:, :, p) = Yp;
end
end
