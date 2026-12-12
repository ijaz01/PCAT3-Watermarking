function Wt = apply_planes(W, KS)
%APPLY_PLANES  Apply the keyed permutation of each plane (for display and tests).
Wt = W;
for p = 1:size(W, 3), Wt(:, :, p) = apply_permutation(W(:, :, p), KS.perm{p}); end
end
