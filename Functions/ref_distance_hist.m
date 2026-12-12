function h = ref_distance_hist(m)
%REF_DISTANCE_HIST  Law of dr+dc (torus distances) for two distinct uniform cells of an m x m grid.
%   h(d+1) = Pr(dr + dc = d), d = 0..m; dr, dc are min(|i-i'| mod m, m - ...).
%   Used in experiment E4 as the ideal reference of Theorem 4.
q = zeros(1, floor(m/2) + 1); q(1) = 1/m; q(2:end) = 2/m;
if mod(m, 2) == 0, q(end) = 1/m; end
J = q.' * q; J(1,1) = 0; J = J / sum(J(:));            % exclude identical cells
h = zeros(m + 1, 1);
for a = 1:numel(q), for b = 1:numel(q), h(a + b - 1) = h(a + b - 1) + J(a, b); end, end
end
