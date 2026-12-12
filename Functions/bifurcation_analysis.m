function R = bifurcation_analysis(epsGrid, nLE, nPts, figfile)
%BIFURCATION_ANALYSIS  PCAT3 versus the perturbation parameter eps.
%   R = BIFURCATION_ANALYSIS(EPSGRID, NLE, NPTS, FIGFILE)
%     R.eps     the grid;  R.L  3 x numel(grid) Lyapunov exponents (NLE iterations)
%     R.lower   proven lower bound of lambda_1, lambda_2 (Corollary 1; NaN where eps >= eps0)
%     R.upper   proven upper bound of lambda_1
%     R.x1      NPTS samples of the first coordinate per eps (orbit diagram)
%   If FIGFILE is given, a two-panel figure (orbit diagram; spectrum with
%   bounds and the proven range shaded) is printed to FIGFILE (PNG, 300 dpi).
if nargin < 2 || isempty(nLE), nLE = 20000; end
if nargin < 3 || isempty(nPts), nPts = 300; end
ne = numel(epsGrid);
R.eps = epsGrid; R.L = zeros(3, ne); R.lower = nan(1, ne); R.upper = nan(1, ne); R.x1 = zeros(nPts, ne);
for i = 1:ne
    [L, ~, b] = lyapunov_exponents(epsGrid(i), nLE, 500);
    R.L(:, i) = L;
    if b.valid, R.lower(i) = b.lower; R.upper(i) = b.upper; end
    x = [0.3141592653; 0.2718281828; 0.5772156649];
    for k = 1:500, x = chaotic_system('step', x, epsGrid(i)); end
    for k = 1:nPts, x = chaotic_system('step', x, epsGrid(i)); R.x1(k, i) = x(1); end
end
R.eps0 = b.eps0;
if nargin >= 4 && ~isempty(figfile)
    f = figure('Visible', 'off', 'Position', [0 0 1100 420]);
    subplot(1, 2, 1);
    E = repmat(epsGrid, nPts, 1); plot(E(:), R.x1(:), 'k.', 'MarkerSize', 1);
    xlabel('\epsilon'); ylabel('x_1'); title('PCAT3 orbit diagram'); xlim([epsGrid(1) epsGrid(end)]);
    subplot(1, 2, 2); hold on;
    yl = [min(R.L(:)) - 0.2, max(R.L(:)) + 0.2];
    fill([0 R.eps0 R.eps0 0], [yl(1) yl(1) yl(2) yl(2)], [0.92 0.95 1], 'EdgeColor', 'none');
    plot(epsGrid, R.L(1,:), 'b-', epsGrid, R.L(2,:), 'r-', epsGrid, R.L(3,:), 'k-', 'LineWidth', 1.2);
    plot(epsGrid, R.lower, 'r--', epsGrid, R.upper, 'b--', 'LineWidth', 1);
    plot(epsGrid([1 end]), [0 0], 'k:');
    ylim(yl); xlim([epsGrid(1) epsGrid(end)]);
    xlabel('\epsilon'); ylabel('Lyapunov exponent');
    legend({'proven range \epsilon<\epsilon_0', '\lambda_1', '\lambda_2', '\lambda_3', 'lower bound (Cor. 1)', 'upper bound (Cor. 1)'}, 'Location', 'southwest');
    title('Spectrum and proven bounds'); hold off;
    print(f, figfile, '-dpng', '-r300'); close(f);
end
end
