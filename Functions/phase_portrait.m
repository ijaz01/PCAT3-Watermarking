function X = phase_portrait(epsv, n, figfile)
%PHASE_PORTRAIT  Orbit of PCAT3 on the 3-torus and its 2-D projections.
%   X = PHASE_PORTRAIT(EPS, N, FIGFILE) iterates N points (after 1000
%   transient iterations) and, if FIGFILE is given, prints a four-panel
%   figure: 3-D scatter and the (x1,x2), (x2,x3), (x1,x3) projections. For
%   a volume-preserving ergodic map the points fill the cube uniformly
%   (Proposition 2, Corollary 2); a visibly structured cloud would contradict it.
if nargin < 2 || isempty(n), n = 20000; end
x = [0.3141592653; 0.2718281828; 0.5772156649];
for k = 1:1000, x = chaotic_system('step', x, epsv); end
X = zeros(n, 3);
for k = 1:n, x = chaotic_system('step', x, epsv); X(k, :) = x.'; end
if nargin >= 3 && ~isempty(figfile)
    f = figure('Visible', 'off', 'Position', [0 0 1200 320]);
    subplot(1, 4, 1); plot3(X(:,1), X(:,2), X(:,3), '.', 'MarkerSize', 1); grid on; view(35, 25);
    xlabel('x_1'); ylabel('x_2'); zlabel('x_3'); title(sprintf('PCAT3, \\epsilon = %.2f', epsv));
    pr = [1 2; 2 3; 1 3];
    for q = 1:3
        subplot(1, 4, q+1); plot(X(:,pr(q,1)), X(:,pr(q,2)), '.', 'MarkerSize', 1); axis square; axis([0 1 0 1]);
        xlabel(sprintf('x_%d', pr(q,1))); ylabel(sprintf('x_%d', pr(q,2)));
    end
    print(f, figfile, '-dpng', '-r300'); close(f);
end
end
