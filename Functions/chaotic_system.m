function out = chaotic_system(action, x, epsv)
%CHAOTIC_SYSTEM  The PCAT3 map F_eps = A o N_eps (mod 1) on the 3-torus.
%   Y = CHAOTIC_SYSTEM('step', X, EPS)      one forward iterate (Definition 1)
%   X = CHAOTIC_SYSTEM('inverse', Y, EPS)   one backward iterate (Proposition 1)
%   J = CHAOTIC_SYSTEM('jacobian', X, EPS)  DF_eps(X) = A (I + eps B(X)) (Lemma 2)
%   A = CHAOTIC_SYSTEM('matrix')            the integer matrix A
%
%   A = [2 -1 0; -1 2 -1; 0 -1 1],  phi(u) = u^2 (1-u)^2,
%   N_eps(x) = (x1, x2 + eps*phi(x1), x3 + eps*phi(x2)).
%
%   'step' uses scalar IEEE-754 operations in a fixed order and computes the
%   fractional part as t - floor(t), mapping 1 to 0 (Proposition 4). The
%   same sequence of operations is used in CHAOTIC_SEQUENCE_GENERATOR, and
%   RUN_UNIT_TESTS checks that both give bit-identical results.

switch lower(action)
    case 'matrix'
        out = [2 -1 0; -1 2 -1; 0 -1 1];
    case 'step'
        out = pcat3_forward(x, epsv);
    case 'inverse'
        % A^{-1} = [1 1 1; 1 2 2; 1 2 3]
        z1 = x(1) + x(2) + x(3);
        z2 = x(1) + 2*x(2) + 2*x(3);
        z3 = x(1) + 2*x(2) + 3*x(3);
        z1 = z1 - floor(z1); z2 = z2 - floor(z2); z3 = z3 - floor(z3); % z >= 0 here: exact
        p1 = z1*(1 - z1); p1 = p1*p1;
        w2 = z2 - epsv*p1; w2 = w2 - floor(w2); if w2 == 1, w2 = 0; end
        p2 = w2*(1 - w2); p2 = p2*p2;
        w3 = z3 - epsv*p2; w3 = w3 - floor(w3); if w3 == 1, w3 = 0; end
        out = [z1; w2; w3];
    case 'jacobian'
        dphi = @(u) 2*u*(1-u)*(1-2*u);
        A = [2 -1 0; -1 2 -1; 0 -1 1];
        out = A*[1 0 0; epsv*dphi(x(1)) 1 0; 0 epsv*dphi(x(2)) 1];
    otherwise
        error('chaotic_system:action', 'Unknown action "%s".', action);
end
end

function y = pcat3_forward(x, e)
p1 = x(1)*(1 - x(1)); p1 = p1*p1;
p2 = x(2)*(1 - x(2)); p2 = p2*p2;
n1 = x(1);
n2 = x(2) + e*p1;
n3 = x(3) + e*p2;
y1 = 2*n1 - n2;        y1 = y1 - floor(y1); if y1 == 1, y1 = 0; end
y2 = -n1 + 2*n2 - n3;  y2 = y2 - floor(y2); if y2 == 1, y2 = 0; end
y3 = -n2 + n3;         y3 = y3 - floor(y3); if y3 == 1, y3 = 0; end
y = [y1; y2; y3];
end
