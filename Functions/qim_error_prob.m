function p = qim_error_prob(Delta, sigma)
%QIM_ERROR_PROB  Exact bit-error probability of Theorem 8.
%   P = QIM_ERROR_PROB(DELTA, SIGMA) = Pr( Z mod DELTA in (DELTA/4, 3 DELTA/4) ),
%   Z ~ N(0, SIGMA^2): the minimum-distance decoder errs exactly on this event.
Phi = @(x) 0.5*erfc(-x/sqrt(2));
K = ceil(8*sigma/Delta) + 2; k = -K:K;
p = sum(Phi((k*Delta + 3*Delta/4)/sigma) - Phi((k*Delta + Delta/4)/sigma));
end
