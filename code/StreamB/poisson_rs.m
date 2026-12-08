function k = poisson_rs(rs, lam)
% POISSON_RS  Poisson random number drawn from RandStream rs.
% Uses only rand/randn, so no Statistics Toolbox is needed.
% Exact (Knuth's method) for small means; normal approximation for large ones.
if lam <= 0
    k = 0;
elseif lam < 30
    L = exp(-lam);  k = 0;  p = rand(rs);
    while p > L
        k = k + 1;
        p = p * rand(rs);
    end
else
    k = max(0, round(lam + sqrt(lam) * randn(rs)));
end
end
