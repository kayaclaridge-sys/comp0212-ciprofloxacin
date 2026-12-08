function k = poisson_rs(rs, lam)
% poisson random number from RandStream rs, no stats toolbox needed
% knuth for small lam, normal approx for big lam

if lam <= 0
    k = 0;
elseif lam < 30
    L = exp(-lam);
    k = 0;
    p = rand(rs);
    while p > L
        k = k + 1;
        p = p * rand(rs);
    end
else
    k = max(0, round(lam + sqrt(lam)*randn(rs)));
end
end
