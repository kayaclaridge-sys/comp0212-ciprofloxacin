function T = pair_table(status, names)
% results table from run_pair, every arm against arm 1
% rates and differences in percent / percentage points
n = size(status, 1);
fail = status > 0;
T = table();
for j = 1:size(status, 2)
    k = sum(fail(:,j));
    [lo, hi] = wilson_ci(k, n);
    n10 = sum(fail(:,1) & ~fail(:,j));   % failed on arm 1 only
    n01 = sum(~fail(:,1) & fail(:,j));   % failed on arm j only
    d = (n01 - n10) / n;
    h = 1.96 / n * sqrt(n10 + n01 - (n01 - n10)^2 / n);
    row = table(names(j), n, k, sum(status(:,j) == 2), 100*k/n, 100*lo, 100*hi, ...
        n10, n01, 100*d, 100*(d - h), 100*(d + h), mcnemar_p(n10, n01), ...
        'VariableNames', {'arm', 'n', 'failures', 'resistant', 'rate', 'rate_lo', 'rate_hi', ...
        'n10', 'n01', 'diff', 'diff_lo', 'diff_hi', 'p'});
    T = [T; row];
end
end
