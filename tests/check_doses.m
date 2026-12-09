clear; clc; close all;
addpath(genpath('code'))

pop = load_population();
rho = pop.rho;

% worked pTM / pMT
for pi = [0.937 0.813]
    fprintf('pi %.3f: pTM %.5f, pMT %.5f, long-run taken %.3f\n', pi, ...
        (1-pi)*(1-rho), pi*(1-rho), pi*(1-rho) / ((1-pi)*(1-rho) + pi*(1-rho)))
end
disp('(0.937: 0.02835 0.42165, 0.813: 0.08415 0.36585)')

% long chain - share taken and dose-to-dose correlation
pi = 0.937; pTM = (1-pi)*(1-rho); pMT = pi*(1-rho);
rs = RandStream('mrg32k3a', 'Seed', 1);
nd = 1e6;
x = zeros(nd, 1); x(1) = 1;
u = rand(rs, nd, 1);
for k = 2:nd
    if x(k-1), x(k) = u(k) >= pTM; else, x(k) = u(k) < pMT; end
end
r = corrcoef(x(1:end-1), x(2:end));
fprintf('%d doses: taken %.4f (0.937 +- 0.001), rho %.4f (0.55 +- 0.003)\n', nd, mean(x), r(1,2))

% one-sample t-tests on 100 batches of 10,000 doses (doses are correlated, batches are close to independent)
B = reshape(x, 1e4, []);
br = zeros(size(B, 2), 1);
for b = 1:size(B, 2), c = corrcoef(B(1:end-1,b), B(2:end,b)); br(b) = c(1,2); end
[lo, hi, p] = t_test(mean(B)', 0.937);
fprintf('t-test share taken: 95%% CI %.4f to %.4f, p = %.2f (contains 0.937, p > 0.05)\n', lo, hi, p)
[lo, hi, p] = t_test(br, rho);
fprintf('t-test rho: 95%% CI %.4f to %.4f, p = %.2f (contains 0.55, p > 0.05)\n', lo, hi, p)

% perfect adherence
rs = RandStream('mrg32k3a', 'Seed', 1);
dI = take_doses('BID', 1, Inf, rs, pop);
dX = take_doses('QD', 1, Inf, rs, pop);
fprintf('perfect: %d IR doses (24), %d XR doses (12), on schedule %d (1)\n', height(dI), height(dX), ...
    isequal(dI.time_h, (0:23)'*12) && isequal(dX.time_h, (0:11)'*24))

% many patients - share taken, share late, theta 0 against theta inf
n = 10000;
sched = {'BID', 0.813, 24, 0.830; 'QD', 0.937, 12, 0.949};
for s = 1:2
    taken = 0; late = 0; ok = true;
    for i = 1:n
        rs = RandStream('mrg32k3a', 'Seed', 2026); rs.Substream = 2*i - 1;
        [dInf, nl] = take_doses(sched{s,1}, sched{s,2}, Inf, rs, pop);
        rs = RandStream('mrg32k3a', 'Seed', 2026); rs.Substream = 2*i - 1;
        d0 = take_doses(sched{s,1}, sched{s,2}, 0, rs, pop);
        taken = taken + height(dInf); late = late + nl;
        ok = ok && all(ismember(d0.time_h, dInf.time_h)) && height(dInf) - height(d0) == nl;
    end
    % dose 1 is never late, so leave it out of the late share
    fprintf('%s: taken %.3f (%.3f +- 0.003), late %.3f of taken after dose 1 (0.173), theta 0 = theta inf minus late: %d (1)\n', ...
        sched{s,1}, taken / (n*sched{s,3}), sched{s,4}, late / (taken - n), ok)
end

function [lo, hi, p] = t_test(y, mu)
% one-sample t-test, two sided, base matlab only
n = numel(y); df = n - 1; se = std(y) / sqrt(n);
t = (mean(y) - mu) / se;
p = betainc(df / (df + t^2), df/2, 0.5);
tc = fzero(@(q) betainc(df / (df + q^2), df/2, 0.5) - 0.05, 2);   % t critical value
lo = mean(y) - tc*se; hi = mean(y) + tc*se;
end
