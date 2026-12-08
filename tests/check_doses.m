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
x = zeros(100000, 1); x(1) = 1;
u = rand(rs, 100000, 1);
for k = 2:100000
    if x(k-1), x(k) = u(k) >= pTM; else, x(k) = u(k) < pMT; end
end
r = corrcoef(x(1:end-1), x(2:end));
fprintf('100000 doses: taken %.3f (0.937 +- 0.003), rho %.3f (0.55 +- 0.01)\n', mean(x), r(1,2))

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
