clear; clc; close all;
addpath(genpath('code'))

% wilson, against the worked numbers
kn = [20 1000; 0 1000; 200 10000; 1 36];
want = {'1.30 to 3.07', '0 to 0.38', '1.74 to 2.29', '0.49 to 14.2'};
for i = 1:4
    [lo, hi] = wilson_ci(kn(i,1), kn(i,2));
    fprintf('wilson %d/%d: %.2f to %.2f (%s)\n', kn(i,1), kn(i,2), 100*lo, 100*hi, want{i})
end

% paired difference, n = 10000, n10 = 60, n01 = 40
n = 10000; n10 = 60; n01 = 40;
d = (n01 - n10) / n;
h = 1.96 / n * sqrt(n10 + n01 - (n01 - n10)^2 / n);
fprintf('paired diff %.2f points, %.2f to %.3f (-0.20, -0.40 to -0.004)\n', 100*d, 100*(d-h), 100*(d+h))

% mcnemar
fprintf('mcnemar 30 v 26 p %.2f (0.69), 60 v 40 p %.3f (0.057), 10 v 3 p %.3f (0.092)\n', ...
    mcnemar_p(30, 26), mcnemar_p(60, 40), mcnemar_p(10, 3))

% pairing - the same arm twice must give no discordant pairs
pop = load_population();
P = bact_params(fit_params());
arms = {'BID', 0.813, Inf; 'BID', 0.813, Inf};
s1 = run_pair(arms, 50, 2026, pop, P);
s2 = run_pair(arms, 50, 2026, pop, P);
T = pair_table(s1, {'IR', 'IR again'});
fprintf('identical arms: n10 %d, n01 %d, diff %.2f (0 0 0)\n', T.n10(2), T.n01(2), T.diff(2))
fprintf('same seed twice identical: %d (1)\n', isequal(s1, s2))
