clear; clc; close all;
addpath(genpath('code'))

% cipro xr label table 9 - e. coli pyelonephritis, compliant patients
% cured 41/41 on IR, 35/36 on XR, so run both at perfect adherence
pop = load_population();
P = bact_params(fit_params());
n = 1000;
arms = {'BID', 1, Inf; 'QD', 1, Inf};

status = run_pair(arms, n, 2026, pop, P);
T = pair_table(status, {'IR perfect', 'XR perfect'});
disp(T)

[lo, hi] = wilson_ci([0 1], [41 36]);
fprintf('trial IR 0/41: 0 (%.1f to %.1f%%), model %.2f%% (%.2f to %.2f)\n', 100*lo(1), 100*hi(1), T.rate(1), T.rate_lo(1), T.rate_hi(1))
fprintf('trial XR 1/36: 2.8 (%.1f to %.1f%%), model %.2f%% (%.2f to %.2f)\n', 100*lo(2), 100*hi(2), T.rate(2), T.rate_lo(2), T.rate_hi(2))
writetable(T, 'results/trial_check.csv')
