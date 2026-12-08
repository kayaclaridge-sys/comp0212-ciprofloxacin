clear; clc; close all;
addpath(genpath('code'))

% experiment 1 - IR at kardas twice-daily adherence against XR at once-daily
pop = load_population();
P = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
arms = {'BID', 0.813, Inf; 'QD', 0.937, Inf};

tic
status = run_pair(arms, n, 2026, pop, P);
toc
T = pair_table(status, {'IR 0.813', 'XR 0.937'});
disp(T)
fprintf('XR - IR = %.2f points (%.2f to %.2f), mcnemar p = %.2g\n', T.diff(2), T.diff_lo(2), T.diff_hi(2), T.p(2))
writetable(T, 'results/exp1.csv')
