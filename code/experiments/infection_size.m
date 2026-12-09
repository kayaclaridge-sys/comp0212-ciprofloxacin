clear; clc; close all;
addpath(genpath('code'))

% experiment 1 at a few starting infection sizes, then one is fixed in load_population
% low end, typical, high end of 10^(5 +- 1.25) per g x 340 g
pop = load_population();
P = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
arms = {'BID', 0.813, Inf; 'QD', 0.937, Inf};
N0 = [1.9e6 3.4e7 6.0e8];

S = table();
for k = 1:numel(N0)
    pop.N0 = N0(k);
    status = run_pair(arms, n, 2026, pop, P);
    T = pair_table(status, {'IR', 'XR'});
    S = [S; table(N0(k), T.rate(1), T.rate(2), T.diff(2), T.diff_lo(2), T.diff_hi(2), T.p(2), ...
        'VariableNames', {'N0', 'IR_rate', 'XR_rate', 'diff', 'diff_lo', 'diff_hi', 'p'})];
end
disp(S)
writetable(S, 'results/infection_size.csv')
