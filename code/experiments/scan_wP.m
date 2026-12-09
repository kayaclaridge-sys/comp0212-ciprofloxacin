clear; clc; close all;
addpath(genpath('code'))

% scan persister wake rate wP against cipro xr label table 9
% e. coli pyelonephritis, per protocol: IR 0/41 failed, XR 1/36 failed
% same patients and seed as trial_check, only wP changes
pop = load_population();
P0 = bact_params(fit_params());
n = 1000;
arms = {'BID', 1, Inf; 'QD', 1, Inf};
wPs = [0.03 0.04 0.045 0.05 0.06 0.08];

[lo, hi] = wilson_ci([0 1], [41 36]);
fprintf('trial IR 0/41: 0%% (%.1f to %.1f%%), XR 1/36: 2.8%% (%.1f to %.1f%%)\n', ...
    100*lo(1), 100*hi(1), 100*lo(2), 100*hi(2))

m = numel(wPs);
S = table(wPs(:), zeros(m,1), zeros(m,1), zeros(m,1), zeros(m,1), zeros(m,1), zeros(m,1), ...
    zeros(m,1), zeros(m,1), false(m,1), ...
    'VariableNames', {'wP', 'IR_rate', 'IR_lo', 'IR_hi', 'XR_rate', 'XR_lo', 'XR_hi', ...
    'IR_resistant', 'XR_resistant', 'both_in_trial_range'});
for k = 1:m
    P = P0;  P.bact.wP = wPs(k);
    status = run_pair(arms, n, 2026, pop, P);
    T = pair_table(status, {'IR perfect', 'XR perfect'});
    S{k, 2:9} = [T.rate(1), T.rate_lo(1), T.rate_hi(1), T.rate(2), T.rate_lo(2), T.rate_hi(2), ...
        T.resistant(1), T.resistant(2)];
    S.both_in_trial_range(k) = T.rate(1) <= 100*hi(1) && ...
        T.rate(2) >= 100*lo(2) && T.rate(2) <= 100*hi(2);
    fprintf('wP %.3f /h (sleep %.0f h): IR %.2f%%, XR %.2f%%\n', wPs(k), 1/wPs(k), T.rate(1), T.rate(2))
end
disp(S)
writetable(S, 'results/scan_wP.csv')
