clear; clc; close all;
addpath(genpath('code'))

% experiment 2 - take a late dose or skip it
% theta = take only if less than theta h late, inf = always take, 0 = never
pop = load_population();
P = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
sched = {'BID', 0.813, 12; 'QD', 0.937, 24};

for s = 1:2
    tau = sched{s,3};
    theta = [Inf 0 tau/4 tau/2 3*tau/4];
    arms = cell(numel(theta), 3);
    names = cell(1, numel(theta));
    for k = 1:numel(theta)
        arms(k,:) = {sched{s,1}, sched{s,2}, theta(k)};
        names{k} = sprintf('theta %g', theta(k));
    end
    status = run_pair(arms, n, 2026, pop, P);
    T = pair_table(status, names);
    T.theta = theta';
    disp(sched{s,1}); disp(T)
    writetable(T, ['results/late_doses_' sched{s,1} '.csv'])
end
