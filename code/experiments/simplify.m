clear; clc; close all;
addpath(genpath('code'))

% experiment 1 again with one part of the model removed per row
% seconds = run time of that row on the machine that ran it
pop0 = load_population();
P0 = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
arms = {'BID', 0.813, Inf; 'QD', 0.937, Inf};
models = {'full model', 'no resistant strain', 'no crowding limit K', 'both removed', 'doses always on time'};

S = table();
for m = 1:numel(models)
    pop = pop0;  P = P0;
    switch models{m}
        case 'no resistant strain',  P.bact.mu = 0;                     % no mutants, so no resistant bacteria
        case 'no crowding limit K',  P.bact.K = Inf;                    % births never slow down
        case 'both removed',         P.bact.mu = 0;  P.bact.K = Inf;
        case 'doses always on time', pop.p_late = 0;  pop.ontime = 0;   % every dose taken is exactly on time
    end
    t0 = tic;
    status = run_pair(arms, n, 2026, pop, P);
    secs = toc(t0);
    T = pair_table(status, {'IR', 'XR'});
    S = [S; table(models(m), T.rate(1), T.rate(2), T.diff(2), T.diff_lo(2), T.diff_hi(2), T.p(2), ...
        T.resistant(1), T.resistant(2), secs, 'VariableNames', {'model', 'IR_rate', 'XR_rate', 'diff', ...
        'diff_lo', 'diff_hi', 'p', 'IR_resistant', 'XR_resistant', 'seconds'})];
end
disp(S)
writetable(S, 'results/simplify.csv')
