clear; clc; close all;
addpath(genpath('code'))

% experiment 1 within fixed groups - does sex or age change the answer
pop0 = load_population();
P = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
arms = {'BID', 0.813, Inf; 'QD', 0.937, Inf};
age = pop0.bands.age_lo;
G = {'men',   1,           age >= 18;    % p_male 1 = all men
     'women', 0,           age >= 18;
     '18-44', pop0.p_male, age < 45;
     '45-64', pop0.p_male, age >= 45 & age < 65;
     '65+',   pop0.p_male, age >= 65};

S = table();
for g = 1:size(G, 1)
    pop = pop0;
    pop.p_male = G{g,2};
    pop.bands = pop0.bands(G{g,3}, :);
    status = run_pair(arms, n, 2026, pop, P);
    T = pair_table(status, {'IR', 'XR'});
    S = [S; table(G(g,1), T.rate(1), T.rate(2), T.diff(2), T.diff_lo(2), T.diff_hi(2), T.p(2), ...
        'VariableNames', {'group', 'IR_rate', 'XR_rate', 'diff', 'diff_lo', 'diff_hi', 'p'})];
end
disp(S)
writetable(S, 'results/groups.csv')
