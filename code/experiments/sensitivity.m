clear; clc; close all;
addpath(genpath('code'))

% experiment 1 again, one assumption changed per row
pop0 = load_population();
P = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
arms = {'BID', 0.813, Inf; 'QD', 0.937, Inf};
rows = {'base',           '',        [];
        'rho 0.615',      'rho',     0.615;   % mallayasamy 2019
        'rho 0',          'rho',     0;       % doses independent
        'f_r 0.75',       'f_r',     0.75;
        'crcl ref 90',    'crclRef', 90;
        'N0 low 1.9e6',   'N0',      1.9e6;
        'N0 high 6.0e8',  'N0',      6.0e8;
        'men only',       'p_male',  1;
        'women only',     'p_male',  0;
        'wP 0.04',        'wP',      0.04;    % around 0.045 fit, results/scan_wP.csv
        'wP 0.05',        'wP',      0.05};

S = table();
for r = 1:size(rows, 1)
    pop = pop0;  Pr = P;
    if isempty(rows{r,2})
    elseif isfield(P.bact, rows{r,2}), Pr.bact.(rows{r,2}) = rows{r,3};   % bacteria params live in P
    else, pop.(rows{r,2}) = rows{r,3}; end
    status = run_pair(arms, n, 2026, pop, Pr);
    T = pair_table(status, {'IR', 'XR'});
    S = [S; table(rows(r,1), T.rate(1), T.rate(2), T.diff(2), T.diff_lo(2), T.diff_hi(2), T.p(2), ...
        'VariableNames', {'setting', 'IR_rate', 'XR_rate', 'diff', 'diff_lo', 'diff_hi', 'p'})];
end
disp(S)
writetable(S, 'results/sensitivity.csv')
