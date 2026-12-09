function params = bact_params(params)
% stream B - bacteria and immune numbers, added as params.bact
% use: params = bact_params(fit_params());
% (SA) = guess, vary in the sensitivity analysis

% growth - from kaya's kill curves
b.gS = params.pd.S.psimax;   % /h, S growth with no drug (1.55)
b.gR = params.pd.R.psimax;   % /h, R growth (1.58), no fitness cost (SA)
b.K  = 1e10;                 % cells, max in infected kidney (SA)

% resistance
b.mu = 1e-8;                 % per S division, S -> R (bhatnagar & wong 2019, ~2.4e-8)

% immune - kI/(1 + N/N50) per cell, weaker when lots of bacteria
b.kI  = 1.0;                 % /h, < gS so immune alone cant clear (SA, per patient)
b.N50 = 1e5;                 % cells, immune half saturation (SA)

% persisters - dormant, no growth, not killed by drug or immune
b.aP  = 1e-4;                % /h, S -> persister (SA)
b.wP  = 0.045;               % /h, persister -> S, ~22 h asleep, fit to cipro xr label table 9 (results/scan_wP.csv), SA 0.04-0.05
b.fP0 = 1e-3;                % persister fraction at start (SA)

% start and outcome
b.Nin       = 1e8;           % cells at start of treatment (SA)
b.killScale = 1;             % times kaya's kill rate, 1 = as fitted
b.Ndet      = 1e3;           % cells, below this = cured
b.tFollow   = 168;           % h, judge outcome this long after course end

params.bact = b;
end
