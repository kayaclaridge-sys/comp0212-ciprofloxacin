function params = bact_params(params)
% BACT_PARAMS  Add the bacterial / immune parameters (params.bact).
%
%   params = bact_params(fit_params());
%
% Per-cell rates for each strain X in {S, R}, with N = S + R:
%   birth          b_X * (1 - N/K)            logistic growth
%   drug death     kill_X(C)                  Regoes curve from Kaya (params.pd.X)
%   immune death   kI / (1 + N/N50)           innate immunity, saturates when N is big
%   mutation       a fraction mu of S births are R instead
%   persisters     S -> Pst at rate aP, Pst -> S at rate wP; Pst cells don't
%                  grow, aren't killed by drug or immune, but count in N
%
% These are our modelling assumptions; the ones marked (SA) are the ones
% worth varying in the sensitivity analysis.

b.gS   = params.pd.S.psimax;  % /h  S birth rate = drug-free growth in Kaya's kill-curve fit (1.55)
b.gR   = params.pd.R.psimax;  % /h  R birth rate, from the R fit (1.58); no fitness cost assumed (SA)
b.K    = 1e10;                % cells, max bacteria in the infected kidney (SA)
b.mu   = 1e-8;                % per S division, S -> R (Bhatnagar & Wong 2019: ~2.4e-8 at 1x MIC)
b.kI   = 1.0;                 % /h  max immune kill per cell; < gS, so immunity alone can't clear (SA, per patient)
b.N50  = 1e5;                 % cells, immune half-saturation: above this the immune system is overwhelmed (SA)
b.Nin  = 1e8;                 % cells at the start of treatment (SA)
b.aP   = 1e-4;                % /h  S -> persister switching (SA)
b.wP   = 0.1;                 % /h  persister wake-up, mean dormancy 10 h (SA)
b.fP0  = 1e-3;                % fraction of Nin that are persisters at the start (SA)
b.killScale = 1;             % multiplies Kaya's kill rate (1 = as fitted)
b.Ndet = 1e3;                 % cells, below this the infection counts as gone
b.tFollow = 168;              % h, outcome is judged this long after the last scheduled dose

params.bact = b;
end
