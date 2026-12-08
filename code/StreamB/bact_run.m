function [S, R, Pst] = bact_run(params, t, C, S0, R0, P0, rs)
% BACT_RUN  Stochastic growth and killing of S, R and persister cells (tau-leap).
%
%   [S, R, Pst] = bact_run(params, t, C, S0, R0, P0, rs)
%
%   params     : needs params.pd (Kaya) and params.bact (bact_params.m)
%   t, C       : time grid (h) and drug concentration (mg/L) from pk_conc
%   S0, R0, P0 : starting numbers of sensitive, resistant and persister cells
%   rs         : RandStream, so the same patient can be replayed exactly
%   S, R, Pst  : cell counts on the grid t
%
% Tau-leap: the time step tau is the grid step (0.05 h). With N = S + R + Pst,
% in each step:
%   births_X  ~ Poisson( X * g_X*(1 - N/K) * tau )          X = S, R
%   deaths_X  ~ Poisson( X * (1 - exp(-d_X*tau)) ), at most X
%               d_X = killScale*kill_X(C) + kI/(1 + N/N50)
%   mutants   ~ Poisson( mu * births_S )      S births that are really R
%   S -> Pst  ~ Poisson( S * aP * tau )      cells going dormant
%   Pst -> S  ~ Poisson( Pst * wP * tau )    persisters waking up
% Persisters do not grow, are not killed by the drug and are hidden from
% the immune system, but they still count towards N (immune saturation).
% Counts stay whole numbers, so a population can genuinely hit 0 (cure)
% or survive as a few cells (relapse risk), which an ODE cannot capture.

b  = params.bact;
pS = params.pd.S;
pR = params.pd.R;

n = numel(t);
S = zeros(n, 1);  R = zeros(n, 1);  Pst = zeros(n, 1);
S(1) = S0;        R(1) = R0;        Pst(1) = P0;

for i = 1:n-1
    tau = t(i+1) - t(i);
    s = S(i);  r = R(i);  q = Pst(i);  N = s + r + q;
    if N == 0                      % extinct: nothing more can happen
        break
    end

    grow   = max(0, 1 - N/b.K);            % logistic brake
    immune = b.kI / (1 + N/b.N50);         % per-cell immune kill, /h

    dS = b.killScale*regoes_kill(pS, C(i)) + immune;   % per-cell death rate, /h
    dR = b.killScale*regoes_kill(pR, C(i)) + immune;

    bornS = poisson(rs, s * b.gS * grow * tau);
    bornR = poisson(rs, r * b.gR * grow * tau);
    mut   = min(bornS, poisson(rs, b.mu * bornS));
    deadS = min(s, poisson(rs, s * (1 - exp(-dS*tau))));
    deadR = min(r, poisson(rs, r * (1 - exp(-dR*tau))));
    sleep = min(s - deadS, poisson(rs, s * b.aP * tau));
    wake  = min(q, poisson(rs, q * b.wP * tau));

    S(i+1)   = s + bornS - mut - deadS - sleep + wake;
    R(i+1)   = r + bornR + mut - deadR;
    Pst(i+1) = q + sleep - wake;
end
end

function k = regoes_kill(p, C)
% drug-induced death rate (/h) = psimax - psi(C)   (Regoes et al. 2004)
% psi(C) = psimax - (psimax-psimin) * (C/zMIC)^kappa / ((C/zMIC)^kappa - psimin/psimax)
x = (C / p.zMIC)^p.kappa;
k = (p.psimax - p.psimin) * x / (x - p.psimin/p.psimax);
end

function k = poisson(rs, lam)
% Poisson random number using only rand/randn, so no Statistics Toolbox.
% Exact for small means; normal approximation once the mean is large.
if lam <= 0
    k = 0;
elseif lam < 30
    L = exp(-lam);  k = 0;  p = rand(rs);       % Knuth's method
    while p > L
        k = k + 1;
        p = p * rand(rs);
    end
else
    k = max(0, round(lam + sqrt(lam) * randn(rs)));
end
end
