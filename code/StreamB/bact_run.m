function [S, R, Pst] = bact_run(params, t, C, S0, R0, P0, rs)
% stream B - stochastic S, R and persister numbers (tau leap)
% t, C from pk_conc, rs = RandStream so a patient can be replayed
% each step tau, with N = S + R + Pst:
%   births  ~ Poisson(X*g*(1 - N/K)*tau)
%   deaths  ~ Poisson(X*(1 - exp(-d*tau))), d = drug kill + kI/(1 + N/N50)
%   mutants ~ Poisson(mu*S births), these become R
%   S -> Pst at aP, Pst -> S at wP
% whole cells, so the infection can really hit 0

b = params.bact;
n = numel(t);
S = zeros(n, 1);  R = zeros(n, 1);  Pst = zeros(n, 1);
S(1) = S0;  R(1) = R0;  Pst(1) = P0;

for i = 1:n-1
    tau = t(i+1) - t(i);
    s = S(i);  r = R(i);  q = Pst(i);
    N = s + r + q;
    if N == 0, break; end   % gone

    grow   = max(0, 1 - N/b.K);      % logistic
    immune = b.kI / (1 + N/b.N50);   % /h per cell
    dS = b.killScale*regoes_kill(params.pd.S, C(i)) + immune;
    dR = b.killScale*regoes_kill(params.pd.R, C(i)) + immune;

    bornS = poisson_rs(rs, s*b.gS*grow*tau);
    bornR = poisson_rs(rs, r*b.gR*grow*tau);
    mut   = min(bornS, poisson_rs(rs, b.mu*bornS));
    deadS = min(s, poisson_rs(rs, s*(1 - exp(-dS*tau))));
    deadR = min(r, poisson_rs(rs, r*(1 - exp(-dR*tau))));
    sleep = min(s - deadS, poisson_rs(rs, s*b.aP*tau));
    wake  = min(q, poisson_rs(rs, q*b.wP*tau));

    S(i+1)   = s + bornS - mut - deadS - sleep + wake;
    R(i+1)   = r + bornR + mut - deadR;
    Pst(i+1) = q + sleep - wake;
end
end

function k = regoes_kill(p, C)
% drug kill rate /h = psimax - psi(C), regoes 2004
x = (C/p.zMIC)^p.kappa;
k = (p.psimax - p.psimin) * x / (x - p.psimin/p.psimax);
end
