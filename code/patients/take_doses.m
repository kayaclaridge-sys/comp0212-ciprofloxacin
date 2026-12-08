function [doses, nLate] = take_doses(schedule, pi, theta, rs, pop)
% the doses one patient actually takes
% schedule 'BID' (IR 500 mg q12h) or 'QD' (XR 1000 mg q24h)
% pi = adherence, pi == 1 means perfect (all on time)
% theta = late cut-off, take a late dose only if less than theta h late
% always 4 random numbers per dose so theta only changes take or skip
% nLate = late doses (taken or skipped), for the checks

if strcmp(schedule, 'BID'), tau = 12; mg = 500; form = 'IR';
else,                       tau = 24; mg = 1000; form = 'XR'; end
n = pop.days * 24 / tau;
t = (0:n-1)' * tau;
u = rand(rs, n, 4);
nLate = 0;

if pi == 1
    doses = make_doses(t, mg, form);
    return
end

% markov chain, taken / missed
pTM = (1 - pi) * (1 - pop.rho);
pMT = pi * (1 - pop.rho);

taken = true;            % first dose always taken, at t = 0
keep = false(n, 1);
time = t;
keep(1) = true;
for k = 2:n
    if taken, taken = u(k,1) >= pTM;
    else,     taken = u(k,1) < pMT; end
    if ~taken, continue, end
    if u(k,2) < pop.p_late
        % late - real delay, then the cut-off rule
        nLate = nLate + 1;
        d = pop.late(ceil(u(k,3) * numel(pop.late)));
        keep(k) = d < theta;
    else
        % on time - real early/late shift
        d = pop.ontime(ceil(u(k,4) * numel(pop.ontime)));
        keep(k) = true;
    end
    time(k) = t(k) + d;
end

doses = make_doses(time(keep), mg, form);
end
