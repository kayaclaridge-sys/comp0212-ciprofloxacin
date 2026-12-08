function status = run_pair(arms, n, seed, pop, P)
% every patient through every arm, same person same luck
% arms = {schedule, pi, theta; ...}, one row per arm
% P = bact_params(fit_params())
% status(i, j) = 0 cured, 1 sensitive failure, 2 resistant failure

names = {'cured', 'sensitive_failure', 'resistant_failure'};
status = zeros(n, size(arms, 1));
for i = 1:n
    for j = 1:size(arms, 1)
        % fresh streams = rewound, patient 2i-1, bacteria 2i
        rsP = RandStream('mrg32k3a', 'Seed', seed);  rsP.Substream = 2*i - 1;
        rsB = RandStream('mrg32k3a', 'Seed', seed);  rsB.Substream = 2*i;
        pt = make_patient(rsP, pop, P.pk.CL);
        pt.courseEnd_h = pop.days * 24;
        doses = take_doses(arms{j,1}, arms{j,2}, arms{j,3}, rsP, pop);
        out = simulate(P, pt, doses, rsB);
        status(i, j) = find(strcmp(out.status, names)) - 1;
    end
    if mod(i, 1000) == 0, fprintf('%d of %d patients\n', i, n); end
end
end
