% TEST_STREAMB  Sanity checks for the Stream B simulator.
% Run from code/:   addpath('StreamB'); test_streamB
% Every check prints PASS or stops with an error saying what broke.

P = fit_params();
pk = P.pk;

%% 1. PK: no doses means no drug
[t, C] = pk_conc(P, make_doses(zeros(0,1), 500, 'IR'), 24);
assert(all(C == 0), 'no doses should give zero concentration');
disp('PASS 1  no doses -> C = 0');

%% 2. PK: steady-state AUC over one day = F * daily dose / CL (mass balance)
for reg = {'IR', 'XR'}
    if strcmp(reg{1}, 'IR'), d = make_doses(0:12:156, 500, 'IR');
    else,                    d = make_doses(0:24:144, 1000, 'XR'); end
    [t, C] = pk_conc(P, d, 168);
    day7 = t >= 144;
    auc = trapz(t(day7), C(day7));
    expect = pk.F * 1000 / pk.CL;
    assert(abs(auc - expect) / expect < 0.02, ...
        '%s AUC24 %.2f, expected %.2f', reg{1}, auc, expect);
end
disp('PASS 2  day-7 AUC24 = F*1000/CL for IR and XR');

%% 3. PK: linear, so two 250 mg doses at the same time = one 500 mg dose
[~, C1] = pk_conc(P, make_doses([0 0], 250, 'IR'), 24);
[~, C2] = pk_conc(P, make_doses(0, 500, 'IR'), 24);
assert(max(abs(C1 - C2)) < 1e-10, 'PK is not linear in dose');
disp('PASS 3  PK is linear in dose');

%% 4. PK: XR (slow release) peaks lower than the same mg of IR, but stays higher later
[t, Ci] = pk_conc(P, make_doses(0, 1000, 'IR'), 24);
[~, Cx] = pk_conc(P, make_doses(0, 1000, 'XR'), 24);
k12 = find(t >= 12, 1);
assert(max(Cx) < max(Ci) && Cx(k12) > Ci(k12), 'XR should peak lower but be higher at 12 h');
disp('PASS 4  XR peaks lower than IR but is higher at 12 h');

%% 5. Same seed -> identical result (needed for paired IR vs XR comparisons)
pat = struct('micMult', 32);
d = make_doses(0:24:144, 1000, 'XR');
o1 = simulate(P, pat, d, RandStream('twister', 'Seed', 42));
o2 = simulate(P, pat, d, RandStream('twister', 'Seed', 42));
assert(isequaln(o1, o2), 'same seed gave different outcomes');
disp('PASS 5  same seed reproduces the run exactly');

%% 6. No treatment -> infection persists (sensitive failure)
o = simulate(P, struct(), make_doses(zeros(0,1), 500, 'IR'), RandStream('twister', 'Seed', 1));
assert(strcmp(o.status, 'sensitive_failure'), 'untreated patient was %s', o.status);
disp('PASS 6  untreated -> sensitive_failure');

%% 7. Full adherence, Kaya's strain -> cured on both regimens
for seed = 1:5
    rs = RandStream('twister', 'Seed', seed);
    oi = simulate(P, struct(), make_doses(0:12:156, 500, 'IR'), rs);
    rs = RandStream('twister', 'Seed', seed);
    ox = simulate(P, struct(), make_doses(0:24:144, 1000, 'XR'), rs);
    assert(strcmp(oi.status, 'cured') && strcmp(ox.status, 'cured'), ...
        'seed %d: IR %s, XR %s', seed, oi.status, ox.status);
end
disp('PASS 7  full adherence, wild-type strain -> cured (IR and XR, 5 seeds)');

%% 8. Fully resistant mutants present from the start -> resistant failure
Pr = bact_params(P);
Pr.pd.R.zMIC = 100;          % R not killed at any realistic concentration
Pr.bact.mu = 1e-4;           % ~10^4 R cells at the start
o = simulate(Pr, struct(), make_doses(0:12:156, 500, 'IR'), RandStream('twister', 'Seed', 1));
assert(strcmp(o.status, 'resistant_failure'), 'expected resistant_failure, got %s', o.status);
disp('PASS 8  untouchable R strain -> resistant_failure');

%% 9. Caller's params are not modified (Kaya's numbers stay as fitted)
z = P.pd.S.zMIC;
simulate(P, struct('micMult', 10), make_doses(0, 500, 'IR'), RandStream('twister', 'Seed', 1));
assert(P.pd.S.zMIC == z, 'simulate changed the caller''s params');
disp('PASS 9  simulate does not modify params');

disp('All Stream B sanity checks passed.');
