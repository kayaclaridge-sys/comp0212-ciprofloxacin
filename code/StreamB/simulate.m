function [outcome, traj] = simulate(params, patient, doses, rs)
% stream B - one patient, one regimen, does the infection clear?
% params  = fit_params() (params.bact added if missing)
% patient = struct, all optional: micMult, kI, Nin (or N0), CL, courseEnd_h (default 168)
% doses   = table time_h, amount_mg, form of doses actually taken
% rs      = RandStream, same seed for IR and XR so the arms are paired
% outcome.status = 'cured' / 'sensitive_failure' / 'resistant_failure'
% traj (optional) = t, C, S, R, P for plots

if ~isfield(params, 'bact'), params = bact_params(params); end
if nargin < 4 || isempty(rs), rs = RandStream.getGlobalStream; end
b = params.bact;

% patient - local copy, kaya's numbers are not changed (MIC, kI and clearance)
micMult = getf(patient, 'micMult', 1);
params.pd.S.zMIC = params.pd.S.zMIC * micMult;
params.pd.R.zMIC = params.pd.R.zMIC * micMult;
params.bact.kI = getf(patient, 'kI', b.kI);
params.pk.CL = getf(patient, 'CL', params.pk.CL);   % patient's own clearance
Nin = round(getf(patient, 'N0', getf(patient, 'Nin', b.Nin)));   % N0 = stream C name
courseEnd = getf(patient, 'courseEnd_h', 168);

% drug
[t, C] = pk_conc(params, doses, courseEnd + b.tFollow);

% bacteria at start - ~1 resistant mutant already there
R0 = poisson_rs(rs, b.mu*Nin);
P0 = round(b.fP0*Nin);
S0 = Nin - R0 - P0;
[S, R, P] = bact_run(params, t, C, S0, R0, P0, rs);

% outcome at course end + tFollow
N = S + R + P;
outcome.S_end = S(end);
outcome.R_end = R(end);
outcome.P_end = P(end);
k = find(N < b.Ndet, 1);
if isempty(k), outcome.t_clear = NaN; else, outcome.t_clear = t(k); end

if N(end) < b.Ndet
    outcome.status = 'cured';
elseif R(end) > S(end) + P(end)
    outcome.status = 'resistant_failure';
else
    outcome.status = 'sensitive_failure';
end

if nargout > 1
    traj = struct('t', t, 'C', C, 'S', S, 'R', R, 'P', P);
end
end

function v = getf(s, name, default)
% field if there, else default
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
