function [outcome, traj] = simulate(params, patient, doses, rs)
% SIMULATE  One patient, one regimen: does the infection clear?
%
%   [outcome, traj] = simulate(params, patient, doses, rs)
%
%   params  : fit_params() from Stream A. params.bact is added with the
%             defaults from bact_params() if it is missing.
%   patient : struct, every field optional
%       .micMult      strain MIC / Kaya's MIC (default 1), scales S and R zMIC
%       .kI           immune strength, /h (default params.bact.kI)
%       .Nin          bacteria at the start of treatment (default params.bact.Nin)
%       .courseEnd_h  when the prescribed course ends (default 168 = 7 days)
%   doses   : table time_h, amount_mg, form ('IR'/'XR'), one row per dose
%             actually taken. Stream C makes this from the regimen + adherence.
%   rs      : RandStream. Use the same seed for the IR and XR run of a
%             patient so the two arms are paired. Default: global stream.
%
%   outcome : struct
%       .status   'cured' | 'sensitive_failure' | 'resistant_failure'
%       .S_end, .R_end, .P_end   cell counts at courseEnd_h + tFollow
%       .t_clear  first time total bacteria < Ndet (h), NaN if never
%   traj    : (optional) struct with t, C, S, R, P for plotting
%
% Kaya's params are only read here, never changed: the patient's MIC is
% applied to a local copy.

if ~isfield(params, 'bact'), params = bact_params(params); end
if nargin < 4 || isempty(rs), rs = RandStream.getGlobalStream; end
b = params.bact;

% ---- patient-specific copy of the parameters ----
micMult   = getf(patient, 'micMult', 1);
params.pd.S.zMIC = params.pd.S.zMIC * micMult;
params.pd.R.zMIC = params.pd.R.zMIC * micMult;
params.bact.kI   = getf(patient, 'kI', b.kI);
Nin              = getf(patient, 'Nin', b.Nin);
courseEnd        = getf(patient, 'courseEnd_h', 168);
t_end            = courseEnd + b.tFollow;

% ---- drug concentration (Step 1) ----
[t, C] = pk_conc(params, doses, t_end);

% ---- starting bacteria: a few resistant mutants already exist ----
R0 = poisson_rs(rs, b.mu * Nin);            % mutation-selection balance, ~1 cell
P0 = round(b.fP0 * Nin);
S0 = Nin - R0 - P0;

% ---- bacteria (Step 3) ----
[S, R, P] = bact_run(params, t, C, S0, R0, P0, rs);

% ---- classify ----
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
% field of s if it exists and is not empty, else the default
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
