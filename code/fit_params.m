function params = fit_params()
% stream A hand over - my fitted numbers
% pk from step2_fit_pk.m, kill curve from step3_kill_curve.m

% pk - 2 compartment, fit to cipro xr label table 5
params.pk.ka    = 1.3597;    % /h, IR absorption
params.pk.ka1   = 3.6994;    % /h, XR fast part
params.pk.ka2   = 0.52909;   % /h, XR slow part
params.pk.ffast = 0.35;      % XR fraction fast (label)
params.pk.F     = 0.7;       % bioavailability (label)
params.pk.CL    = 41.33;     % L/h
params.pk.V1    = 96.667;    % L, blood
params.pk.Q     = 15.059;    % L/h, blood <-> tissue
params.pk.V2    = 86.556;    % L, tissue

% kill curve - regoes, zhao 2024 first hour slopes
params.pd.S = struct('psimax', 1.5465, 'psimin', -10.4513, 'kappa', 1.4153, 'zMIC', 0.0068);
params.pd.R = struct('psimax', 1.5784, 'psimin', -10.0097, 'kappa', 1.1791, 'zMIC', 0.0841);
end