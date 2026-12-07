clear; clc;
params = fit_params();
disp(params.pk); disp(params.pd.S); disp(params.pd.R)

% check the numbers still give the label values
pk = params.pk;
p = [pk.ka pk.V1 pk.CL pk.Q pk.V2 pk.ka1 pk.ka2];
[t, C] = pk_model(p, 'IR');
m = pk_summary(t, C, p);
fprintf('IR Cmax %.2f (should be 2.06)\n', m(1))