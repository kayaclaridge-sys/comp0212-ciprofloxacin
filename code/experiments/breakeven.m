clear; clc; close all;
addpath(genpath('code'))

% how far can XR adherence fall before it stops beating IR at 0.813
pop = load_population();
P = bact_params(fit_params());
n = 10000;   % 200 for a quick debug run
piXR = [0.813 0.85 0.875 0.90 0.937 1.0];

arms = {'BID', 0.813, Inf};
names = {'IR 0.813'};
for k = 1:numel(piXR)
    arms(end+1,:) = {'QD', piXR(k), Inf};
    names{end+1} = sprintf('XR %.3f', piXR(k));
end

status = run_pair(arms, n, 2026, pop, P);
T = pair_table(status, names);
T.pi = [0.813; piXR'];
disp(T)
writetable(T, 'results/breakeven.csv')

% break-even = where XR - IR crosses 0
d = T.diff(2:end);
k = find(d(1:end-1) .* d(2:end) <= 0, 1);
if isempty(k)
    disp('XR - IR does not cross 0 in this range')
else
    fprintf('break-even XR adherence about %.3f\n', interp1(d(k:k+1), piXR(k:k+1), 0))
end
