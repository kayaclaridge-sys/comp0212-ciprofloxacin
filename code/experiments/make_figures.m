clear; clc; close all;
addpath(genpath('code'))
R = 'results/';   % tables in
F = 'figures/';   % pictures out

% experiment 1 - failure rate per arm, wilson 95% interval
T = readtable([R 'exp1.csv']);
figure
bar(T.rate); hold on
errorbar(1:2, T.rate, T.rate - T.rate_lo, T.rate_hi - T.rate, 'k.')
xticklabels({'IR 500 mg q12h, \pi = 0.813', 'XR 1000 mg q24h, \pi = 0.937'})
ylabel('Treatment failure (%)')
title(sprintf('Experiment 1, n = %d paired patients', T.n(1)))
exportgraphics(gcf, [F 'fig_exp1.png'], 'Resolution', 200)

% break-even - XR failure against XR adherence, IR as a band
T = readtable([R 'breakeven.csv']);
figure
x = T.pi(2:end);
errorbar(x, T.rate(2:end), T.rate(2:end) - T.rate_lo(2:end), T.rate_hi(2:end) - T.rate(2:end), 'o-'); hold on
yline(T.rate(1), 'r-'); yline(T.rate_lo(1), 'r--'); yline(T.rate_hi(1), 'r--')
xlabel('XR adherence \pi'); ylabel('Treatment failure (%)')
legend('XR (95% CI)', 'IR at \pi = 0.813', 'IR 95% CI')
title('Break-even adherence')
exportgraphics(gcf, [F 'fig_breakeven.png'], 'Resolution', 200)

% experiment 2 - failure against late-dose cut-off theta
figure
s = {'BID', 'QD'};
for k = 1:2
    T = readtable([R 'late_doses_' s{k} '.csv']);
    subplot(1, 2, k)
    errorbar(1:height(T), T.rate, T.rate - T.rate_lo, T.rate_hi - T.rate, 'o')
    xticks(1:height(T)); xticklabels(string(T.theta)); xlim([0.5 height(T)+0.5])
    xlabel('\theta, take a late dose if less than \theta h late'); ylabel('Treatment failure (%)')
    title(s{k})
end
exportgraphics(gcf, [F 'fig_late_doses.png'], 'Resolution', 200)

% sensitivity - XR - IR difference per setting
T = readtable([R 'sensitivity.csv']);
figure
y = height(T):-1:1;
errorbar(T.diff, y, T.diff - T.diff_lo, T.diff_hi - T.diff, 'horizontal', 'o'); hold on
xline(0, 'k--')
yticks(sort(y)); yticklabels(flip(T.setting)); ylim([0.5 height(T)+0.5])
xlabel('XR - IR failure (percentage points, 95% CI)')
title('Sensitivity analysis')
exportgraphics(gcf, [F 'fig_sensitivity.png'], 'Resolution', 200)
