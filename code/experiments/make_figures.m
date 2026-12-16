clear; clc; close all;
addpath(genpath('code'))
R = 'results/';   % tables in
F = 'figures/';   % pictures out

% big text and thick lines, so the figures stay readable when shrunk in the report
set(groot, 'defaultFigureUnits', 'centimeters', 'defaultFigurePosition', [2 2 16 8], ...
    'defaultAxesFontSize', 13, 'defaultLegendFontSize', 11, 'defaultTextFontSize', 12, ...
    'defaultLineLineWidth', 1.5, 'defaultErrorbarLineWidth', 1.5, 'defaultErrorbarMarkerSize', 7)

% experiment 1 - failures split into both regimens / this regimen only, wilson 95% interval on the total
T = readtable([R 'exp1.csv']);
n = T.n(1);
both = (T.failures(1) - T.n10(2)) / n * 100;   % failed on IR and XR
only = [T.n10(2); T.n01(2)] / n * 100;         % failed on IR only, XR only
figure('Units', 'centimeters', 'Position', [2 2 16 6])
barh([1 2], [both both; only'].', 'stacked'); hold on
errorbar(T.rate, [1 2], T.rate - T.rate_lo, T.rate_hi - T.rate, 'horizontal', 'k.')
text(T.rate_hi + 0.3, [1 2], compose('%.1f%%', T.rate))
set(gca, 'YDir', 'reverse'); yticks([1 2])
yticklabels({'IR, \pi = 0.813', 'XR, \pi = 0.937'})
xlim([0 18]); xlabel('Treatment failure (% of patients, 95% CI)')
legend('failed on both', 'failed on this one only', 'Location', 'northoutside', 'Orientation', 'horizontal')
exportgraphics(gcf, [F 'fig_exp1.png'], 'Resolution', 300)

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
name = {'IR, twice a day', 'XR, once a day'};
for k = 1:2
    T = readtable([R 'late_doses_' s{k} '.csv']);
    subplot(1, 2, k)
    errorbar(1:height(T), T.rate, T.rate - T.rate_lo, T.rate_hi - T.rate, 'o')
    lbl = string(T.theta); lbl(isinf(T.theta)) = "\infty";
    xticks(1:height(T)); xticklabels(lbl); xlim([0.5 height(T)+0.5])
    xlabel('late-dose cut-off \theta (h)'); ylabel('Treatment failure (%)')
    title(name{k})
end
exportgraphics(gcf, [F 'fig_late_doses.png'], 'Resolution', 200)

% XR - IR difference per row, for sensitivity, groups and infection size
T = readtable([R 'sensitivity.csv']);
names = containers.Map( ...
    {'base', 'rho 0.615', 'rho 0', 'f_r 0.75', 'crcl ref 90', 'N0 low 1.9e6', 'N0 high 6.0e8', ...
     'men only', 'women only', 'wP 0.04', 'wP 0.05'}, ...
    {'Base case', 'Stickiness \rho = 0.615 (second study)', 'No stickiness, \rho = 0 (misses scattered)', ...
     'Kidneys'' share of clearance f_r = 0.75', 'Volunteers'' kidney function CrCl_{ref} = 90 mL/min', ...
     'Smaller infection, N_0 = 1.9\times10^6', 'Larger infection, N_0 = 6.0\times10^8', 'Men only', 'Women only', ...
     'Persisters wake slower, w_P = 0.04 h^{-1}', 'Persisters wake faster, w_P = 0.05 h^{-1}'});
T = T(isKey(names, T.setting), :);   % the extra coefficient rows are a table in the report, not in the figure
diff_plot(T, cellfun(@(s) names(s), T.setting, 'UniformOutput', false), '', [F 'fig_sensitivity.png'], true)
T = readtable([R 'groups.csv']);
diff_plot(T, T.group, 'Fixed groups', [F 'fig_groups.png'])
T = readtable([R 'infection_size.csv']);
diff_plot(T, compose('N0 = %.2g', T.N0), 'Starting infection size', [F 'fig_infection_size.png'])

% drug model figures - kaya's fitting scripts redraw them at about the size they appear in the report
% (fig_1cpt is not redrawn here: the one-compartment code behind it is not in the repo)
set(groot, 'defaultFigurePosition', [2 2 9 8], 'defaultAxesFontSize', 11, 'defaultLegendFontSize', 9)
step2_fit_pk       % clears the workspace, so paths are written out below
exportgraphics(gcf, 'figures/fig_pk_fit.png', 'Resolution', 300)
step3_kill_curve   % three figures: first-hour rates, fitted curves, validation
exportgraphics(figure(1), 'figures/fig_kill_rates.png', 'Resolution', 300)
exportgraphics(figure(2), 'figures/fig_kill_fit.png', 'Resolution', 300)
f = figure(3);
f.Position = [2 2 15 11];   % wider, it is shown larger in the report
set(findobj(f, 'Type', 'line', 'Marker', 'o'), 'LineWidth', 0.5)   % thin circles, many overlap
f.Position; drawnow; pause(1)   % let the resize finish before exporting
exportgraphics(f, 'figures/fig_kill_validation.png', 'Resolution', 300)

function diff_plot(T, labels, ttl, file, band)
% one row per setting, top to bottom, 0 = no difference
% band = shade the first row's 95% CI so the other rows can be compared with it
if nargin < 5, band = false; end
figure('Position', [2 2 16 + 10*band, 8 + 4*band])
y = height(T):-1:1;
hold on
if band
    fill([T.diff_lo(1) T.diff_hi(1) T.diff_hi(1) T.diff_lo(1)], [0.5 0.5 height(T)+0.5 height(T)+0.5], ...
        [0.14 0.34 0.77], 'FaceAlpha', 0.12, 'EdgeColor', 'none')
end
up = T.diff > 0;   % rows where IR fails less, drawn in orange
errorbar(T.diff(~up), y(~up), T.diff(~up) - T.diff_lo(~up), T.diff_hi(~up) - T.diff(~up), 'horizontal', 'o', ...
    'Color', [0.14 0.34 0.77], 'MarkerFaceColor', [0.14 0.34 0.77])
if any(up)
    errorbar(T.diff(up), y(up), T.diff(up) - T.diff_lo(up), T.diff_hi(up) - T.diff(up), 'horizontal', 'o', ...
        'Color', [0.85 0.47 0.17], 'MarkerFaceColor', [0.85 0.47 0.17])
end
xline(0, 'k--')
yticks(sort(y)); yticklabels(flip(labels)); ylim([0.5 height(T)+0.5]); grid on; box on
xlabel('XR - IR failure (percentage points, 95% CI)')
if band
    xlim([-9 2]); xticks(-9:2)
    xlabel('XR - IR failure (percentage points, 95% CI)   \leftarrow XR fails less  |  IR fails less \rightarrow')
end
if ~isempty(ttl), title(ttl); end
exportgraphics(gcf, file, 'Resolution', 300)
end
