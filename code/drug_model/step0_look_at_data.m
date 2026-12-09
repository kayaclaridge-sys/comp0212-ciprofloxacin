% step 0 - load data + look at it

clear; clc; close all;

%% pk targets from label (table 5)
pk = readtable('data/pk_targets.csv');
disp(pk)

%% time kill data
tk = readtable('data/CIPCST_clean.csv');
% only measurements, no colistin, just strains 347 + 378
keep = tk.EVID == 0 & tk.CSTXMIC == 0 & (tk.FSTRAIN == 347 | tk.FSTRAIN == 378);
tk = tk(keep, :);
disp(height(tk)) % should be 1816

%% sensitive (347)
S = tk(tk.FSTRAIN == 347, :);
levels = unique(S.CIPXMIC);
colours = turbo(numel(levels)); % default colours repeat after 7

figure; hold on
for i = 1:numel(levels)
    rows = S.CIPXMIC == levels(i);
    plot(S.TIME(rows), S.DV(rows), 'o', 'Color', colours(i,:), ...
        'DisplayName', sprintf('%g X MIC', levels(i)))
end
xlabel('Time (h)'); ylabel('log_{10} CFU/mL');
title('Sensitive strain (MG1655)'); legend('Location', 'eastoutside')
% bottom rows (0.5, 1) = below detection, not real

%% resistant (378) - same thing
R = tk(tk.FSTRAIN == 378, :);
levels = unique(R.CIPXMIC);
colours = turbo(numel(levels));

figure; hold on
for i = 1:numel(levels)
    rows = R.CIPXMIC == levels(i);
    plot(R.TIME(rows), R.DV(rows), 'o', 'Color', colours(i,:), ...
        'DisplayName', sprintf('%g X MIC', levels(i)))
end
xlabel('Time (h)'); ylabel('log_{10} CFU/mL');
title('Resistant strain (gyrA S83L)'); legend('Location', 'eastoutside')