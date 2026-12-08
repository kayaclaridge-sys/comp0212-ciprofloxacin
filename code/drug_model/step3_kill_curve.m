clear; clc; close all;

tk = readtable('data/CIPCST_clean.csv');
tk = tk(tk.EVID == 0 & tk.CSTXMIC == 0, :);   % measurements, cipro only

W = 1;                  % first hour only (like regoes 2004)
strains = [347 378];    % sensitive, resistant
mics = [0.023 0.38];    % mg/L
names = {'Sensitive', 'Resistant'};

figure; hold on
for s = 1:2
    % this strain, first hour, no below-detection points
    d = tk(tk.FSTRAIN == strains(s) & tk.TIME <= W & tk.BLOQ == 0, :);
    levels = unique(d.CIPXMIC);
    rate = zeros(size(levels));

    for i = 1:numel(levels)
        rows = d.CIPXMIC == levels(i);
        b = polyfit(d.TIME(rows), d.DV(rows), 1);   % straight line, b(1) is slope
        rate(i) = b(1) * log(10);                   % log10/h -> per h
    end

    out(s).conc = levels * mics(s);   % x MIC -> mg/L
    out(s).rate = rate;

    semilogx(levels(2:end), rate(2:end), 'o-', 'DisplayName', names{s})   % skip 0, cant log it
end
yline(0, '--', 'HandleVisibility', 'off')
set(gca, 'XScale', 'log')   % hold on stops semilogx doing it
xlabel('Drug (x MIC)'); ylabel('Net growth rate (per h)');
legend; title('Growth/kill rate in first hour')

%% step 4 - fit regoes kill function to the slopes
% q = [psimax psimin kappa zMIC]
regoes = @(q, C) q(1) - (q(1) - q(2)) .* (C/q(4)).^q(3) ./ ((C/q(4)).^q(3) - q(2)/q(1));

% psimin has to be neg, kappa + zMIC pos
unpack = @(x) [x(1), -exp(x(2)), exp(x(3)), exp(x(4))];

cols = lines(2);
pd = zeros(2, 4);
figure; hold on
for s = 1:2
    C = out(s).conc; r = out(s).rate;
    cost = @(x) sum((regoes(unpack(x), C) - r).^2);
    x0 = [1.5, log(10), log(2), log(0.3*mics(s))];   % starting guess
    pd(s,:) = unpack(fminsearch(cost, x0));

    fprintf('%s: psimax %.2f  psimin %.2f  kappa %.2f  zMIC %.4f mg/L (%.2f x MIC)\n', ...
        names{s}, pd(s,:), pd(s,4)/mics(s))

    Cf = logspace(log10(C(2)), log10(C(end)), 200);   % smooth line for plotting
    plot(C(2:end), r(2:end), 'o', 'Color', cols(s,:), 'HandleVisibility', 'off')
    plot(Cf, regoes(pd(s,:), Cf), '-', 'Color', cols(s,:), 'DisplayName', names{s})
end
set(gca, 'XScale', 'log'); yline(0, '--', 'HandleVisibility', 'off')
xlabel('Drug (mg/L)'); ylabel('Net growth rate (per h)')
legend; title('Fitted kill curves')

%% validation - model lines over the raw data
% slopes only used first hour so 1-4 h is a real test
figure
tiledlayout(1, 2)
tt = linspace(0, 4, 50);

for s = 1:2
    nexttile; hold on
    d = tk(tk.FSTRAIN == strains(s) & tk.TIME <= 4, :);
    levels = unique(d.CIPXMIC);
    colours = turbo(numel(levels));

    for i = 1:numel(levels)
        rows = d.CIPXMIC == levels(i);
        plot(d.TIME(rows), d.DV(rows), 'o', 'Color', colours(i,:), 'HandleVisibility', 'off')

        start = mean(d.DV(rows & d.TIME == 0));        % avg starting count
        rate = regoes(pd(s,:), levels(i) * mics(s));   % model rate at this conc
        plot(tt, start + rate/log(10) * tt, '-', 'Color', colours(i,:), ...
            'DisplayName', sprintf('%g X MIC', levels(i)))
    end

    xline(1, ':', 'HandleVisibility', 'off')   % fit window ends here
    ylim([0 10]); xlabel('Time (h)'); ylabel('log_{10} CFU/mL'); title(names{s})
end
legend('Location', 'eastoutside')