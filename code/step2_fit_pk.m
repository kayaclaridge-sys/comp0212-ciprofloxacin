clear; clc; close all;

pk = readtable('data/pk_targets.csv');
target_IR = [pk.Cmax_mgL(1) pk.AUC24_mghL(1) pk.thalf_h(1)];
target_XR = [pk.Cmax_mgL(2) pk.AUC24_mghL(2) pk.thalf_h(2)];

p0 = [1.4 100 41 15 80 3 0.5];   % starting guesses [ka V1 CL Q V2 ka1 ka2]

% fit logs so nothing goes negative
cost = @(lp) pk_cost(exp(lp), target_IR, target_XR);
lp = fminsearch(cost, log(p0));
p = exp(lp);

disp(array2table(p, 'VariableNames', {'ka','V1','CL','Q','V2','ka1','ka2'}))

% compare to label
[tI, CI] = pk_model(p, 'IR');
[tX, CX] = pk_model(p, 'XR');
mI = pk_summary(tI, CI, p);
mX = pk_summary(tX, CX, p);
fprintf('IR  Cmax %.2f (2.06)  AUC %.2f (17.04)  thalf %.2f (5.66)  Tmax %.1f (2)\n', mI)
fprintf('XR  Cmax %.2f (3.11)  AUC %.2f (16.83)  thalf %.2f (6.31)  Tmax %.1f (2)\n', mX)

figure
plot(tI, CI, tX, CX)
xlim([144 168])
xlabel('Time (h)'); ylabel('Conc (mg/L)'); legend('IR 500 q12h', 'XR 1000 q24h')
title('Fitted model, day 7')

save('pk_fit.mat', 'p')
function err = pk_cost(p, target_IR, target_XR)
% how far off from the label, Tmax left out
[t, C] = pk_model(p, 'IR'); mI = pk_summary(t, C, p);
[t, C] = pk_model(p, 'XR'); mX = pk_summary(t, C, p);
err = sum(log(mI(1:3) ./ target_IR).^2) + sum(log(mX(1:3) ./ target_XR).^2);
end