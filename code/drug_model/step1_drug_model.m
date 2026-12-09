clear; clc; close all;

% guesses for now
ka = 1.4;    % /h
V1 = 100;    % L
CL = 41;     % L/h, from AUC = F*dose/CL
Q  = 15;     % L/h
V2 = 80;     % L

[t, C] = pk_model([ka V1 CL Q V2 0 0], 'IR');   % 500 mg q12h for 1 week, ka1 ka2 unused for IR

figure
plot(t, C)
xlabel('Time (h)'); ylabel('Conc (mg/L)'); title('IR 500 mg q12h')

% compare last day to label 
last = t >= 144;
fprintf('Cmax %.2f (label 2.06)\n', max(C(last)))
fprintf('AUC24 %.2f  (label 17.04)\n', trapz(t(last), C(last)))