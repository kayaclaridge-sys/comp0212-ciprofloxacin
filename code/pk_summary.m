function out = pk_summary(t, C, p)
% day 7 numbers like the label: [Cmax AUC24 thalf Tmax]

last = t >= 144;
tl = t(last); Cl = C(last);

[Cmax, i] = max(Cl);
AUC = trapz(tl, Cl);
Tmax = mod(tl(i) - 144, 12);   % time after the dose, mod 12 cos IR has 2 peaks a day

% half life of the slow tail, from the 2 compartment rates
k10 = p(3)/p(2); k12 = p(4)/p(2); k21 = p(4)/p(5);
s = k10 + k12 + k21;
beta = (s - sqrt(s^2 - 4*k10*k21)) / 2;
thalf = log(2) / beta;

out = [Cmax AUC thalf Tmax];
end