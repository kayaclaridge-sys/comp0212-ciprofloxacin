function [t, C] = pk_model(p, regimen)
% 2 compartment, IR or XR
% p = [ka V1 CL Q V2 ka1 ka2]

ka = p(1); V1 = p(2); CL = p(3); Q = p(4); V2 = p(5); ka1 = p(6); ka2 = p(7);
F = 0.7;

if strcmp(regimen, 'IR')
    dose = 500; tau = 12; kA = ka; kB = ka; fA = 1;
else
    dose = 1000; tau = 24; kA = ka1; kB = ka2; fA = 0.35;   % xr 35% fast 65% slow
end
ndoses = 7*24/tau;   % 1 week

y = [0 0 0 0];   % gut A, gut B, blood, tissue
t = []; C = [];
for k = 1:ndoses
    y(1) = y(1) + fA*dose;
    y(2) = y(2) + (1-fA)*dose;
    rhs = @(t,y) [ -kA*y(1);
        -kB*y(2);
        F*(kA*y(1) + kB*y(2))/V1 - CL/V1*y(3) - Q/V1*(y(3) - y(4));
        Q/V2*(y(3) - y(4)) ];
    [ts, ys] = ode45(rhs, (k-1)*tau : 0.05 : k*tau, y);   % output every 0.05 h
    t = [t; ts];
    C = [C; ys(:,3)];
    y = ys(end,:);
end
end