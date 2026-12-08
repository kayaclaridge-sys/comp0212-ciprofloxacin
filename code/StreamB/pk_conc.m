function [t, C1, C2] = pk_conc(params, doses, t_end, dt)
% PK_CONC  Drug concentration over time from the doses actually taken.
%
%   [t, C1, C2] = pk_conc(params, doses, t_end, dt)
%
%   params : struct from fit_params(), uses params.pk
%   doses  : table with columns time_h, amount_mg, form ('IR' or 'XR')
%            one row per dose actually taken (a missed dose = no row)
%   t_end  : simulate from 0 to t_end hours
%   dt     : output grid step in hours (default 0.05)
%
%   t      : time grid 0:dt:t_end (column, h)
%   C1     : blood concentration on that grid (mg/L)  <- drives killing
%   C2     : tissue concentration (mg/L)
%
% Model (same as Kaya's pk_model.m, but dose-driven):
%   states y = [A_IR; A_fast; A_slow; C1; C2]   (gut amounts in mg, conc in mg/L)
%   IR dose D :  A_IR   += F*D
%   XR dose D :  A_fast += F*ffast*D,  A_slow += F*(1-ffast)*D
%   dA_IR/dt   = -ka *A_IR
%   dA_fast/dt = -ka1*A_fast
%   dA_slow/dt = -ka2*A_slow
%   dC1/dt = (ka*A_IR + ka1*A_fast + ka2*A_slow)/V1 - CL/V1*C1 - Q/V1*(C1-C2)
%   dC2/dt = Q/V2*(C1-C2)
%
% The system is linear (dy/dt = M*y), so between doses the exact solution
% is y(t+h) = expm(M*h)*y(t). No ODE solver needed, and it is fast.

if nargin < 4, dt = 0.05; end
p = params.pk;

% ---- the matrix M in dy/dt = M*y ----
M = zeros(5);
M(1,1) = -p.ka;
M(2,2) = -p.ka1;
M(3,3) = -p.ka2;
M(4,1:3) = [p.ka, p.ka1, p.ka2] / p.V1;
M(4,4) = -p.CL/p.V1 - p.Q/p.V1;
M(4,5) =  p.Q/p.V1;
M(5,4) =  p.Q/p.V2;
M(5,5) = -p.Q/p.V2;

E = expm(M*dt);            % one grid step, reused every step

% ---- the doses, sorted by time ----
td = doses.time_h(:);
Dd = doses.amount_mg(:);
fd = upper(cellstr(doses.form(:)));   % works for cell, string or categorical
[td, order] = sort(td);
Dd = Dd(order);
fd = fd(order);

% ---- march along the grid ----
t  = (0:dt:t_end)';
n  = numel(t);
Y  = zeros(n, 5);
y  = zeros(5, 1);
k  = 1;                    % next dose to give

% doses at exactly t = 0 go in before the first grid point is stored
[y, k] = give_doses(y, k, 0);
Y(1,:) = y';

for i = 2:n
    t0 = t(i-1);
    t1 = t(i);
    if k <= numel(td) && td(k) <= t1
        % a dose falls inside this step: step exactly to each dose time
        tc = t0;
        while k <= numel(td) && td(k) <= t1
            y  = expm(M*(td(k) - tc)) * y;
            tc = td(k);
            [y, k] = give_doses(y, k, tc);
        end
        y = expm(M*(t1 - tc)) * y;
    else
        y = E * y;         % ordinary step, no dose
    end
    Y(i,:) = y';
end

C1 = Y(:,4);
C2 = Y(:,5);

    function [y, k] = give_doses(y, k, tnow)
        % add every dose scheduled at time tnow into the gut
        while k <= numel(td) && td(k) <= tnow
            D = p.F * Dd(k);
            if strcmp(fd{k}, 'IR')
                y(1) = y(1) + D;
            elseif strcmp(fd{k}, 'XR')
                y(2) = y(2) + p.ffast * D;
                y(3) = y(3) + (1 - p.ffast) * D;
            else
                error('pk_conc: dose form must be IR or XR, got %s', fd{k});
            end
            k = k + 1;
        end
    end
end
