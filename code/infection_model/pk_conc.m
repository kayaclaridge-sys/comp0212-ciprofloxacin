function [t, C1, C2] = pk_conc(params, doses, t_end, dt)
% stream B - drug conc from the doses actually taken
% same 2 compartment model as pk_model.m but driven by a doses table
% doses = table time_h, amount_mg, form ('IR' or 'XR'), missed dose = no row
% returns blood C1 (drives killing) and tissue C2 in mg/L on t = 0:dt:t_end

if nargin < 4, dt = 0.05; end   % same output step as pk_model
p = params.pk;

% y = [gut IR, gut XR fast, gut XR slow, C1, C2]
% linear so dy/dt = M*y, exact step is y(t+h) = expm(M*h)*y(t), no ode45 needed
M = zeros(5);
M(1,1) = -p.ka;
M(2,2) = -p.ka1;
M(3,3) = -p.ka2;
M(4,1:3) = [p.ka p.ka1 p.ka2] / p.V1;
M(4,4) = -p.CL/p.V1 - p.Q/p.V1;
M(4,5) = p.Q/p.V1;
M(5,4) = p.Q/p.V2;
M(5,5) = -p.Q/p.V2;
E = expm(M*dt);   % one grid step

% doses in time order
[td, idx] = sort(doses.time_h(:));
Dd = doses.amount_mg(:);  Dd = Dd(idx);
fd = upper(cellstr(doses.form(:)));  fd = fd(idx);

t = (0:dt:t_end)';
n = numel(t);
Y = zeros(n, 5);
y = zeros(5, 1);
k = 1;   % next dose

[y, k] = give_doses(y, k, 0);   % doses at t = 0
Y(1,:) = y';
for i = 2:n
    if k <= numel(td) && td(k) <= t(i)
        % dose inside this step - step exactly to each dose time
        tc = t(i-1);
        while k <= numel(td) && td(k) <= t(i)
            y = expm(M*(td(k) - tc)) * y;
            tc = td(k);
            [y, k] = give_doses(y, k, tc);
        end
        y = expm(M*(t(i) - tc)) * y;
    else
        y = E * y;
    end
    Y(i,:) = y';
end
C1 = Y(:,4);
C2 = Y(:,5);

    function [y, k] = give_doses(y, k, tnow)
        % put every dose due at tnow into the gut
        while k <= numel(td) && td(k) <= tnow
            D = p.F * Dd(k);
            if strcmp(fd{k}, 'IR')
                y(1) = y(1) + D;
            elseif strcmp(fd{k}, 'XR')
                y(2) = y(2) + p.ffast*D;       % xr 35% fast
                y(3) = y(3) + (1 - p.ffast)*D; % 65% slow
            else
                error('pk_conc: form must be IR or XR, got %s', fd{k});
            end
            k = k + 1;
        end
    end
end
