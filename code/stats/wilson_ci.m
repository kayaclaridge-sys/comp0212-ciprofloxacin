function [lo, hi] = wilson_ci(k, n)
% wilson 95% interval for k failures in n patients
% better than p +- 1.96 se when failures are rare, never below 0
z = 1.96;
p = k ./ n;
c = (p + z^2 ./ (2*n)) ./ (1 + z^2 ./ n);
h = z * sqrt(p .* (1 - p) ./ n + z^2 ./ (4*n.^2)) ./ (1 + z^2 ./ n);
lo = c - h;
hi = c + h;
lo(k == 0) = 0;   % rounding gives a tiny number otherwise
end
