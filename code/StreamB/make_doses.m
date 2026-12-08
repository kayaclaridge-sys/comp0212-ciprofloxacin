function doses = make_doses(time_h, amount_mg, form)
% stream B - build the doses table for pk_conc / simulate
% eg make_doses([0 24 72], 1000, 'XR')   % missed the 48 h dose
% amount_mg and form can be one value or one per dose

time_h = time_h(:);
n = numel(time_h);
if isscalar(amount_mg), amount_mg = repmat(amount_mg, n, 1); end
if ischar(form), form = repmat({form}, n, 1); end
amount_mg = amount_mg(:);
form = cellstr(form(:));

if exist('table', 'file') || exist('table', 'builtin') || exist('table', 'class')
    doses = table(time_h, amount_mg, form);
else
    % octave has no tables, same fields in a struct
    doses = struct('time_h', time_h, 'amount_mg', amount_mg);
    doses.form = form;
end
end
