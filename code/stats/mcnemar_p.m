function p = mcnemar_p(n10, n01)
% exact mcnemar test, two sided
% if the arms were equal, n10 ~ binomial(n10 + n01, 0.5)
% logs so big counts don't overflow nchoosek
m = n10 + n01;
if m == 0, p = 1; return, end
j = 0:min(n10, n01);
logC = gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1);
p = min(1, 2 * sum(exp(logC - m*log(2))));
end
