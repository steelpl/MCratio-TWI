function h = mct_ttest2_right(x, y, alpha)
%MCT_TTEST2_RIGHT One-sided (right-tail) pooled-variance two-sample t-test.
%
%   H = MCT_TTEST2_RIGHT(X, Y, ALPHA) tests H0: mean(X) = mean(Y) against
%   H1: mean(X) > mean(Y) and returns 1 (reject), 0 (do not reject) or NaN
%   (test undefined, e.g. an empty sample). Equivalent to
%   TTEST2(X, Y, 'Tail', 'right', 'Alpha', ALPHA) in MATLAB, which is used
%   directly when available; the fallback needs no toolbox.

if nargin < 3, alpha = 0.05; end
x = x(~isnan(x)); y = y(~isnan(y));
nx = numel(x); ny = numel(y);
if nx == 0 || ny == 0
    h = NaN;          % MATLAB ttest2 returns NaN for an empty sample
    return
end

if exist('ttest2', 'file') == 2 && nx + ny > 2
    h = ttest2(x(:), y(:), 'Tail', 'right', 'Alpha', alpha);
    return
end

df = nx + ny - 2;
if df <= 0
    h = NaN;
    return
end
sp = sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / df);
d = mean(x) - mean(y);
t = d / (sp * sqrt(1/nx + 1/ny));
if isnan(t)
    h = NaN;
    return
end
% Right-tail p-value from the Student t CDF via the incomplete beta function
if isinf(t)
    p = double(t < 0);
else
    pt = 0.5 * betainc(df / (df + t^2), df / 2, 0.5);   % P(T > |t|)
    if t >= 0, p = pt; else, p = 1 - pt; end
end
h = double(p <= alpha);
end
