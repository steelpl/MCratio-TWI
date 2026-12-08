function R = mct_corr(X, Y, corrType)
%MCT_CORR Pairwise-deletion correlation, as CORR(X, Y, 'type', T, 'rows', 'pairwise').
%
%   R = MCT_CORR(X)            correlation matrix of the columns of X (Pearson)
%   R = MCT_CORR(X, Y)         correlations between columns of X and of Y
%   R = MCT_CORR(X, Y, TYPE)   TYPE = 'Pearson' (default) or 'Spearman'
%
%   Calls CORR when the Statistics and Machine Learning Toolbox is
%   available (mct_toolbox('stats')); otherwise computes the same quantity
%   in base MATLAB: for each column pair the rows where either value is NaN
%   are dropped, Spearman uses average ranks for ties, and pairs with fewer
%   than two common values give NaN.

if nargin < 2, Y = []; end
if nargin < 3 || isempty(corrType), corrType = 'Pearson'; end
self = isempty(Y);

if mct_toolbox('stats')
    if self
        R = corr(X, 'type', corrType, 'rows', 'pairwise');
    else
        R = corr(X, Y, 'type', corrType, 'rows', 'pairwise');
    end
    return
end

spearman = strcmpi(corrType, 'Spearman');
if ~spearman && ~strcmpi(corrType, 'Pearson')
    error('mct:corr:type', 'Unsupported correlation type "%s".', corrType);
end
if self, Y = X; end
p = size(X, 2); q = size(Y, 2);
R = NaN(p, q);
vX = ~isnan(X); vY = ~isnan(Y);
for j = 1:q
    if self, i0 = j; else, i0 = 1; end
    for i = i0:p
        ok = vX(:, i) & vY(:, j);
        if nnz(ok) < 2, continue; end
        a = X(ok, i); b = Y(ok, j);
        if spearman, a = avg_rank(a); b = avg_rank(b); end
        a = a - mean(a); b = b - mean(b);
        r = (a.' * b) / sqrt((a.' * a) * (b.' * b));
        if r > 1, r = 1; elseif r < -1, r = -1; end   % NaN (constant input) stays NaN
        R(i, j) = r;
    end
end
if self                                  % lower triangle computed: mirror it
    R = tril(R) + tril(R, -1).';
    for i = 1:p
        if ~isnan(R(i, i)), R(i, i) = 1; end
    end
end
end


function r = avg_rank(x)
[s, idx] = sort(x);
n = numel(x);
r = zeros(n, 1);
k = 1;
while k <= n
    m = k;
    while m < n && s(m + 1) == s(k)
        m = m + 1;
    end
    r(idx(k:m)) = (k + m) / 2;
    k = m + 1;
end
end
