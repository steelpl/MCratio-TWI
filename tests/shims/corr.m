function R = corr(varargin)
% Octave shim (test only) for the MATLAB Statistics Toolbox CORR subset used
% here: corr(X), corr(X,Y) with 'type' ('Pearson'|'Spearman') and
% 'rows' ('all'|'pairwise'). Pairwise deletion is done per column pair.
X = varargin{1}; Y = []; k = 2;
if nargin >= 2 && isnumeric(varargin{2}), Y = varargin{2}; k = 3; end
type = 'pearson'; rows = 'all';
while k < nargin
    switch lower(varargin{k})
        case 'type', type = lower(varargin{k+1});
        case 'rows', rows = lower(varargin{k+1});
    end
    k = k + 2;
end
self = isempty(Y);
if self, Y = X; end
R = NaN(size(X,2), size(Y,2));
for i = 1:size(X,2)
    for j = 1:size(Y,2)
        x = X(:,i); y = Y(:,j);
        if strcmp(rows, 'pairwise')
            ok = ~isnan(x) & ~isnan(y); x = x(ok); y = y(ok);
        end
        if numel(x) < 2, continue; end
        if strcmp(type, 'spearman'), x = rank_(x); y = rank_(y); end
        x = x - mean(x); y = y - mean(y);
        R(i,j) = sum(x.*y) / sqrt(sum(x.^2) * sum(y.^2));
    end
end
end
function r = rank_(x)
[s, i] = sort(x); r = zeros(size(x)); n = numel(x); k = 1;
while k <= n
    m = k; while m < n && s(m+1) == s(k), m = m + 1; end
    r(i(k:m)) = (k + m) / 2; k = m + 1;
end
end
