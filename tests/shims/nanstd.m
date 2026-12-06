function s = nanstd(x, flag, dim)
% Octave shim (test only): legacy NANSTD(X, [], DIM) with N-1 normalisation.
if nargin < 2 || isempty(flag), flag = 0; end
if nargin < 3
    dim = find(size(x) ~= 1, 1); if isempty(dim), dim = 1; end
end
nans = isnan(x); n = sum(~nans, dim);
mu = nanmean(x, dim);
d = x - mu; d(nans) = 0;
if flag == 0, den = max(n - 1, 1); else, den = n; end
den(n == 0) = NaN;
s = sqrt(sum(d.^2, dim) ./ den);
end
