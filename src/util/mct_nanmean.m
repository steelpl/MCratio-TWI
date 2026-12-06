function m = mct_nanmean(X, dim)
%MCT_NANMEAN Mean ignoring NaN, as NANMEAN(X,DIM). All-NaN slices give NaN.
%   Uses MEAN(...,'omitnan') where supported; otherwise an explicit formula.
if nargin < 2
    dim = find(size(X) ~= 1, 1);
    if isempty(dim), dim = 1; end
end
try
    m = mean(X, dim, 'omitnan');
catch
    nans = isnan(X);
    X(nans) = 0;
    n = sum(~nans, dim);
    n(n == 0) = NaN;
    m = sum(X, dim) ./ n;
end
end
