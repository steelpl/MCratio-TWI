function s = mct_nanstd(X, dim)
%MCT_NANSTD Sample standard deviation (N-1) ignoring NaN, as NANSTD(X,[],DIM).
%   Uses STD(...,'omitnan') where supported (MATLAB R2015a+, Octave 8 with
%   the statistics package); otherwise falls back to an explicit formula.
try
    s = std(X, 0, dim, 'omitnan');
catch
    nans = isnan(X);
    n = sum(~nans, dim);
    mu = mct_nanmean(X, dim);
    D = X - mu;
    D(nans) = 0;
    denom = max(n - 1, 1);
    denom(n == 0) = NaN;
    s = sqrt(sum(D.^2, dim) ./ denom);
end
end
