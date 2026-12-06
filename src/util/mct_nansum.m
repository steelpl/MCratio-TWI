function s = mct_nansum(X, dim)
%MCT_NANSUM Sum ignoring NaN (same algorithm as the legacy NANSUM).
if nargin < 2
    dim = find(size(X) ~= 1, 1);
    if isempty(dim), dim = 1; end
end
X(isnan(X)) = 0;
s = sum(X, dim);
end
