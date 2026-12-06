function m = nanmean(x, dim)
% Octave shim (test only): legacy Statistics Toolbox NANMEAN.
if nargin < 2
    dim = find(size(x) ~= 1, 1); if isempty(dim), dim = 1; end
end
nans = isnan(x); x(nans) = 0;
n = sum(~nans, dim); n(n == 0) = NaN;
m = sum(x, dim) ./ n;
end
