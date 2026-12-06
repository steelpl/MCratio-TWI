function C = cov(X, varargin)
% Octave shim (test only): MATLAB cov(X) / cov(X, 'omitrows') for a matrix.
if any(strcmpi(varargin, 'omitrows'))
    X = X(~any(isnan(X), 2), :);
end
n = size(X, 1);
Xc = X - mean(X, 1);
C = (Xc' * Xc) / (n - 1);
end
