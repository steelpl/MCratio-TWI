function [N_est, a_est] = mct_snr_est(ExxT, Ey2, iters, lambda)
%MCT_SNR_EST Estimate noise-to-signal matrix N and scaling vector a (SNRopt).
%
%   [N, A] = MCT_SNR_EST(EXXT, EY2) with EXXT the p x p covariance of the
%   (centred) products and EY2 the signal power. Projected sub-gradient
%   descent on || offdiag(C - a*a') ||_1 with C = EXXT / EY2.
%
%   Vectorised version of legacy/SNRest.m: the inner loop over j is
%   vectorised; the summation order over k is kept so that the result is
%   bit-identical. Note: with a fixed step the iteration oscillates rather
%   than converges, so the output is sensitive to round-off (see README).
%
%   Reference: Kim, S., Sharma, A., Liu, Y. Y., and Young, S. I. (2022).
%   Rethinking satellite data merging: from averaging to SNR optimization.
%   IEEE Trans. Geosci. Remote Sens., 60, 1-15, doi:10.1109/TGRS.2021.3107028
%   (canonical code: steelpl/SNR-opt-MR)

if nargin < 3 || isempty(iters), iters = 5000; end
if nargin < 4 || isempty(lambda), lambda = 0.01; end

C = ExxT / Ey2;
P = size(C, 1);
beta = 0.5 * min(diag(C));

[V, D] = eig(C - beta * eye(P));
a_est = V(:, end) * sqrt(D(end));
a_est = a_est .* sign(a_est);
step = lambda / norm(a_est);
offdiag = ~eye(P);
dC = diag(C);

for it = 1:iters
    S = sign(a_est * a_est.' - C) .* offdiag;
    % accumulate over k in the legacy order (vectorised over j); a BLAS
    % product S*a_est changes the rounding and, because the fixed-step
    % sub-gradient iteration does not converge, the final a by up to ~5%
    grad = zeros(P, 1);
    for k = 1:P
        grad = grad + S(:, k) * a_est(k);
    end
    a_est = a_est - step * grad;
    a_est = a_est - sign(a_est) .* sqrt(max(a_est.^2 - dC, 0));
end

N_est = C - a_est * a_est.';
end
