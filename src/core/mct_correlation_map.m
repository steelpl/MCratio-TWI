function R = mct_correlation_map(Q, SIG, corrType)
%MCT_CORRELATION_MAP Correlation between discharge and every cell of an MC ratio cube.
%
%   R = MCT_CORRELATION_MAP(Q, SIG, CORRTYPE) returns a rows x cols map of
%   CORR(Q, SIG(r,c,:), 'type', CORRTYPE, 'rows', 'pairwise').
%
%   One vectorised CORR call replaces the legacy double loop over cells.
%   CORR with 'rows','pairwise' treats each column pair separately, so the
%   result is identical to the per-cell calls.

if nargin < 3, corrType = 'Pearson'; end
[nr, nc, nT] = size(SIG);
X = reshape(SIG, nr * nc, nT).';     % time x cells
R = corr(Q(:), X, 'type', corrType, 'rows', 'pairwise');
R = reshape(R, nr, nc);
end
