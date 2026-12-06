function [Range, Sill, VAL_bin] = mct_local_correlogram(LAT, LON, SIG, cellSize)
%MCT_LOCAL_CORRELOGRAM Distance-correlation relationship of the MC ratio in a window.
%
%   [RANGE, SILL, VAL_BIN] = MCT_LOCAL_CORRELOGRAM(LAT, LON, SIG, CELLSIZE)
%
%   For all pairs of cells in the window, the Pearson correlation of their
%   MC ratio time series is computed as a function of great-circle distance,
%   averaged in bins of one cell size (deg2km(CELLSIZE) km) and fitted with
%   an exponential model (Section 3.1, Figure 2a). RANGE is the fitted range
%   (km), SILL the sill, VAL_BIN = [bin centre (km), mean correlation].
%
%   Vectorised version of the legacy pair loop: the pair list is still
%   NCHOOSEK(1:n, 2), so pair order and therefore the bin means are the same,
%   but distances come from one vectorised DISTANCE call and correlations from
%   one CORR(X, 'rows', 'pairwise') call instead of ~14,000 scalar calls.
%
%   Diagnostic only: the window size used for extraction is fixed (NEI = 6)
%   and does not depend on RANGE.

n = numel(LAT);
C = nchoosek(1:n, 2);

d = distance(LAT(C(:,1)), LON(C(:,1)), LAT(C(:,2)), LON(C(:,2)));
d = deg2km(d);
d = d(:);

nT = size(SIG, 3);
X = reshape(SIG, n, nT).';
Rm = corr(X, 'rows', 'pairwise');
r = Rm(sub2ind([n n], C(:,1), C(:,2)));

deltaDist = deg2km(cellSize);
edges = (0:deltaDist:max(d)).';
nb = numel(edges) - 1;
VAL_bin = NaN(nb, 2);
for k = 1:nb
    in = edges(k) <= d & edges(k+1) > d;
    VAL_bin(k, :) = [0.5 * (edges(k) + edges(k+1)), mct_nanmean(r(in))];
end

c0 = max(VAL_bin(:, 2));
[Range, Sill] = variogramfit(VAL_bin(:, 1), (c0 - VAL_bin(:, 2)), 50, c0, [], ...
    'model', 'exponential', 'nugget', 0, 'plotit', false);
end
