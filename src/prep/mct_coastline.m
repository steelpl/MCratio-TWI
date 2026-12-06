function M = mct_coastline(DS)
%MCT_COASTLINE Classify cells as water (0), land (1) or waterside (2).
%
%   M = MCT_COASTLINE(DS) is a vectorised, bit-identical replacement for the
%   legacy coastline.m. If DS is 3-D (rows x cols x time), a cell is land
%   when it has at least one valid value over time. If DS is 2-D it is used
%   directly as the land/water map. A non-zero cell with at least one of its
%   8 neighbours equal to 0 is labelled 2 (waterside).
%
%   Boundary handling reproduces the legacy loop exactly: at the first
%   row/column the "previous" neighbour wraps to the last row/column,
%   whereas at the last row/column the "next" neighbour is clamped to the
%   last row/column. The legacy loop needed ~1e5-1e6 scalar iterations per
%   call over the Australian grid; this version is a handful of array ops.

if size(DS, 3) >= 2
    L = single(~isnan(mct_nanmean(DS, 3)));
else
    L = DS;
end

[nr, nc] = size(L);
rl = [nr, 1:nr-1];  rh = [2:nr, nr];
cl = [nc, 1:nc-1];  ch = [2:nc, nc];

Z = (L == 0);
nb = Z(rl, :) | Z(rh, :) | Z(:, cl) | Z(:, ch) | ...
     Z(rl, cl) | Z(rl, ch) | Z(rh, cl) | Z(rh, ch);

M = L;
M(nb & (L ~= 0)) = 2;
end
