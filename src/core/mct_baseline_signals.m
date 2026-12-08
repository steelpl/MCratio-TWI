function b = mct_baseline_signals(SIG, R_all, LAT, LON, stnLat, stnLon, Nei, basinMask)
%MCT_BASELINE_SIGNALS Reference MC ratio signals used for comparison in the WRR paper.
%
%   B = MCT_BASELINE_SIGNALS(SIG, R_ALL, LAT, LON, STNLAT, STNLON, NEI, BASINMASK)
%
%   B.SIG_Ctr  : MC ratio of the cell containing the station ("Centre")
%   B.SIG_3NEI : mean of the 4 cells nearest to the station ("3NEI",
%                Revilla-Romero et al., 2014)
%   B.SIG_Max  : MC ratio of the cell with the highest R in the window
%                ("Max (overall)"; uses the observed discharge, so it is an
%                upper benchmark, not a usable method)
%   B.R_MaxStn : highest R among cells inside the catchment mask
%   B.rowMax, B.colMax : window position of the max-R cell
%   B.idx3NEI  : linear indices of the 4 nearest cells
%   B.SIG_4    : their MC ratio series (time x 4)

nT = size(SIG, 3);
S = reshape(SIG, [], nT);

b.SIG_Ctr = S(sub2ind(size(R_all), Nei + 1, Nei + 1), :).';

[~, maxIdx] = max(R_all(:));
[b.rowMax, b.colMax] = ind2sub(size(R_all), maxIdx);
b.SIG_Max = S(maxIdx, :).';

Rb = R_all;
Rb(basinMask == 0) = NaN;
b.R_MaxStn = max(Rb(:));

arclen = mct_distance(LAT(:), LON(:), stnLat, stnLon);
[~, ord] = sort(arclen);               % stable, as sortrows(.,2)
b.idx3NEI = ord(1:4);
b.SIG_4 = S(b.idx3NEI, :).';           % time x 4 (input to TC baseline)
b.SIG_3NEI = mct_nanmean(b.SIG_4, 2);
end
