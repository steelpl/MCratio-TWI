function [wsMask, sigCV] = mct_waterside_mask(SIG, noLines)
%MCT_WATERSIDE_MASK Step 1 of the extraction: mask water bodies and waterside cells.
%
%   [WSMASK, SIGCV] = MCT_WATERSIDE_MASK(SIG, NOLINES)
%
%   SIG     : rows x cols x time MC ratio cube (NaN over water / no data)
%   NOLINES : number of cell lines along water bodies to mask (WRR: 3)
%
%   WSMASK  : 0 = water body, 1 = land (usable), 2 = waterside (masked)
%   SIGCV   : coefficient of variation of the MC ratio time series per cell
%
%   Waterside cells are (i) the NOLINES rings of cells adjoining water and
%   (ii) cells whose CV falls in the upper class of the median-based Otsu
%   segmentation over the whole domain (Section 3.2, Step 1).

if nargin < 2, noLines = 3; end

if noLines >= 1
    wsMask = mct_coastline(SIG);
    for k = 1:noLines-1
        tmp = wsMask;
        tmp(tmp == 2) = 0;
        tmp = mct_coastline(tmp);
        tmp(wsMask == 2) = 2;
        wsMask = tmp;
    end
else
    wsMask = single(~isnan(mct_nanmean(SIG, 3)));
end

sigCV = mct_nanstd(SIG, 3) ./ mct_nanmean(SIG, 3);

highCV = mct_otsu_median_mask(sigCV);
wsMask(highCV) = 2;
end
