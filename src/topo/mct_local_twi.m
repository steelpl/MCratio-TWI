function [basinMaskCoarse, TWIcoarse, errCode] = mct_local_twi(LAT_I, LON_I, latD_all, lonD_all, DEM, lon, lat, area)
%MCT_LOCAL_TWI Coarse-scale TWI and catchment mask for a station window (TopoToolbox).
%
%   [BASINMASK, TWI, ERRCODE] = MCT_LOCAL_TWI(LAT_I, LON_I, LATD, LOND, DEM, LON, LAT, AREA)
%
%   LAT_I, LON_I : coarse (0.09 deg) window cell centres
%   LATD, LOND, DEM   : fine DEM cell-centre vectors and DEM (whole domain)
%   LON, LAT, AREA    : station location and catchment area (km2)
%
%   BASINMASK : coarse cells inside the drainage basin of the snapped
%               station (all ones if the stream network could not be
%               delineated, ERRCODE = -1)
%   TWI       : mean fine-scale TWI = ln(a / tan(beta)) in each coarse cell
%   ERRCODE   : 0 = ok, -1 = stream delineation failed (THR = 0),
%               -2 = snapped cell outside any drainage basin (legacy crash)
%
%   Refactored from legacy/grids_on_stream_network.m:
%   * the stream-order raster and its coarse mask (stnStreamOrder_coarse)
%     were computed but never used by the extraction; removed
%   * GeoTIFF write/read round trips for flow accumulation, slope and stream
%     order removed (lossless for these data types); only the DEM window is
%     still written once because GRIDobj builds its georeferencing from it
%   * temporary files go to TEMPNAME (portable, safe under PARFOR) instead of
%     temp_results_<ID>\ with EVAL-based delete
%   * the coarse aggregation loop with clipPoints replaced by index ranges
%     (cells whose centres fall inside the coarse cell, boundaries inclusive)
%
%   Requires TopoToolbox (GRIDobj, FLOWobj, STREAMobj, ...), the Mapping
%   Toolbox (georasterref, geotiffwrite, km2deg, deg2km) and
%   p_poly_dist.m (MATLAB File Exchange).

Nb = max(LAT_I(:)); Sb = min(LAT_I(:));
Wb = min(LON_I(:)); Eb = max(LON_I(:));

latD_all = latD_all(:); lonD_all = lonD_all(:).';
[~, SR] = min(abs(Nb - latD_all)); [~, ER] = min(abs(Sb - latD_all));
[~, SC] = min(abs(Wb - lonD_all)); [~, EC] = min(abs(Eb - lonD_all));
DEM_local = DEM(SR:ER, SC:EC);

csD = lonD_all(2) - lonD_all(1);
Ref_DEM = georasterref();
Ref_DEM.RasterSize = size(DEM_local);
Ref_DEM.ColumnsStartFrom = 'north';
Ref_DEM.LatitudeLimits  = [Sb - csD/2, Nb + csD/2];
Ref_DEM.LongitudeLimits = [Wb - csD/2, Eb + csD/2];
csD = Ref_DEM.CellExtentInLatitude;
maxDistDEM = csD/2 * sqrt(2);
StnNrDEMCells = round((km2deg(sqrt(area)) / csD)^2);

tmpDir = tempname;
mkdir(tmpDir);
cleaner = onCleanup(@() rmdir(tmpDir, 's'));
demFile = fullfile(tmpDir, 'dem.tif');
geotiffwrite(demFile, DEM_local, Ref_DEM);

R = geotiffinfo(demFile);
[lonD, latD] = pixcenters(R);
csI = LON_I(1,2) - LON_I(1,1);

G0 = GRIDobj(demFile);
DEMfs = fillsinks(G0);
DEMfs.Z(DEMfs.Z == -99999) = NaN;

FD = FLOWobj(DEMfs);
A  = flowacc(FD);
G  = FLOWobj2gradient(FD, DEMfs);
G.Z = G.Z * deg2km(G.cellsize) / 1000;

TWI_fine = fine_twi(DEMfs.Z, A.Z .* deg2km(csD), G.Z);

% Snap the station to the stream network (threshold search as in WRR code)
tempDist = 9999;
thrFactor = 2;
while tempDist > maxDistDEM
    THR = thrFactor * StnNrDEMCells;
    SObj = STREAMobj(FD, A > THR);
    try
        tempDist = p_poly_dist(lon, lat, SObj.x, SObj.y);
    catch
        thrFactor = thrFactor - 0.01;
    end
    if tempDist > maxDistDEM
        thrFactor = thrFactor - 0.01;
    else
        break
    end
end
THR = round(thrFactor * StnNrDEMCells);

TWIcoarse = coarse_mean(TWI_fine, lonD, latD, LON_I, LAT_I, csI);

if THR == 0
    basinMaskCoarse = ones(size(LON_I));
    errCode = -1;
    return
end

SObj = STREAMobj(FD, A > THR);
[~, ~, IX] = snap2stream(SObj, lon, lat);
DB = drainagebasins(FD);
stnID = DB.Z(IX);
if stnID == 0          % legacy code crashed here (STATS(0)); flag instead
    basinMaskCoarse = ones(size(LON_I));
    errCode = -2;
    return
end
stnCells = find(DB.Z == stnID);          % = regionprops(...).PixelIdxList

[LOND, LATD] = meshgrid(lonD, latD);
x = LOND(stnCells); y = LATD(stnCells);
k = boundary(x(:), y(:));
basinMaskCoarse = inpolygon(LON_I, LAT_I, x(k), y(k));
errCode = 0;
end


function TWI = fine_twi(Z, Area, Slope)
tempS = Slope;
tempS(tempS == 0) = NaN;
Slope(Slope == 0) = min(tempS(:));
TWI = log(Area ./ Slope);
TWI(isnan(Z)) = NaN;
end


function C = coarse_mean(F, lonF, latF, LON_I, LAT_I, csI)
% Mean of fine cells whose centres fall inside each coarse cell.
lonF = lonF(:).'; latF = latF(:).';
C = NaN(size(LON_I));
for i = 1:size(LON_I, 1)
    for j = 1:size(LON_I, 2)
        x0 = LON_I(i,j); y0 = LAT_I(i,j);
        cols = find(lonF >= x0 - 0.5*csI & lonF <= x0 + 0.5*csI);
        rows = find(latF >= y0 - 0.5*csI & latF <= y0 + 0.5*csI);
        blk = F(rows(1):rows(end), cols(1):cols(end));
        C(i,j) = mct_nanmean(blk(:));
    end
end
end
