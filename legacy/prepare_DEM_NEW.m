% Scriped by : Seokhyeon Kim
% Date : 27-06-2015
% Matlab version : R2014b
% Object : Generate 5km DEM from 1km-srtm-DEM (geotiff format)

%% Resampling 1km to 5km DEM

clear; close all; clc;

cellSize_SRTM = 0.004166666666000; % SRTM cell size (degree)
cellSize_TOBE = 0.05; % MODIS cell size (degree)
sizeRatio = cellSize_SRTM/cellSize_TOBE;

dummy = -32768*ones(7200,86400);
dummy = int16(dummy);


R_dem = geotiffinfo('F:\01.Original\DEM_GIS\SRTM_1km.tif');
cellSize_dem = R_dem.PixelScale(1);
[lon_DEM,lat_DEM] = pixcenters(R_dem);
[LON_DEM, LAT_DEM] = meshgrid(lon_DEM,lat_DEM);
[DEM,~] = geotiffread('F:\01.Original\DEM_GIS\SRTM_1km.tif');
DEM = single(DEM);
DEM(DEM == -32768) = NaN;


R_IDX = geotiffinfo('MrVBF_AUS_009.tif');
[lon_IDX,lat_IDX] = pixcenters(R_IDX);
[LON_IDX, LAT_IDX] = meshgrid(lon_IDX,lat_IDX);
[IDX_AUS,~] = geotiffread('MrVBF_AUS_009.tif');
IDX_AUS = single(IDX_AUS);

minLat = min(lat_IDX); maxLat = max(lat_IDX);
minLon = min(lon_IDX); maxLon = max(lon_IDX);

[~, startRow] = min(abs(lat_DEM - maxLat)); [~, endRow] = min(abs(lat_DEM - minLat));
[~, startCol] = min(abs(lon_DEM - minLon));[~, endCol] = min(abs(lon_DEM - maxLon));

% Australia georeference
a = lat_DEM(1,endRow)-cellSize_dem/2; b = lat_DEM(1,startRow)+cellSize_dem/2; % Latitude - low to high
c = lon_DEM(1,startCol)-cellSize_dem/2; d = lon_DEM(1,endCol)+cellSize_dem/2; % Longitude - left to right

R = georasterref();
R.RasterSize = [round((b-a)/cellSize_dem) round((d-c)/cellSize_dem)];
R.ColumnsStartFrom  = 'north';

R.LatitudeLimits  = [a,b];
R.LongitudeLimits  = [c,d];

AUS_001 = DEM(startRow:endRow, startCol:endCol);
demName = 'DEM_AUS_1km';
geotiffwrite([Output_Path,demName], AUS_001, R);


np_Path =  'C:\SAGA-GIS\';
Output_Floder = 'DEM';
if exist(Output_Floder, 'dir') == 0;  mkdir(Output_Floder); end
Output_Path = strcat(Output_Floder, '\');

fillSinkCmd = [np_Path , 'saga_cmd ta_preprocessor 4',' ',...
    '-ELEV ',Output_Path,demName,'.tif',' ',...
    '-FILLED ',Output_Path,demName,'fel.sgrd'];
[~,~] = system(fillSinkCmd);

fillSinkCmd1 = [np_Path , 'saga_cmd io_gdal 2',' ',...
    '-GRIDS ',Output_Path,demName,'fel.sgrd',' ',...
    '-FILE ',Output_Path,demName,'_filled_WL.tif'];
[~,~] = system(fillSinkCmd1);