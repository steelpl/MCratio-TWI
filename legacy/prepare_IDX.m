% Scriped by : Seokhyeon Kim
% Date : 11-07-2017
% Matlab version : R2017a
% Object : to resample Index from 3s to 0.09 degree

clear; close all; clc;

warning('off','all')

cellSize_sig = 0.09; % (degree)

filePath = 'Original_IDX/mrvbf_3s.tif'; % 'mrvbf_3s.tif', 'plan_curvature_3s.tif','tpi_class_3s.tif','twi_3s.tif'
idxName = 'MrvBF'; % 'MrvBF', 'PC', 'TPI', 'TWI'

R_idx = geotiffinfo(filePath);
[lon_idx,lat_idx] = pixcenters(R_idx);
[IDX_AUS,~] = geotiffread(filePath);
IDX_AUS = single(IDX_AUS);
IDX_AUS(IDX_AUS==255) = NaN; % to be changed by index type

R_sig = geotiffinfo('signal_4days_avg_4days_20130101.tif');
[lon_sig,lat_sig] = pixcenters(R_sig);
[LON_sig, LAT_sig] = meshgrid(lon_sig,lat_sig);

minLat = min(lat_idx); maxLat = max(lat_idx);
minLon = min(lon_idx); maxLon = max(lon_idx);

[~, startRow] = min(abs(lat_sig - maxLat)); [~, endRow] = min(abs(lat_sig - minLat));
[~, startCol] = min(abs(lon_sig - minLon));[~, endCol] = min(abs(lon_sig - maxLon));

% Australia georeference
a = lat_sig(1,endRow)-cellSize_sig/2; b = lat_sig(1,startRow)+cellSize_sig/2; % Latitude - low to high
c = lon_sig(1,startCol)-cellSize_sig/2; d = lon_sig(1,endCol)+cellSize_sig/2; % Longitude - left to right

R = georasterref();
R.RasterSize = [round((b-a)/cellSize_sig) round((d-c)/cellSize_sig)];
R.ColumnsStartFrom  = 'north';

R.LatitudeLimits  = [a,b];
R.LongitudeLimits  = [c,d];

IDX_AUS_009 = NaN(size(LON_sig,1), size(LON_sig,2));
for row = startRow:endRow
    for col = startCol:endCol
        
        tempLat = LAT_sig(row, col);
        tempLon = LON_sig(row, col);
        
        latdiff = abs(lat_idx-tempLat);
        IdxLat = find(latdiff < cellSize_sig/2);
        
        londiff = abs(lon_idx-tempLon);
        IdxLon = find(londiff < cellSize_sig/2);
        
        tempIDX = IDX_AUS(IdxLat', IdxLon');
        
        IDX_AUS_009(row, col) = nanmean(tempIDX(:));
        
    end
    
end

IDX_AUS_009 = IDX_AUS_009(startRow:endRow,startCol:endCol);

geotiffwrite([idxName,'_AUS_009'], IDX_AUS_009, R);